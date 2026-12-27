#include "pvfs_chemistry.h"

#include "pvfs.h"

// Internal helper declared in pvfs.cpp to rebuild the spatial hash after compaction.
void pvfs_update_hash(pvfs::Simulation *sim);

static inline float clampFinite(float v, float lo, float hi) {
  return std::isfinite(v) ? std::clamp(v, lo, hi) : lo;
}

void pvfs_set_reaction(pvfs::Simulation *sim, int attackerMat, int targetMat, float rate, float stoich, int gasMat, float gasChance, float fizzImpulse) {
  if (attackerMat < 0 || attackerMat >= pvfs::kMaxMaterials || targetMat < 0 || targetMat >= pvfs::kMaxMaterials)
    return;

  pvfs::ReactionRule &rule = sim->reactions[attackerMat * pvfs::kMaxMaterials + targetMat];
  rule.rate = clampFinite(rate, 0.0f, 100.0f);
  rule.stoich = clampFinite(stoich, 0.0f, 100.0f);
  rule.gasChance = clampFinite(gasChance, 0.0f, 1.0f);
  rule.fizzImpulse = clampFinite(fizzImpulse, 0.0f, 10.0f);
  rule.gasMaterialId = (gasMat >= 0 && gasMat < pvfs::kMaxMaterials) ? (int8_t)gasMat : pvfs::kMatKeep;

  // Rebuild active attacker/target bitmasks for O(1) cell skipping.
  uint32_t aMask = 0, tMask = 0;
  for (int a = 0; a < pvfs::kMaxMaterials; a++) {
    for (int t = 0; t < pvfs::kMaxMaterials; t++) {
      if (sim->reactions[a * pvfs::kMaxMaterials + t].rate > 0.0f) {
        aMask |= (1U << a);
        tMask |= (1U << t);
      }
    }
  }
  sim->attackerMask = aMask;
  sim->targetMask = tMask;
  sim->refreshFeatureFlags();
}

void pvfs_clear_reactions(pvfs::Simulation *sim) {
  for (auto &rule : sim->reactions)
    rule = pvfs::ReactionRule{};
  sim->attackerMask = 0;
  sim->targetMask = 0;
  sim->lastReactionCount = 0;
  sim->refreshFeatureFlags();
}

void pvfs_set_reaction_flash_decay(pvfs::Simulation *sim, float decayPerStep) {
  if (std::isfinite(decayPerStep) && decayPerStep >= 0.0f)
    sim->flashDecay = decayPerStep;
}

int pvfs_get_reaction_count(pvfs::Simulation *sim) {
  return sim->lastReactionCount;
}

int pvfs_get_phase_transition_count(pvfs::Simulation *sim) {
  return sim->phaseTransitionCount;
}

void pvfs_step_chemistry(pvfs::Simulation *sim, float dt) {
  if (!sim->hasChemistry || !(dt > 0.0f) || !std::isfinite(dt))
    return;

  pvfs::ParticleData &particles = sim->particles;
  int writeId = 1 - particles.readBufferId;
  std::vector<f32x2> &writePos = particles.positions[writeId];
  int count = writePos.size();
  if (count == 0 || sim->materials.empty()) {
    sim->lastReactionCount = 0;
    return;
  }

  pvfs::Scratch &scratch = sim->scratch;
  scratch.chemDeltaCharge.assign(count, 0.0f);
  scratch.chemDensity.assign(count, 0.0f);
  scratch.chemGasCandidate.assign(count, pvfs::kMatKeep);
  scratch.chemGasChance.assign(count, 0.0f);

  uint32_t surfacePopMask = 0;
  int matCount = std::min((int)sim->materials.size(), pvfs::kMaxMaterials);
  for (int m = 0; m < matCount; m++) {
    if (sim->materials[m].surfacePopDensity > 0.0f)
      surfacePopMask |= (1U << m);
  }

  const uint32_t attackerMask = sim->attackerMask;
  const uint32_t targetMask = sim->targetMask;
  const uint32_t interestingMask = attackerMask | targetMask | surfacePopMask;

  int reactionPairs = 0;

  if (interestingMask != 0U && sim->hashDescribes(writeId) && sim->kernelRadius > 0.0f) {
    const pvfs::SpatialHash &spatialHash = sim->spatialHash;
    int numOccupiedCells = spatialHash.numOccupiedCells;

    std::vector<int> &localParticleIds = scratch.localParticleIds;
    std::vector<float> &localX = scratch.localX;
    std::vector<float> &localY = scratch.localY;
    std::vector<int> &localMaterialIds = scratch.localMaterialIds;
    std::vector<float> &localCharge = scratch.localCharge;

    const float kernelRadius = sim->kernelRadius;
    const float kernelRadiusSq = kernelRadius * kernelRadius;
    const float invR = 1.0f / kernelRadius;
    const float maxFizzDisp = 0.25f * kernelRadius;

    for (int occId = 0; occId < numOccupiedCells; occId++) {
      int cellId = spatialHash.occupiedCellIds[occId];
      int head = spatialHash.headParticleIds[cellId];
      localParticleIds.clear();

      uint32_t centerMatMask = 0;
      while (head != -1) {
        localParticleIds.push_back(head);
        uint8_t mid = particles.materialIds[head];
        if (mid < pvfs::kMaxMaterials)
          centerMatMask |= (1U << mid);
        head = spatialHash.nextParticleIds[head];
      }

      if ((centerMatMask & interestingMask) == 0U)
        continue;

      int centerCount = localParticleIds.size();
      int cx = cellId / spatialHash.numCellsY;
      int cy = cellId % spatialHash.numCellsY;

      int minX = cx > 0 ? cx - 1 : cx;
      int minY = cy > 0 ? cy - 1 : cy;
      int maxX = cx < spatialHash.numCellsX - 1 ? cx + 1 : cx;
      int maxY = cy < spatialHash.numCellsY - 1 ? cy + 1 : cy;

      uint32_t localMatMask = centerMatMask;
      for (int x = minX; x <= maxX; x++) {
        for (int y = minY; y <= maxY; y++) {
          int neighborCellId = x * spatialHash.numCellsY + y;
          if (neighborCellId == cellId)
            continue;
          int neighborHead = spatialHash.headParticleIds[neighborCellId];
          while (neighborHead != -1) {
            localParticleIds.push_back(neighborHead);
            uint8_t mid = particles.materialIds[neighborHead];
            if (mid < pvfs::kMaxMaterials)
              localMatMask |= (1U << mid);
            neighborHead = spatialHash.nextParticleIds[neighborHead];
          }
        }
      }

      bool needReact = ((centerMatMask & attackerMask) && (localMatMask & targetMask)) ||
                       ((centerMatMask & targetMask) && (localMatMask & attackerMask));
      bool needSurfacePop = (centerMatMask & surfacePopMask) != 0U;
      if (!needReact && !needSurfacePop)
        continue;

      int totalCount = localParticleIds.size();
      localX.resize(totalCount);
      localY.resize(totalCount);
      localMaterialIds.resize(totalCount);
      localCharge.resize(totalCount);

      for (int j = 0; j < totalCount; j++) {
        int pid = localParticleIds[j];
        f32x2 p = writePos[pid];
        localX[j] = p[0];
        localY[j] = p[1];
        localMaterialIds[j] = particles.materialIds[pid];
        localCharge[j] = particles.charges[pid];
      }

      int quadCount = totalCount / 4;
      f32x4 kSq4 = {kernelRadiusSq, kernelRadiusSq, kernelRadiusSq, kernelRadiusSq};
      f32x4 invR4 = {invR, invR, invR, invR};
      f32x4 zero4 = {0.0f, 0.0f, 0.0f, 0.0f};
      f32x4 one4 = {1.0f, 1.0f, 1.0f, 1.0f};

      for (int i = 0; i < centerCount; i++) {
        int pidI = localParticleIds[i];
        int matI = localMaterialIds[i];
        if (matI < 0 || matI >= pvfs::kMaxMaterials)
          continue;

        uint32_t bitI = 1U << matI;
        bool isAttacker = (bitI & attackerMask) != 0U;
        bool isTarget = (bitI & targetMask) != 0U;
        bool trackDensity = (bitI & surfacePopMask) != 0U;
        if (!isAttacker && !isTarget && !trackDensity)
          continue;

        float xi = localX[i];
        float yi = localY[i];
        float ci = localCharge[i];
        f32x4 xi4 = {xi, xi, xi, xi};
        f32x4 yi4 = {yi, yi, yi, yi};

        float deltaC = 0.0f;
        float densitySum = 0.0f;
        float fizzX = 0.0f, fizzY = 0.0f;
        int8_t bestGasMat = pvfs::kMatKeep;
        float bestGasChance = 0.0f;

        auto interactLane = [&](int j, float dx, float dy, float r, float q) {
          if (trackDensity)
            densitySum += q * q;

          int matJ = localMaterialIds[j];
          if (matJ < 0 || matJ >= pvfs::kMaxMaterials)
            return;

          float cj = localCharge[j];
          if (ci <= 0.0f || cj <= 0.0f)
            return;

          // Case 1: neighbor j attacks center particle i.
          if (isTarget) {
            const pvfs::ReactionRule &rJI = sim->reactions[matJ * pvfs::kMaxMaterials + matI];
            if (rJI.rate > 0.0f) {
              float dTarget = rJI.rate * q * cj * dt;
              deltaC += dTarget;
              reactionPairs++;
              if (rJI.gasMaterialId >= 0 && rJI.gasChance > bestGasChance) {
                bestGasMat = rJI.gasMaterialId;
                bestGasChance = rJI.gasChance;
              }
              if (rJI.fizzImpulse > 0.0f && r > 1e-6f) {
                float mag = std::min(rJI.fizzImpulse * q * dt * kernelRadius, maxFizzDisp);
                fizzX -= mag * (dx / r);
                fizzY -= mag * (dy / r);
              }
            }
          }

          // Case 2: center particle i attacks neighbor j (stoichiometric consumption).
          if (isAttacker) {
            const pvfs::ReactionRule &rIJ = sim->reactions[matI * pvfs::kMaxMaterials + matJ];
            if (rIJ.rate > 0.0f) {
              float dTarget = rIJ.rate * q * ci * dt;
              deltaC += dTarget * rIJ.stoich;
              if (rIJ.fizzImpulse > 0.0f && r > 1e-6f) {
                float mag = std::min(rIJ.fizzImpulse * q * dt * kernelRadius, maxFizzDisp);
                fizzX -= mag * (dx / r);
                fizzY -= mag * (dy / r);
              }
            }
          }
        };

        for (int j = 0; j < quadCount; j++) {
          f32x4 dx = *(const f32x4u *)&localX[4 * j] - xi4;
          f32x4 dy = *(const f32x4u *)&localY[4 * j] - yi4;
          f32x4 r2 = dx * dx + dy * dy;
          auto mask = (r2 < kSq4) && (r2 > zero4);
          if (!anyTrue(mask))
            continue;

          f32x4 r = __builtin_elementwise_sqrt(r2);
          f32x4 q = mask ? (one4 - r * invR4) : zero4;

          for (int k = 0; k < 4; k++) {
            if (mask[k])
              interactLane(4 * j + k, dx[k], dy[k], r[k], q[k]);
          }
        }

        for (int j = quadCount * 4; j < totalCount; j++) {
          float dx = localX[j] - xi;
          float dy = localY[j] - yi;
          float r2 = dx * dx + dy * dy;
          if (r2 < kernelRadiusSq && r2 > 0.0f) {
            float r = sqrtf(r2);
            float q = 1.0f - r * invR;
            interactLane(j, dx, dy, r, q);
          }
        }

        scratch.chemDeltaCharge[pidI] = deltaC;
        if (trackDensity)
          scratch.chemDensity[pidI] = densitySum;
        if (bestGasMat >= 0) {
          scratch.chemGasCandidate[pidI] = bestGasMat;
          scratch.chemGasChance[pidI] = bestGasChance;
        }
        if (fizzX != 0.0f || fizzY != 0.0f) {
          float fLenSq = fizzX * fizzX + fizzY * fizzY;
          if (fLenSq > maxFizzDisp * maxFizzDisp) {
            float s = maxFizzDisp / sqrtf(fLenSq);
            fizzX *= s;
            fizzY *= s;
          }
          writePos[pidI] += (f32x2){fizzX, fizzY};
        }
      }
    }
  }

  sim->lastReactionCount = reactionPairs;

  // Apply charge updates, reaction glow, lock release, and in-place phase transitions.
  scratch.chemEvaporate.assign(count, 0);
  bool anyEvaporated = false;
  int flashStep = std::max(0, (int)roundf(sim->flashDecay * dt));

  for (int i = 0; i < count; i++) {
    uint8_t matId = particles.materialIds[i];
    if (matId >= sim->materials.size())
      continue;
    const pvfs::Material &mat = sim->materials[matId];

    float delta = scratch.chemDeltaCharge[i];
    uint8_t flash = particles.reactionFlash[i];
    if (delta > 1e-6f) {
      flash = 255;
    } else if (flash > flashStep) {
      flash = (uint8_t)(flash - flashStep);
    } else {
      flash = 0;
    }
    particles.reactionFlash[i] = flash;

    float drain = delta;
    if (mat.decayRate > 0.0f) {
      if (mat.surfacePopDensity > 0.0f && scratch.chemDensity[i] < mat.surfacePopDensity) {
        // Bubble reached free surface: pop cleanly.
        drain += (scratch.chemDensity[i] < 0.25f * mat.surfacePopDensity) ? 2.0f : mat.decayRate * 12.0f * dt;
      } else {
        drain += mat.decayRate * dt;
      }
    }

    float c = particles.charges[i];
    if (drain > 0.0f) {
      c = std::clamp(c - drain, 0.0f, 1.0f);
      // Avoid asymptotic exponential stalling (dC/dt ~ -k*C) so spent acid flips cleanly to product.
      if (c <= 0.02f)
        c = 0.0f;
      particles.charges[i] = c;
    }

    if (particles.isLocked(i) && c <= mat.unlockCharge)
      particles.setLocked(i, false);

    if (c <= 0.0f) {
      int8_t gasMat = scratch.chemGasCandidate[i];
      if (gasMat >= 0 && gasMat < (int)sim->materials.size() && sim->nextRandUnit() < scratch.chemGasChance[i]) {
        particles.materialIds[i] = (uint8_t)gasMat;
        particles.charges[i] = 1.0f;
        particles.reactionFlash[i] = 255;
        particles.setLocked(i, false);
        sim->phaseTransitionCount++;
      } else if (mat.depletedMaterialId >= 0 && mat.depletedMaterialId < (int)sim->materials.size()) {
        particles.materialIds[i] = (uint8_t)mat.depletedMaterialId;
        particles.charges[i] = std::clamp(mat.depletedCharge, 0.0f, 1.0f);
        particles.setLocked(i, false);
        sim->phaseTransitionCount++;
      } else if (mat.depletedMaterialId == pvfs::kMatEvaporate) {
        scratch.chemEvaporate[i] = 1;
        anyEvaporated = true;
        sim->phaseTransitionCount++;
      }
    }
  }

  if (anyEvaporated) {
    sim->compactParticles([&](int i) { return scratch.chemEvaporate[i] == 0; });
    // Keep spatialHash valid for subsequent colliders and pvfs_filter_velocities.
    pvfs_update_hash(sim);
  }
}
