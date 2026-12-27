#include "pvfs_springs.h"

#include "pvfs.h"

void pvfs_update_hash(pvfs::Simulation *sim);

namespace {

static constexpr int kMaxSpringsPerOrigin = 10;

void rebuildSpringIndex(pvfs::Simulation *sim, int particleCount) {
  sim->springHead.assign(particleCount, -1);
  sim->springNext.resize(sim->springs.size());
  for (int s = 0; s < (int)sim->springs.size(); s++) {
    int a = sim->springs[s].a;
    if (a >= 0 && a < particleCount) {
      sim->springNext[s] = sim->springHead[a];
      sim->springHead[a] = s;
    } else {
      sim->springNext[s] = -1;
    }
  }
  sim->springIndexDirty = false;
}

bool tryAddSpring(pvfs::Simulation *sim, int a, int b, float restLength) {
  if (a == b)
    return false;
  if (a > b)
    std::swap(a, b);
  if (a >= (int)sim->springHead.size())
    sim->springHead.resize(a + 1, -1);

  int degree = 0;
  for (int s = sim->springHead[a]; s != -1; s = sim->springNext[s]) {
    if (sim->springs[s].b == b)
      return false;
    degree++;
    if (degree >= kMaxSpringsPerOrigin)
      return false;
  }

  int idx = (int)sim->springs.size();
  sim->springs.push_back(pvfs::Spring{a, b, restLength});
  sim->springNext.push_back(sim->springHead[a]);
  sim->springHead[a] = idx;
  return true;
}

} // namespace

void pvfs_set_material_springs(pvfs::Simulation *sim, int materialId, float springStiffness, float yieldRatio, float plasticity, float breakCharge, float formRatio) {
  if (materialId < 0 || materialId >= (int)sim->materials.size())
    return;
  pvfs::Material &m = sim->materials[materialId];
  m.springStiffness = std::isfinite(springStiffness) ? std::max(0.0f, springStiffness) : 0.0f;
  m.springYield = std::isfinite(yieldRatio) ? std::clamp(yieldRatio, 0.0f, 1.0f) : 0.1f;
  m.springPlasticity = std::isfinite(plasticity) ? std::clamp(plasticity, 0.0f, 2.0f) : 0.3f;
  m.springBreakCharge = std::isfinite(breakCharge) ? std::clamp(breakCharge, 0.0f, 1.0f) : 0.35f;
  m.springFormRatio = std::isfinite(formRatio) ? std::clamp(formRatio, 0.0f, 1.0f) : 0.0f;
  sim->refreshFeatureFlags();
}

void pvfs_clear_springs(pvfs::Simulation *sim) {
  sim->springs.clear();
  sim->springHead.clear();
  sim->springNext.clear();
  sim->springIndexDirty = true;
  sim->refreshFeatureFlags();
}

int pvfs_get_spring_count(pvfs::Simulation *sim) {
  return (int)sim->springs.size();
}

int *pvfs_get_spring_indices(pvfs::Simulation *sim) {
  size_t n = sim->springs.size();
  sim->springEndpointScratch.resize(n * 2);
  for (size_t i = 0; i < n; i++) {
    sim->springEndpointScratch[2 * i] = sim->springs[i].a;
    sim->springEndpointScratch[2 * i + 1] = sim->springs[i].b;
  }
  return sim->springEndpointScratch.data();
}

int pvfs_build_springs_mask(pvfs::Simulation *sim, uint32_t materialMask, float maxDistRatio) {
  if (materialMask == 0U || sim->materials.empty() || !(sim->kernelRadius > 0.0f))
    return 0;
  if (!std::isfinite(maxDistRatio) || !(maxDistRatio > 0.0f))
    return 0;

  int matCount = std::min((int)sim->materials.size(), pvfs::kMaxMaterials);
  uint32_t validMask = 0U;
  for (int m = 0; m < matCount; m++) {
    if (((materialMask >> m) & 1U) != 0U)
      validMask |= (1U << m);
  }
  if (validMask == 0U)
    return 0;

  pvfs::ParticleData &particles = sim->particles;
  int readId = particles.readBufferId;
  const std::vector<f32x2> &pos = particles.positions[readId];
  int count = pos.size();
  if (count == 0)
    return 0;

  // Ensure spatial hash is built for current positions by mirroring readPos -> writePos if stale.
  if (!sim->hashDescribes(readId)) {
    particles.positions[1 - readId] = pos;
    pvfs_update_hash(sim);
  }
  int hashedBuf = sim->hashedBufferId;
  if (!sim->hashDescribes(hashedBuf))
    return 0;

  if (sim->springIndexDirty || (int)sim->springHead.size() < count)
    rebuildSpringIndex(sim, count);

  const float maxDist = std::min(maxDistRatio, 1.0f) * sim->kernelRadius;
  const float maxDistSq = maxDist * maxDist;
  const float minRest = 0.2f * sim->kernelRadius;
  const pvfs::SpatialHash &hash = sim->spatialHash;
  int added = 0;

  for (int occId = 0; occId < hash.numOccupiedCells; occId++) {
    int cellId = hash.occupiedCellIds[occId];
    int cx = cellId / hash.numCellsY;
    int cy = cellId % hash.numCellsY;
    int minX = cx > 0 ? cx - 1 : cx;
    int minY = cy > 0 ? cy - 1 : cy;
    int maxX = cx < hash.numCellsX - 1 ? cx + 1 : cx;
    int maxY = cy < hash.numCellsY - 1 ? cy + 1 : cy;

    for (int i = hash.headParticleIds[cellId]; i != -1; i = hash.nextParticleIds[i]) {
      uint8_t midI = particles.materialIds[i];
      if (midI >= pvfs::kMaxMaterials || !((validMask >> midI) & 1U))
        continue;
      if (particles.charges[i] <= sim->materials[midI].springBreakCharge)
        continue;
      f32x2 pi = pos[i];

      for (int x = minX; x <= maxX; x++) {
        for (int y = minY; y <= maxY; y++) {
          for (int j = hash.headParticleIds[hash.getCellId(x, y)]; j != -1; j = hash.nextParticleIds[j]) {
            if (j <= i)
              continue;
            uint8_t midJ = particles.materialIds[j];
            if (midJ >= pvfs::kMaxMaterials || !((validMask >> midJ) & 1U))
              continue;
            if (particles.charges[j] <= sim->materials[midJ].springBreakCharge)
              continue;
            f32x2 diff = pos[j] - pi;
            float r2 = diff[0] * diff[0] + diff[1] * diff[1];
            if (r2 > 1e-8f && r2 < maxDistSq) {
              float r = sqrtf(r2);
              if (tryAddSpring(sim, i, j, std::max(r, minRest)))
                added++;
            }
          }
        }
      }
    }
  }

  sim->refreshFeatureFlags();
  return added;
}

int pvfs_build_springs(pvfs::Simulation *sim, int materialId, float maxDistRatio) {
  if (materialId < 0 || materialId >= (int)sim->materials.size() || materialId >= pvfs::kMaxMaterials)
    return 0;
  return pvfs_build_springs_mask(sim, 1U << materialId, maxDistRatio);
}

void pvfs_step_springs(pvfs::Simulation *sim, float dt) {
  if (!sim->hasSprings || !(dt > 0.0f) || !std::isfinite(dt) || !(sim->kernelRadius > 0.0f))
    return;

  pvfs::ParticleData &particles = sim->particles;
  int writeId = 1 - particles.readBufferId;
  std::vector<f32x2> &writePos = particles.positions[writeId];
  int count = writePos.size();
  if (count == 0 || sim->materials.empty())
    return;

  uint32_t formMatMask = 0;
  int matCount = std::min((int)sim->materials.size(), pvfs::kMaxMaterials);
  for (int m = 0; m < matCount; m++) {
    if (sim->materials[m].springStiffness > 0.0f && sim->materials[m].springFormRatio > 0.0f)
      formMatMask |= (1U << m);
  }

  const float h = sim->kernelRadius;
  const float maxStretch = 1.25f * h;
  const float minRest = 0.2f * h;

  // 1. Optional dynamic spring creation (Clavet Alg. 4), gated on charge > breakCharge so
  //    corroded particles cannot accidentally re-heal.
  if (formMatMask != 0U && sim->hashDescribes(writeId)) {
    if (sim->springIndexDirty || (int)sim->springHead.size() < count)
      rebuildSpringIndex(sim, count);

    const pvfs::SpatialHash &hash = sim->spatialHash;
    for (int occId = 0; occId < hash.numOccupiedCells; occId++) {
      int cellId = hash.occupiedCellIds[occId];

      // Quick skip if no self-welding viscoelastic particle lives in this cell.
      bool anyFormMat = false;
      for (int id = hash.headParticleIds[cellId]; id != -1; id = hash.nextParticleIds[id]) {
        uint8_t mid = particles.materialIds[id];
        if (mid < pvfs::kMaxMaterials && ((formMatMask >> mid) & 1U)) {
          anyFormMat = true;
          break;
        }
      }
      if (!anyFormMat)
        continue;

      int cx = cellId / hash.numCellsY;
      int cy = cellId % hash.numCellsY;
      int minX = cx > 0 ? cx - 1 : cx;
      int minY = cy > 0 ? cy - 1 : cy;
      int maxX = cx < hash.numCellsX - 1 ? cx + 1 : cx;
      int maxY = cy < hash.numCellsY - 1 ? cy + 1 : cy;

      for (int i = hash.headParticleIds[cellId]; i != -1; i = hash.nextParticleIds[i]) {
        uint8_t mid = particles.materialIds[i];
        if (mid >= pvfs::kMaxMaterials || !((formMatMask >> mid) & 1U))
          continue;
        const pvfs::Material &mat = sim->materials[mid];
        if (particles.charges[i] <= mat.springBreakCharge)
          continue;

        float formR = mat.springFormRatio * h;
        float formRSq = formR * formR;
        f32x2 pi = writePos[i];
        for (int x = minX; x <= maxX; x++) {
          for (int y = minY; y <= maxY; y++) {
            for (int j = hash.headParticleIds[hash.getCellId(x, y)]; j != -1; j = hash.nextParticleIds[j]) {
              if (j <= i || particles.materialIds[j] != mid)
                continue;
              if (particles.charges[j] <= mat.springBreakCharge)
                continue;
              f32x2 diff = writePos[j] - pi;
              float r2 = diff[0] * diff[0] + diff[1] * diff[1];
              if (r2 > 1e-8f && r2 < formRSq) {
                float r = sqrtf(r2);
                tryAddSpring(sim, i, j, std::max(r, minRest));
              }
            }
          }
        }
      }
    }
  }

  // 2. Plasticity, corrosion fracture, and Clavet Alg. 3 spring displacement pass.
  //    Cross-material bonds use the limiting stiffness/yield and snap if either endpoint
  //    falls below its own breakCharge or transitions to a non-spring material.
  const float dtSq = dt * dt;
  size_t writeIdx = 0;
  bool anyRemoved = false;

  for (size_t i = 0; i < sim->springs.size(); i++) {
    pvfs::Spring s = sim->springs[i];
    if (s.a < 0 || s.b < 0 || s.a >= count || s.b >= count || s.a == s.b) {
      anyRemoved = true;
      continue;
    }

    uint8_t matA = particles.materialIds[s.a];
    uint8_t matB = particles.materialIds[s.b];
    if (matA >= sim->materials.size() || matB >= sim->materials.size()) {
      anyRemoved = true;
      continue;
    }

    const pvfs::Material &mA = sim->materials[matA];
    const pvfs::Material &mB = sim->materials[matB];
    float kBase = std::min(mA.springStiffness, mB.springStiffness);
    if (!(kBase > 0.0f)) {
      anyRemoved = true;
      continue;
    }

    float chargeA = particles.charges[s.a];
    float chargeB = particles.charges[s.b];
    if (chargeA < mA.springBreakCharge || chargeB < mB.springBreakCharge) {
      anyRemoved = true;
      continue;
    }

    float minCharge = std::min(chargeA, chargeB);
    float yieldRatio = std::min(mA.springYield, mB.springYield);
    float plasticity = std::max(mA.springPlasticity, mB.springPlasticity);

    f32x2 diff = writePos[s.b] - writePos[s.a];
    float r2 = diff[0] * diff[0] + diff[1] * diff[1];
    if (!std::isfinite(r2) || r2 > maxStretch * maxStretch) {
      anyRemoved = true;
      continue;
    }

    float r = sqrtf(r2);
    if (r > 1e-6f) {
      // Lower plastic yield threshold as corrosion weakens the bond (visibly sags before snapping).
      float d = yieldRatio * minCharge * s.restLength;
      if (r > s.restLength + d) {
        s.restLength += dt * plasticity * (r - s.restLength - d);
      } else if (r < s.restLength - d) {
        s.restLength -= dt * plasticity * (s.restLength - d - r);
      }
      s.restLength = std::clamp(s.restLength, minRest, h);

      // Soften effective stiffness by minCharge; clamp displacement to prevent overshoot.
      float kEff = kBase * minCharge;
      float weight = std::max(0.0f, 1.0f - s.restLength / h);
      float err = s.restLength - r;
      float maxStep = 0.45f * fabsf(err);
      float dispMag = std::clamp(dtSq * kEff * weight * err, -maxStep, maxStep);
      f32x2 D = (0.5f * dispMag / r) * diff;
      writePos[s.a] -= D;
      writePos[s.b] += D;
    }

    sim->springs[writeIdx++] = s;
  }

  if (anyRemoved) {
    sim->springs.resize(writeIdx);
    sim->springIndexDirty = true;
    sim->refreshFeatureFlags();
  }
}
