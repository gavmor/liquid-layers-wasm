#include "pvfs.h"
#include "pvfs_chemistry.h"
#include "pvfs_collision.h"
#include "pvfs_interaction.h"
#include "pvfs_ops.h"
#include "pvfs_query.h"
#include "pvfs_springs.h"

pvfs::Simulation *pvfs_new_sim(int reserveParticleCount, int reserveMaterialCount, int reserveCellCount, int reserveLocalCount) {
  reserveParticleCount = std::max(0, reserveParticleCount);
  reserveMaterialCount = std::max(0, reserveMaterialCount);
  reserveCellCount = std::max(0, reserveCellCount);
  reserveLocalCount = std::max(0, reserveLocalCount);

  pvfs::Simulation *simulation = new pvfs::Simulation();
  simulation->materials.reserve(reserveMaterialCount);

  pvfs::ParticleData &particles = simulation->particles;
  particles.positions[0].reserve(reserveParticleCount);
  particles.positions[1].reserve(reserveParticleCount);
  particles.velocities.reserve(reserveParticleCount);
  particles.materialIds.reserve(reserveParticleCount);
  particles.charges.reserve(reserveParticleCount);
  particles.reactionFlash.reserve(reserveParticleCount);
  particles.lockedPositions.reserve(reserveParticleCount);
  particles.readBufferId = 0;

  pvfs::SpatialHash &spatialHash = simulation->spatialHash;
  spatialHash.headParticleIds.reserve(reserveCellCount);
  spatialHash.nextParticleIds.reserve(reserveParticleCount);
  spatialHash.occupiedCellIds.reserve(reserveCellCount);
  spatialHash.numCellsX = 0;
  spatialHash.numCellsY = 0;
  spatialHash.numOccupiedCells = 0;

  pvfs::Scratch &scratch = simulation->scratch;
  scratch.localParticleIds.reserve(reserveLocalCount);
  scratch.localX.reserve(reserveLocalCount);
  scratch.localY.reserve(reserveLocalCount);
  scratch.localMass.reserve(reserveLocalCount);
  scratch.localMaterialIds.reserve(reserveLocalCount);
  scratch.localCharge.reserve(reserveLocalCount);

  return simulation;
}

void pvfs_delete_sim(pvfs::Simulation *simulation) {
  delete simulation;
}

void pvfs_set_sim_size(pvfs::Simulation *sim, float width, float height, float moveX, float moveY, int firstTime) {
  if (!(width > 0.0f) || !(height > 0.0f) || !std::isfinite(width) || !std::isfinite(height))
    return;

  sim->width = width;
  sim->height = height;

  int targetCellCount = 10000;
  float targetCellArea = (width * height) / targetCellCount;
  float targetRadius = std::max(1e-3f, sqrtf(targetCellArea));

  if (firstTime || !(sim->kernelRadius > 0.0f)) {
    sim->kernelRadius = targetRadius;
  } else {
    if (targetRadius * 0.75f > sim->kernelRadius) {
      sim->kernelRadius = targetRadius * 0.75f;
    } else if (targetRadius * 1.5f < sim->kernelRadius) {
      sim->kernelRadius = targetRadius * 1.5f;
    }
  }

  if (firstTime) {
    sim->gravUnitX = 0.0f;
    sim->gravUnitY = 1.0f;
  }
  sim->gravX = 0.005f * sim->gravUnitX * sim->kernelRadius;
  sim->gravY = 0.005f * sim->gravUnitY * sim->kernelRadius;

  int numCellsX = (int)ceilf(width / sim->kernelRadius) + 1;
  int numCellsY = (int)ceilf(height / sim->kernelRadius) + 1;
  int numCells = numCellsX * numCellsY;

  pvfs::SpatialHash &spatialHash = sim->spatialHash;
  spatialHash.headParticleIds.assign(numCells, -1);
  spatialHash.occupiedCellIds.resize(numCells);
  spatialHash.numCellsX = numCellsX;
  spatialHash.numCellsY = numCellsY;
  spatialHash.numOccupiedCells = 0;
  sim->hashedBufferId = -1;

  pvfs_move_sim(sim, moveX, moveY);
}

void pvfs_move_sim(pvfs::Simulation *sim, float moveX, float moveY) {
  sim->hashedBufferId = -1;
  pvfs::ParticleData &particles = sim->particles;
  std::vector<f32x2> &currPositions = particles.positions[particles.readBufferId];
  std::vector<f32x2> &lockedPositions = particles.lockedPositions;
  f32x4 move4 = (f32x4){moveX, moveY, moveX, moveY};
  f32x2 move2 = (f32x2){moveX, moveY};

  int doubleCount = currPositions.size() / 2;
  for (int i = 0; i < doubleCount; i++) {
    f32x4 pos = *(const f32x4u *)&currPositions[2 * i];
    *(f32x4u *)&currPositions[2 * i] = pos + move4;
  }
  if (currPositions.size() % 2 == 1) {
    currPositions.back() += move2;
  }

  int lockedCount = (int)lockedPositions.size();
  for (int i = 0; i < lockedCount; i++) {
    if (particles.isLocked(i))
      lockedPositions[i] += move2;
  }
}

static inline float safeMass(float mass) {
  return std::isfinite(mass) && mass > 1e-4f ? mass : 1e-4f;
}

void pvfs_add_material(pvfs::Simulation *sim, float particleMass, float restDensity, float stiffness, float stiffnessNear) {
  pvfs::Material material = {safeMass(particleMass), restDensity, stiffness, stiffnessNear};
  sim->materials.push_back(material);
}

static inline float unitRandom() {
  return (float)rand() / (float)RAND_MAX;
}

int pvfs_add_particles_vel(pvfs::Simulation *sim, int particleCount, int materialId, float minX, float minY, float maxX, float maxY, float vx, float vy, float jitter) {
  if (particleCount <= 0 || sim->materials.empty())
    return 0;
  materialId = std::max(0, std::min(materialId, (int)sim->materials.size() - 1));
  sim->hashedBufferId = -1;

  pvfs::ParticleData &particles = sim->particles;
  std::vector<f32x2> &currPositions = particles.positions[particles.readBufferId];
  std::vector<f32x2> &prevPositions = particles.positions[1 - particles.readBufferId];
  std::vector<f32x2> &velocities = particles.velocities;
  std::vector<uint8_t> &materialIds = particles.materialIds;

  int start = currPositions.size();
  if (sim->maxParticles > 0)
    particleCount = std::min(particleCount, sim->maxParticles - start);
  if (particleCount <= 0)
    return 0;
  particles.resize(start + particleCount);

  f32x2 lo = {minX, minY};
  f32x2 span = {maxX - minX, maxY - minY};
  f32x2 vel = {vx, vy};

  for (int i = 0; i < particleCount; i++) {
    f32x2 pos = lo + span * (f32x2){unitRandom(), unitRandom()};
    currPositions[start + i] = pos;
    prevPositions[start + i] = pos;
    materialIds[start + i] = materialId;
    particles.charges[start + i] = 1.0f;
    particles.reactionFlash[start + i] = 0;
    velocities[start + i] = vel + jitter * ((f32x2){unitRandom(), unitRandom()} * 2.0f - 1.0f);
    particles.setLocked(start + i, false);
  }

  return particleCount;
}

int pvfs_add_particles(pvfs::Simulation *sim, int particleCount, int materialId, float minX, float minY, float maxX, float maxY) {
  return pvfs_add_particles_vel(sim, particleCount, materialId, minX, minY, maxX, maxY, 0.0f, 0.0f, 0.0f);
}

static int insertSolidPoints(pvfs::Simulation *sim, int materialId, const std::vector<f32x2> &pts, float spacingRatio, int locked, int buildSprings) {
  int count = (int)pts.size();
  pvfs::ParticleData &particles = sim->particles;
  int start = particles.positions[particles.readBufferId].size();
  if (sim->maxParticles > 0)
    count = std::min(count, sim->maxParticles - start);
  if (count <= 0)
    return 0;

  sim->hashedBufferId = -1;
  particles.resize(start + count);
  std::vector<f32x2> &currPositions = particles.positions[particles.readBufferId];
  std::vector<f32x2> &prevPositions = particles.positions[1 - particles.readBufferId];

  for (int i = 0; i < count; i++) {
    int idx = start + i;
    currPositions[idx] = pts[i];
    prevPositions[idx] = pts[i];
    particles.velocities[idx] = (f32x2){0.0f, 0.0f};
    particles.materialIds[idx] = (uint8_t)materialId;
    particles.charges[idx] = 1.0f;
    particles.reactionFlash[idx] = 0;
    if (locked) {
      particles.setLocked(idx, true);
      particles.lockedPositions[idx] = pts[i];
    } else {
      particles.setLocked(idx, false);
    }
  }

  if (buildSprings)
    pvfs_build_springs(sim, materialId, std::min(0.95f, spacingRatio * 1.35f));

  return count;
}

int pvfs_add_solid_rect(pvfs::Simulation *sim, int materialId, float minX, float minY, float maxX, float maxY, float spacingRatio, int locked, int buildSprings) {
  if (sim->materials.empty() || !(sim->kernelRadius > 0.0f) || !(spacingRatio > 0.0f) || !std::isfinite(spacingRatio))
    return 0;
  if (!std::isfinite(minX) || !std::isfinite(minY) || !std::isfinite(maxX) || !std::isfinite(maxY))
    return 0;
  if (minX > maxX)
    std::swap(minX, maxX);
  if (minY > maxY)
    std::swap(minY, maxY);

  materialId = std::max(0, std::min(materialId, (int)sim->materials.size() - 1));
  float dx = std::max(1e-2f, spacingRatio * sim->kernelRadius);
  float dy = dx * 0.8660254f; // triangular lattice for 2D structural rigidity

  std::vector<f32x2> pts;
  int row = 0;
  for (float y = minY; y <= maxY + 1e-3f; y += dy, row++) {
    float xOffset = (row & 1) ? 0.5f * dx : 0.0f;
    for (float x = minX + xOffset; x <= maxX + 1e-3f; x += dx) {
      pts.push_back((f32x2){x, y});
    }
  }

  return insertSolidPoints(sim, materialId, pts, spacingRatio, locked, buildSprings);
}

int pvfs_add_solid_rect_aligned(pvfs::Simulation *sim, int materialId, float minX, float minY, float maxX, float maxY, float spacingRatio, int locked, int buildSprings, float originX, float originY) {
  if (sim->materials.empty() || !(sim->kernelRadius > 0.0f) || !(spacingRatio > 0.0f) || !std::isfinite(spacingRatio))
    return 0;
  if (!std::isfinite(minX) || !std::isfinite(minY) || !std::isfinite(maxX) || !std::isfinite(maxY))
    return 0;
  if (!std::isfinite(originX) || !std::isfinite(originY))
    return 0;
  if (minX > maxX)
    std::swap(minX, maxX);
  if (minY > maxY)
    std::swap(minY, maxY);
  if (minX == maxX || minY == maxY)
    return 0;

  materialId = std::max(0, std::min(materialId, (int)sim->materials.size() - 1));
  float dx = std::max(1e-2f, spacingRatio * sim->kernelRadius);
  float dy = dx * 0.8660254f;
  constexpr float eps = 1e-4f;

  std::vector<f32x2> pts;
  int rowStart = (int)floorf((minY - originY - eps) / dy);
  int rowEnd = (int)ceilf((maxY - originY - eps) / dy) + 1;
  for (int row = rowStart; row < rowEnd; row++) {
    float y = originY + row * dy;
    if (y < minY - eps || y >= maxY - eps)
      continue;
    float xOffset = (row & 1) ? 0.5f * dx : 0.0f;
    int colStart = (int)floorf((minX - originX - xOffset - eps) / dx);
    int colEnd = (int)ceilf((maxX - originX - xOffset - eps) / dx) + 1;
    for (int col = colStart; col < colEnd; col++) {
      float x = originX + xOffset + col * dx;
      if (x < minX - eps || x >= maxX - eps)
        continue;
      pts.push_back((f32x2){x, y});
    }
  }

  return insertSolidPoints(sim, materialId, pts, spacingRatio, locked, buildSprings);
}

void pvfs_set_max_particles(pvfs::Simulation *sim, int maxParticles) {
  sim->maxParticles = std::max(0, maxParticles);
}

void pvfs_advance_particles(pvfs::Simulation *sim, float dt) {
  pvfs::ParticleData &particles = sim->particles;
  std::vector<f32x2> &readPos = particles.positions[particles.readBufferId];
  std::vector<f32x2> &writePos = particles.positions[1 - particles.readBufferId];

  if (writePos.size() != readPos.size()) {
    writePos.resize(readPos.size());
  }

  f32x4 posMin = {__FLT_MAX__, __FLT_MAX__, __FLT_MAX__, __FLT_MAX__};
  f32x4 posMax = {-__FLT_MAX__, -__FLT_MAX__, -__FLT_MAX__, -__FLT_MAX__};

  // f32x2 gravity_dt = {sim->gravX, sim->gravY};
  // gravity_dt *= dt;
  // f32x4 gravity_dt4 = (f32x4){gravity_dt[0], gravity_dt[1], gravity_dt[0], gravity_dt[1]};

  int doubleCount = readPos.size() / 2;

  for (int i = 0; i < doubleCount; i++) {
    f32x4 vel = *(const f32x4u *)&particles.velocities[2 * i];
    f32x4 pos = *(const f32x4u *)&readPos[2 * i] + vel * dt;
    *(f32x4u *)&writePos[2 * i] = pos;

    posMin = pmin(posMin, pos);
    posMax = pmax(posMax, pos);
  }

  f32x2 lo0 = {posMin[0], posMin[1]}, lo1 = {posMin[2], posMin[3]};
  f32x2 hi0 = {posMax[0], posMax[1]}, hi1 = {posMax[2], posMax[3]};
  f32x2 min2 = lo0 < lo1 ? lo0 : lo1;
  f32x2 max2 = hi0 > hi1 ? hi0 : hi1;

  if (readPos.size() % 2 == 1) {
    int i = readPos.size() - 1;
    f32x2 vel = particles.velocities[i];
    f32x2 pos = readPos[i] + vel * dt;
    writePos[i] = pos;

    min2 = min2 < pos ? min2 : pos;
    max2 = max2 > pos ? max2 : pos;
  }

  sim->posMin = min2;
  sim->posMax = max2;
}

void pvfs_update_hash(pvfs::Simulation *sim) {
  pvfs::SpatialHash &spatialHash = sim->spatialHash;
  if (spatialHash.numCellsX <= 0 || spatialHash.numCellsY <= 0 || !(sim->kernelRadius > 0.0f)) {
    sim->hashedBufferId = -1;
    return;
  }

  // Clear the hash
  for (int i = 0; i < spatialHash.numOccupiedCells; i++) {
    spatialHash.headParticleIds[spatialHash.occupiedCellIds[i]] = -1;
  }

  spatialHash.numOccupiedCells = 0;

  const float kernelRadius = sim->kernelRadius;
  pvfs::ParticleData &particles = sim->particles;
  std::vector<f32x2> &writePos = particles.positions[1 - particles.readBufferId];

  spatialHash.nextParticleIds.assign(writePos.size(), -1);

  int quadCount = writePos.size() / 4;

  float invR = 1.0f / kernelRadius;
  int cxMax = spatialHash.numCellsX - 1;
  int cyMax = spatialHash.numCellsY - 1;
  int ny = spatialHash.numCellsY;

  f32x4 invR4 = {invR, invR, invR, invR};
  f32x4 zeroF4 = {0.0f, 0.0f, 0.0f, 0.0f};
  f32x4 cxMaxF4 = {(float)cxMax, (float)cxMax, (float)cxMax, (float)cxMax};
  f32x4 cyMaxF4 = {(float)cyMax, (float)cyMax, (float)cyMax, (float)cyMax};

  for (int i = 0; i < quadCount; i++) {
    f32x4 p0 = *(const f32x4u *)&writePos[4 * i];
    f32x4 p1 = *(const f32x4u *)&writePos[4 * i + 2];

    f32x4 x = __builtin_shufflevector(p0, p1, 0, 2, 4, 6);
    f32x4 y = __builtin_shufflevector(p0, p1, 1, 3, 5, 7);

    // Clamp in float before int32 conversion so extreme coordinates cannot overflow int32.
    f32x4 cellX = pmin(pmax(x * invR4, zeroF4), cxMaxF4);
    f32x4 cellY = pmin(pmax(y * invR4, zeroF4), cyMaxF4);

    i32x4 cx = __builtin_convertvector(cellX, i32x4);
    i32x4 cy = __builtin_convertvector(cellY, i32x4);

    i32x4 cellId = cx * ny + cy;

    for (int j = 0; j < 4; j++) {
      int id = 4 * i + j;
      int cell = cellId[j];
      int head = spatialHash.headParticleIds[cell];
      spatialHash.headParticleIds[cell] = id;
      spatialHash.nextParticleIds[id] = head;

      if (head == -1) {
        spatialHash.occupiedCellIds[spatialHash.numOccupiedCells++] = cell;
      }
    }
  }

  for (int i = quadCount * 4; i < (int)writePos.size(); i++) {
    f32x2 pos = writePos[i];
    f32x2 cell = pos * invR;
    cell = (f32x2){std::clamp(cell[0], 0.0f, (float)cxMax), std::clamp(cell[1], 0.0f, (float)cyMax)};
    i32x2 cx = __builtin_convertvector(cell, i32x2);
    int cellId = cx[0] * ny + cx[1];

    int head = spatialHash.headParticleIds[cellId];
    spatialHash.headParticleIds[cellId] = i;
    spatialHash.nextParticleIds[i] = head;

    if (head == -1) {
      spatialHash.occupiedCellIds[spatialHash.numOccupiedCells++] = cellId;
    }
  }

  sim->hashedBufferId = 1 - particles.readBufferId;
}

void pvfs_double_density_relaxation(pvfs::Simulation *sim, float dt) {
  pvfs::SpatialHash &spatialHash = sim->spatialHash;
  int numOccupiedCells = spatialHash.numOccupiedCells;

  pvfs::Scratch &scratch = sim->scratch;
  std::vector<int> &localParticleIds = scratch.localParticleIds;
  std::vector<float> &localX = scratch.localX;
  std::vector<float> &localY = scratch.localY;
  std::vector<float> &localMass = scratch.localMass;
  std::vector<int> &localMaterialIds = scratch.localMaterialIds;

  std::vector<f32x2> &writePos = sim->particles.positions[1 - sim->particles.readBufferId];

  float kernelRadius = sim->kernelRadius;
  float kernelRadiusSq = kernelRadius * kernelRadius;
  float baseStiffness = 0.05f * sim->kernelRadius * dt * dt;

  const float restDensitySame = sim->sameSurfaceTension;
  const float restDensityDiff = sim->diffSurfaceTension;
  const float stiffness = sim->stiffness * baseStiffness;
  const float stiffnessNear = sim->stiffnessNear * baseStiffness;

  // Materials with high lockStiffness (>= 0.5) act as rigid anchored solids; cells whose entire
  // 3x3 neighborhood contains only rigidly locked particles cannot interact with any free fluid.
  uint32_t rigidLockMask = 0U;
  int matCount = std::min((int)sim->materials.size(), pvfs::kMaxMaterials);
  for (int m = 0; m < matCount; m++) {
    if (sim->materials[m].lockStiffness >= 0.5f)
      rigidLockMask |= (1U << m);
  }
  const auto &materialIds = sim->particles.materialIds;

  for (int occId = 0; occId < numOccupiedCells; occId++) {
    int cellId = spatialHash.occupiedCellIds[occId];
    int head = spatialHash.headParticleIds[cellId];
    localParticleIds.clear();

    bool allRigidLocked = rigidLockMask != 0U;
    while (head != -1) {
      localParticleIds.push_back(head);
      if (allRigidLocked) {
        uint8_t mid = materialIds[head];
        if (!sim->particles.isLocked(head) || mid >= pvfs::kMaxMaterials || !((rigidLockMask >> mid) & 1U))
          allRigidLocked = false;
      }
      int next = spatialHash.nextParticleIds[head];
      head = next;
    }

    int centerCount = localParticleIds.size();

    // iterate neighbor buckets
    int cx = cellId / spatialHash.numCellsY;
    int cy = cellId % spatialHash.numCellsY;

    int minX = cx > 0 ? cx - 1 : cx;
    int minY = cy > 0 ? cy - 1 : cy;
    int maxX = cx < spatialHash.numCellsX - 1 ? cx + 1 : cx;
    int maxY = cy < spatialHash.numCellsY - 1 ? cy + 1 : cy;

    for (int x = minX; x <= maxX; x++) {
      for (int y = minY; y <= maxY; y++) {
        int neighborCellId = x * spatialHash.numCellsY + y;

        if (neighborCellId == cellId) {
          continue;
        }

        int neighborHead = spatialHash.headParticleIds[neighborCellId];

        while (neighborHead != -1) {
          localParticleIds.push_back(neighborHead);
          if (allRigidLocked) {
            uint8_t mid = materialIds[neighborHead];
            if (!sim->particles.isLocked(neighborHead) || mid >= pvfs::kMaxMaterials || !((rigidLockMask >> mid) & 1U))
              allRigidLocked = false;
          }
          int next = spatialHash.nextParticleIds[neighborHead];
          neighborHead = next;
        }
      }
    }

    if (allRigidLocked)
      continue;

    int totalCount = localParticleIds.size();
    localX.resize(totalCount);
    localY.resize(totalCount);
    localMass.resize(totalCount);
    localMaterialIds.resize(totalCount);

    int quadCount = totalCount / 4;

    for (int j = 0; j < quadCount; j++) {
      f32x4 tmp[2];
      f32x2u *tmp2 = (f32x2u *)tmp;
      for (int k = 0; k < 4; k++) {
        int particleId = localParticleIds[4 * j + k];
        tmp2[k] = writePos[particleId];

        int matId = localMaterialIds[4 * j + k] = sim->particles.materialIds[particleId];
        localMass[4 * j + k] = sim->materials[matId].particleMass;
      }

      f32x4 x = __builtin_shufflevector(tmp[0], tmp[1], 0, 2, 4, 6);
      f32x4 y = __builtin_shufflevector(tmp[0], tmp[1], 1, 3, 5, 7);

      *(f32x4u *)&localX[4 * j] = x;
      *(f32x4u *)&localY[4 * j] = y;
    }

    for (int j = quadCount * 4; j < totalCount; j++) {
      int particleId = localParticleIds[j];
      f32x2 pos = writePos[particleId];
      localX[j] = pos[0];
      localY[j] = pos[1];
      int matId = localMaterialIds[j] = sim->particles.materialIds[particleId];
      localMass[j] = sim->materials[matId].particleMass;
    }

    // for (int i = 0; i < totalCount; i++) {
    //   f32x2 pos = writePos[localParticleIds[i]];
    //   localX[i] = pos[0];
    //   localY[i] = pos[1];
    // }

    for (int itr = 0; itr < 1; itr++)
      for (int i = 0; i < centerCount; i++) {
        float xi = localX[i];
        float yi = localY[i];
        int matId = localMaterialIds[i];

        f32x4 xi4 = {xi, xi, xi, xi};
        f32x4 yi4 = {yi, yi, yi, yi};
        i32x4 matId4 = {matId, matId, matId, matId};

        f32x4 density4 = {0, 0, 0, 0};
        f32x4 densityNear4 = {0, 0, 0, 0};
        i32x4 collisionCount4 = {0, 0, 0, 0};

        for (int j = 0; j < quadCount; j++) {
          f32x4 xj = *(const f32x4u *)&localX[4 * j];
          f32x4 yj = *(const f32x4u *)&localY[4 * j];

          f32x4 dx = xj - xi4;
          f32x4 dy = yj - yi4;
          f32x4 r2 = dx * dx + dy * dy;

          auto mask = r2 < kernelRadiusSq && r2 > 0;
          f32x4 r = __builtin_elementwise_sqrt(r2);
          f32x4 q = mask ? 1 - (r / kernelRadius) : 0;

          density4 += q * q;
          densityNear4 += q * q * q;
          collisionCount4 += mask ? 1 : 0;
        }

        float density = 0, densityNear = 0;
        int collisionCount = 0;

        for (int j = 0; j < 4; j++) {
          density += density4[j];
          densityNear += densityNear4[j];
          collisionCount += collisionCount4[j];
        }

        for (int j = quadCount * 4; j < totalCount; j++) {
          float dx = localX[j] - xi;
          float dy = localY[j] - yi;
          float r2 = dx * dx + dy * dy;

          if (r2 < kernelRadiusSq && r2 > 0) {
            float r = sqrtf(r2);
            float q = 1 - (r / kernelRadius);

            density += q * q;
            densityNear += q * q * q;
            collisionCount++;
          }
        }

        if (collisionCount == 0) {
          continue;
        }

        float pressure = stiffness * (density - restDensitySame);
        float pressureImmiscible = stiffness * (density - restDensityDiff);
        float pressureNear = stiffnessNear * densityNear;
        float mi = localMass[i];

        f32x4 mi4 = {mi, mi, mi, mi};

        f32x4 dxi4 = {0, 0, 0, 0};
        f32x4 dyi4 = {0, 0, 0, 0};

        for (int j = 0; j < quadCount; j++) {
          f32x4 xj = *(const f32x4u *)&localX[4 * j];
          f32x4 yj = *(const f32x4u *)&localY[4 * j];
          i32x4 matId_j = *(const i32x4u *)&localMaterialIds[4 * j];
          f32x4 mj = *(const f32x4u *)&localMass[4 * j];

          f32x4 dx = xj - xi4;
          f32x4 dy = yj - yi4;
          f32x4 r2 = dx * dx + dy * dy;

          auto mask = r2 < kernelRadiusSq && r2 > 0;
          f32x4 r = __builtin_elementwise_sqrt(r2);
          f32x4 q = 1 - (r / kernelRadius);

          f32x4 pq = matId4 == matId_j ? (pressure * q) : (pressureImmiscible * q);

          // Clamp the pairwise push to the overlap so a dense clump cannot fling particles.
          // Guard the denominator against r == 0 (self-interaction) so -ffast-math never sees 0/0.
          f32x4 safeR = pmax(r, (f32x4){1e-12f, 1e-12f, 1e-12f, 1e-12f});
          f32x4 D = pmin(pq + pressureNear * q * q, kernelRadius - r) / safeR;
          D = mask ? D : 0;

          f32x4 m_ratio = mi4 / (mi4 + mj);

          f32x4 dispX = D * dx;
          f32x4 dispY = D * dy;

          dxi4 += dispX * (1.0f - m_ratio);
          dyi4 += dispY * (1.0f - m_ratio);

          *(f32x4u *)&localX[4 * j] = xj + dispX * m_ratio;
          *(f32x4u *)&localY[4 * j] = yj + dispY * m_ratio;
        }

        float dxi = 0, dyi = 0;

        for (int j = 0; j < 4; j++) {
          dxi += dxi4[j];
          dyi += dyi4[j];
        }

        for (int j = quadCount * 4; j < totalCount; j++) {
          float xj = localX[j];
          float yj = localY[j];
          int matId_j = localMaterialIds[j];
          float mj = localMass[j];

          float dx = xj - xi;
          float dy = yj - yi;
          float r2 = dx * dx + dy * dy;

          if (r2 < kernelRadiusSq && r2 > 0) {
            float r = sqrtf(r2);
            float q = 1 - (r / kernelRadius);

            float pq = matId == matId_j ? (pressure * q) : (pressureImmiscible * q);

            float D = std::min(pq + pressureNear * q * q, kernelRadius - r) / r;

            float dispX = D * dx;
            float dispY = D * dy;

            float m_ratio = mi / (mi + mj);

            dxi += dispX * (1.0f - m_ratio);
            dyi += dispY * (1.0f - m_ratio);
            localX[j] += dispX * m_ratio;
            localY[j] += dispY * m_ratio;
          }
        }

        if (collisionCount > 0) {
          localX[i] -= dxi;
          localY[i] -= dyi;
        }
      }

    // write back
    // for (int i = 0; i < totalCount; i++) {
    //   writePos[localParticleIds[i]] = (f32x2){localX[i], localY[i]};
    // }

    for (int i = 0; i < quadCount; i++) {
      f32x4 x = *(const f32x4u *)&localX[4 * i];
      f32x4 y = *(const f32x4u *)&localY[4 * i];

      f32x4 tmp[2];

      tmp[0] = __builtin_shufflevector(x, y, 0, 4, 1, 5);
      tmp[1] = __builtin_shufflevector(x, y, 2, 6, 3, 7);

      const f32x2u *tmp2 = (const f32x2u *)tmp;

      for (int j = 0; j < 4; j++) {
        writePos[localParticleIds[4 * i + j]] = tmp2[j];
      }
    }

    for (int i = quadCount * 4; i < totalCount; i++) {
      writePos[localParticleIds[i]] = (f32x2){localX[i], localY[i]};
    }
  }
}

void pvfs_update_velocities(pvfs::Simulation *sim, float dt) {
  if (!(dt > 0.0f) || !std::isfinite(dt))
    return;
  pvfs::ParticleData &particles = sim->particles;
  std::vector<f32x2> &readPos = particles.positions[particles.readBufferId];
  std::vector<f32x2> &writePos = particles.positions[1 - particles.readBufferId];
  std::vector<f32x2> &velocities = particles.velocities;

  f32x2 boundMin = {5, 5};
  f32x2 boundMax = {sim->width - 5, sim->height - 5};
  f32x4 boundMin4 = {boundMin[0], boundMin[1], boundMin[0], boundMin[1]};
  f32x4 boundMax4 = {boundMax[0], boundMax[1], boundMax[0], boundMax[1]};

  int doubleCount = readPos.size() / 2;

  f32x2 gravity_dt = {sim->gravX, sim->gravY};
  gravity_dt *= dt;

  f32x4 gravity_dt4 = (f32x4){gravity_dt[0], gravity_dt[1], gravity_dt[0], gravity_dt[1]};

  const float maxStep = sim->maxStepKernels * sim->kernelRadius;
  const float maxStepSq = maxStep * maxStep;
  const f32x4 maxStepSq4 = {maxStepSq, maxStepSq, maxStepSq, maxStepSq};
  const f32x4 maxStep4 = {maxStep, maxStep, maxStep, maxStep};
  const f32x4 one4 = {1, 1, 1, 1};

  const bool customGrav = sim->hasCustomGravity;
  const std::vector<uint8_t> &matIds = particles.materialIds;

  for (int i = 0; i < doubleCount; i++) {
    f32x4 pos = *(const f32x4u *)&writePos[2 * i];
    f32x4 posClamp = pmin(pmax(pos, boundMin4), boundMax4);
    pos += 0.5f * (posClamp - pos);

    f32x4 prev = *(const f32x4u *)&readPos[2 * i];
    f32x4 delta = pos - prev;
    f32x4 sq = delta * delta;
    f32x4 lenSq = sq + __builtin_shufflevector(sq, sq, 1, 0, 3, 2); // per-particle x^2 + y^2 in both lanes
    f32x4 scale = lenSq > maxStepSq4 ? maxStep4 / __builtin_elementwise_sqrt(lenSq) : one4;
    delta *= scale;

    *(f32x4u *)&writePos[2 * i] = pos;
    if (customGrav) {
      float g0 = sim->materials[matIds[2 * i]].gravityScale;
      float g1 = sim->materials[matIds[2 * i + 1]].gravityScale;
      f32x4 gScale = {g0, g0, g1, g1};
      *(f32x4u *)&velocities[2 * i] = delta / dt + gravity_dt4 * gScale;
    } else {
      *(f32x4u *)&velocities[2 * i] = delta / dt + gravity_dt4;
    }
  }

  if (readPos.size() % 2 == 1) {
    int i = readPos.size() - 1;
    f32x2 pos = writePos[i];
    f32x2 posClamp = pos < boundMin ? boundMin : (pos > boundMax ? boundMax : pos);
    pos += 0.5f * (posClamp - pos);

    f32x2 delta = pos - readPos[i];
    float lenSq = delta[0] * delta[0] + delta[1] * delta[1];
    if (lenSq > maxStepSq)
      delta *= maxStep / sqrtf(lenSq);

    writePos[i] = pos;
    float g = customGrav ? sim->materials[matIds[i]].gravityScale : 1.0f;
    velocities[i] = delta / dt + gravity_dt * g;
  }
}

void pvfs_filter_velocities(pvfs::Simulation *sim, float dt) {
  pvfs::SpatialHash &spatialHash = sim->spatialHash;
  int numOccupiedCells = spatialHash.numOccupiedCells;

  float window = 0.05f * sim->kernelRadius;

  for (int occId = 0; occId < numOccupiedCells; occId++) {
    int cellId = spatialHash.occupiedCellIds[occId];
    int head = spatialHash.headParticleIds[cellId];

    f32x2 momentumSum = {0.0f, 0.0f};
    float massSum = 0.0f;

    while (head != -1) {
      f32x2 vel = sim->particles.velocities[head];
      float mass = sim->materials[sim->particles.materialIds[head]].particleMass;
      momentumSum += mass * vel;
      massSum += mass;

      int next = spatialHash.nextParticleIds[head];
      head = next;
    }

    if (!(massSum > 0.0f))
      continue;

    f32x2 avgVel = momentumSum / massSum;

    // clamp velocities to window around average

    f32x2 minVel = avgVel - window;
    f32x2 maxVel = avgVel + window;

    head = spatialHash.headParticleIds[cellId];

    while (head != -1) {
      f32x2 vel = sim->particles.velocities[head];
      f32x2 clampedVel = vel < minVel ? minVel : (vel > maxVel ? maxVel : vel);
      sim->particles.velocities[head] = clampedVel;

      int next = spatialHash.nextParticleIds[head];
      head = next;
    }
  }
}

void pvfs_apply_position_locks(pvfs::Simulation *sim) {
  auto &particles = sim->particles;
  auto &lockedBitset = particles.lockedBitset;
  auto &writePos = particles.positions[1 - particles.readBufferId];
  auto &lockPos = particles.lockedPositions;

  int count = writePos.size();

  for (int i = 0; i < (int)lockedBitset.size(); i++) {
    uint32_t mask = lockedBitset[i];

    while (mask != 0U) {
      int j = __builtin_ctz(mask);
      mask &= mask - 1U;
      int particleId = 32 * i + j;
      if (particleId < count) {
        uint8_t mid = particles.materialIds[particleId];
        float pull = (mid < sim->materials.size() ? sim->materials[mid].lockStiffness : 0.1f) * particles.charges[particleId];
        writePos[particleId] += pull * (lockPos[particleId] - writePos[particleId]);
      }
    }
  }
}

void pvfs_update_sim_before_collisions(pvfs::Simulation *sim, float dt) {
  pvfs_advance_particles(sim, dt);
  if (sim->removeNonFinite())
    sim->hashedBufferId = -1;
  pvfs_update_hash(sim);
  if (sim->hasChemistry)
    pvfs_step_chemistry(sim, dt);
  pvfs_double_density_relaxation(sim, dt);
  if (sim->hasSprings)
    pvfs_step_springs(sim, dt);

  // Limit unconstrained movement before colliders project particles out of solids.
  // Collision corrections may exceed this limit; clipping them would undo them.
  auto &particles = sim->particles;
  auto &previous = particles.positions[particles.readBufferId];
  auto &current = particles.positions[1 - particles.readBufferId];
  const float maxStep = sim->maxStepKernels * sim->kernelRadius;
  const float maxStepSq = maxStep * maxStep;
  for (size_t i = 0; i < current.size(); ++i) {
    f32x2 delta = current[i] - previous[i];
    float lengthSq = delta[0] * delta[0] + delta[1] * delta[1];
    if (lengthSq > maxStepSq)
      current[i] = previous[i] + delta * (maxStep / sqrtf(lengthSq));
  }
  // Relaxation, springs, and the movement cap changed positions after the hash was built.
  sim->hashedBufferId = -1;
}

void pvfs_update_sim_after_collisions(pvfs::Simulation *sim, float dt) {
  pvfs_apply_position_locks(sim);
  pvfs_update_velocities(sim, dt);
  pvfs_filter_velocities(sim, dt);

  sim->particles.readBufferId = 1 - sim->particles.readBufferId;
}

float *pvfs_get_particle_positions(pvfs::Simulation *sim) {
  pvfs::ParticleData &particles = sim->particles;
  std::vector<f32x2> &currPositions = particles.positions[particles.readBufferId];
  return (float *)currPositions.data();
}

uint8_t *pvfs_get_particle_material_ids(pvfs::Simulation *sim) {
  pvfs::ParticleData &particles = sim->particles;
  return particles.materialIds.data();
}

float *pvfs_get_particle_charges(pvfs::Simulation *sim) {
  return sim->particles.charges.data();
}

uint8_t *pvfs_get_particle_reaction_flash(pvfs::Simulation *sim) {
  return sim->particles.reactionFlash.data();
}

int pvfs_get_particle_count(pvfs::Simulation *sim) {
  pvfs::ParticleData &particles = sim->particles;
  std::vector<f32x2> &currPositions = particles.positions[particles.readBufferId];
  return currPositions.size();
}

float pvfs_get_kernel_radius(pvfs::Simulation *sim) {
  return sim->kernelRadius;
}

void pvfs_dampen_sim(pvfs::Simulation *sim, float velocityMul) {
  pvfs::ParticleData &particles = sim->particles;
  std::vector<f32x2> &velocities = particles.velocities;

  for (int i = 0; i < velocities.size(); i++) {
    velocities[i] *= velocityMul;
  }
}

void pvfs_set_sim_gravity(pvfs::Simulation *sim, float x, float y) {
  if (!std::isfinite(x) || !std::isfinite(y))
    return;
  sim->gravUnitX = x;
  sim->gravUnitY = y;
  sim->gravX = 0.005f * x * sim->kernelRadius;
  sim->gravY = 0.005f * y * sim->kernelRadius;
}

void pvfs_set_parameters(pvfs::Simulation *sim, float sameSurfaceTension, float diffSurfaceTension, float stiffness, float stiffnessNear, float pMass0, float pMass1, float pMass2, float pMass3) {
  sim->sameSurfaceTension = sameSurfaceTension;
  sim->diffSurfaceTension = diffSurfaceTension;
  sim->stiffness = stiffness;
  sim->stiffnessNear = stiffnessNear;

  float masses[4] = {pMass0, pMass1, pMass2, pMass3};
  int count = std::min((int)sim->materials.size(), 4);
  for (int i = 0; i < count; i++) {
    sim->materials[i].particleMass = safeMass(masses[i]);
  }
}

void pvfs_set_material_physics(pvfs::Simulation *sim, int materialId, float particleMass, float gravityScale, float lockStiffness) {
  if (materialId < 0 || materialId >= (int)sim->materials.size())
    return;
  pvfs::Material &m = sim->materials[materialId];
  m.particleMass = safeMass(particleMass);
  m.gravityScale = std::isfinite(gravityScale) ? gravityScale : 1.0f;
  m.lockStiffness = std::isfinite(lockStiffness) ? std::clamp(lockStiffness, 0.0f, 1.0f) : 0.1f;
  sim->refreshFeatureFlags();
}

void pvfs_set_material_phase(pvfs::Simulation *sim, int materialId, float decayRate, float surfacePopDensity, int depletedMaterialId, float depletedCharge, float unlockCharge) {
  if (materialId < 0 || materialId >= (int)sim->materials.size())
    return;
  pvfs::Material &m = sim->materials[materialId];
  m.decayRate = std::isfinite(decayRate) ? std::max(0.0f, decayRate) : 0.0f;
  m.surfacePopDensity = std::isfinite(surfacePopDensity) ? std::max(0.0f, surfacePopDensity) : 0.0f;
  if (depletedMaterialId == pvfs::kMatEvaporate || depletedMaterialId == pvfs::kMatKeep)
    m.depletedMaterialId = (int8_t)depletedMaterialId;
  else if (depletedMaterialId >= 0 && depletedMaterialId < pvfs::kMaxMaterials)
    m.depletedMaterialId = (int8_t)depletedMaterialId;
  else
    m.depletedMaterialId = pvfs::kMatKeep;
  m.depletedCharge = std::isfinite(depletedCharge) ? std::clamp(depletedCharge, 0.0f, 1.0f) : 1.0f;
  m.unlockCharge = std::isfinite(unlockCharge) ? std::clamp(unlockCharge, 0.0f, 1.0f) : 0.0f;
  sim->refreshFeatureFlags();
}

void pvfs_set_max_step(pvfs::Simulation *sim, float kernelMultiples) {
  sim->maxStepKernels = std::isfinite(kernelMultiples) && kernelMultiples > 0.0f ? kernelMultiples : 4.0f;
}

int pvfs_get_dropped_count(pvfs::Simulation *sim) {
  return sim->particles.droppedCount;
}

int pvfs_check_finite(pvfs::Simulation *sim) {
  return sim->particles.firstNonFinite();
}

void pvfs_nbody(pvfs::Simulation *sim, float strength) {
  int writeId = 1 - sim->particles.readBufferId;
  if (!sim->hashDescribes(writeId))
    return;

  strength *= 0.025f * sim->kernelRadius;

  auto &spatialHash = sim->spatialHash;
  int numOccupiedCells = spatialHash.numOccupiedCells;
  if (numOccupiedCells <= 0)
    return;
  int numNbodies = ((numOccupiedCells + 3) / 4) * 4; // for simd

  pvfs::ParticleData &particles = sim->particles;
  std::vector<f32x2> &writePos = particles.positions[writeId];

  auto &nbody_x = sim->scratch.nbodyX;
  auto &nbody_y = sim->scratch.nbodyY;
  auto &nbody_mass = sim->scratch.nbodyMass;
  auto &nbody_ax = sim->scratch.nbodyAx;
  auto &nbody_ay = sim->scratch.nbodyAy;

  nbody_x.resize(numNbodies);
  nbody_y.resize(numNbodies);
  nbody_mass.resize(numNbodies);
  nbody_ax.resize(numNbodies);
  nbody_ay.resize(numNbodies);

  for (int occId = 0; occId < numOccupiedCells; occId++) {
    int cellId = spatialHash.occupiedCellIds[occId];
    int head = spatialHash.headParticleIds[cellId];

    f32x2 posSum = {0, 0};
    float mass = 0;

    while (head != -1) {
      f32x2 pos = writePos[head];
      float m = sim->materials[sim->particles.materialIds[head]].particleMass;

      posSum += m * pos;
      mass += m;

      head = spatialHash.nextParticleIds[head];
    }

    if (mass > 0.0f) {
      posSum /= mass;
      nbody_x[occId] = posSum[0];
      nbody_y[occId] = posSum[1];
      nbody_mass[occId] = mass;
    } else {
      nbody_x[occId] = 0;
      nbody_y[occId] = 0;
      nbody_mass[occId] = 0;
    }
  }

  // zero out remaining nbody data
  for (int i = numOccupiedCells; i < numNbodies; i++) {
    nbody_x[i] = 0;
    nbody_y[i] = 0;
    nbody_mass[i] = 0;
  }

  for (int i = 0; i < numOccupiedCells; i++) {
    f32x4 ax4 = {0, 0, 0, 0};
    f32x4 ay4 = {0, 0, 0, 0};

    float xi = nbody_x[i];
    float yi = nbody_y[i];

    for (int j = 0; j < numNbodies; j += 4) {
      f32x4 dx = *(const f32x4u *)&nbody_x[j] - xi;
      f32x4 dy = *(const f32x4u *)&nbody_y[j] - yi;
      f32x4 r2 = dx * dx + dy * dy;
      f32x4 r = __builtin_elementwise_sqrt(r2);

      auto mask = r2 > 0;

      f32x4 mj = *(const f32x4u *)&nbody_mass[j];
      f32x4 f = strength * mj / (r2 + 1.0f) / r;
      f = mask ? f : 0;

      ax4 += f * dx;
      ay4 += f * dy;
    }

    nbody_ax[i] = ax4[0] + ax4[1] + ax4[2] + ax4[3];
    nbody_ay[i] = ay4[0] + ay4[1] + ay4[2] + ay4[3];
  }

  for (int occId = 0; occId < numOccupiedCells; occId++) {
    int cellId = spatialHash.occupiedCellIds[occId];
    int head = spatialHash.headParticleIds[cellId];
    f32x2 acc = {nbody_ax[occId], nbody_ay[occId]};

    while (head != -1) {
      writePos[head] += acc;
      head = spatialHash.nextParticleIds[head];
    }
  }
}
