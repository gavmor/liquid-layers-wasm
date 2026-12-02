#include "pvfs_query.h"

namespace {

struct Accumulator {
  uint32_t fields;
  int count = 0;
  int perMaterial[4] = {0, 0, 0, 0};
  int locked = 0;
  float mass = 0.0f;
  f32x2 massPos = {0, 0};
  f32x2 massVel = {0, 0};
  f32x2 boundsMin = {__FLT_MAX__, __FLT_MAX__};
  f32x2 boundsMax = {-__FLT_MAX__, -__FLT_MAX__};
  float energy = 0.0f;
  float nearestSq = __FLT_MAX__;

  inline void add(const pvfs::Simulation *sim, int i, f32x2 pos, float distSqToCentre) {
    const pvfs::ParticleData &particles = sim->particles;
    int material = particles.materialIds[i];

    count++;
    if (material < 4)
      perMaterial[material]++;

    if (fields & (PVFS_Q_CENTROID | PVFS_Q_VELOCITY | PVFS_Q_ENERGY)) {
      float m = sim->materials[material].particleMass;
      mass += m;
      if (fields & PVFS_Q_CENTROID)
        massPos += m * pos;
      if (fields & (PVFS_Q_VELOCITY | PVFS_Q_ENERGY)) {
        f32x2 v = particles.velocities[i];
        massVel += m * v;
        f32x2 v2 = v * v;
        energy += 0.5f * m * (v2[0] + v2[1]);
      }
    }
    if (fields & PVFS_Q_BOUNDS) {
      boundsMin = pos < boundsMin ? pos : boundsMin;
      boundsMax = pos > boundsMax ? pos : boundsMax;
    }
    if ((fields & PVFS_Q_LOCKED) && particles.isLocked(i))
      locked++;
    if (fields & PVFS_Q_NEAREST)
      nearestSq = std::min(nearestSq, distSqToCentre);
  }

  void write(float *out) const {
    if (!out)
      return;
    if (fields & PVFS_Q_COUNT) {
      out[0] = count;
      for (int m = 0; m < 4; m++)
        out[1 + m] = perMaterial[m];
    }
    if (fields & PVFS_Q_CENTROID) {
      f32x2 c = mass > 0.0f ? massPos / mass : (f32x2){0, 0};
      out[5] = c[0];
      out[6] = c[1];
    }
    if (fields & PVFS_Q_VELOCITY) {
      f32x2 v = mass > 0.0f ? massVel / mass : (f32x2){0, 0};
      out[7] = v[0];
      out[8] = v[1];
    }
    if (fields & PVFS_Q_BOUNDS) {
      bool any = count > 0;
      out[9] = any ? boundsMin[0] : 0;
      out[10] = any ? boundsMin[1] : 0;
      out[11] = any ? boundsMax[0] : 0;
      out[12] = any ? boundsMax[1] : 0;
    }
    if (fields & PVFS_Q_ENERGY)
      out[13] = energy;
    if (fields & PVFS_Q_LOCKED)
      out[14] = locked;
    if (fields & PVFS_Q_NEAREST)
      out[15] = count > 0 ? sqrtf(nearestSq) : -1.0f;
  }
};

// Visits particles in the read buffer inside the box, filtered by material, and hands
// each match to the accumulator along with its squared distance to `centre`.
template <typename Inside>
int runQuery(pvfs::Simulation *sim, float minX, float minY, float maxX, float maxY, f32x2 centre, uint32_t materialMask, uint32_t fieldMask, float *out, Inside inside) {
  const pvfs::ParticleData &particles = sim->particles;
  const std::vector<f32x2> &pos = particles.positions[particles.readBufferId];
  Accumulator acc{fieldMask};

  pvfs::forEachParticleNear(sim, particles.readBufferId, minX, minY, maxX, maxY, [&](int i) {
    uint8_t matId = particles.materialIds[i];
    if (matId >= 32 || !((materialMask >> matId) & 1U))
      return;
    f32x2 p = pos[i];
    f32x2 d = p - centre;
    f32x2 d2 = d * d;
    float distSq = d2[0] + d2[1];
    if (inside(p, distSq))
      acc.add(sim, i, p, distSq);
  });

  acc.write(out);
  return acc.count;
}

} // namespace

int pvfs_query_circle(pvfs::Simulation *sim, float x, float y, float radius, uint32_t materialMask, uint32_t fieldMask, float *out) {
  float radiusSq = radius * radius;
  return runQuery(sim, x - radius, y - radius, x + radius, y + radius, (f32x2){x, y}, materialMask, fieldMask, out,
                  [&](f32x2, float distSq) { return distSq < radiusSq; });
}

int pvfs_query_rect(pvfs::Simulation *sim, float minX, float minY, float maxX, float maxY, uint32_t materialMask, uint32_t fieldMask, float *out) {
  f32x2 lo = {minX, minY}, hi = {maxX, maxY};
  f32x2 centre = 0.5f * (lo + hi);
  return runQuery(sim, minX, minY, maxX, maxY, centre, materialMask, fieldMask, out,
                  [&](f32x2 p, float) { return p[0] >= minX && p[0] < maxX && p[1] >= minY && p[1] < maxY; });
}

float *pvfs_query_out(pvfs::Simulation *sim) {
  return sim->queryOut;
}

uint16_t *pvfs_fill_grid(pvfs::Simulation *sim, int cols, int rows) {
  cols = std::max(1, cols);
  rows = std::max(1, rows);
  sim->gridCounts.assign((size_t)cols * rows * 4, 0);
  uint16_t *outCounts = sim->gridCounts.data();
  if (!(sim->width > 0.0f) || !(sim->height > 0.0f))
    return outCounts;

  const pvfs::ParticleData &particles = sim->particles;
  const std::vector<f32x2> &pos = particles.positions[particles.readBufferId];
  int count = pos.size();

  f32x2 scale = {cols / sim->width, rows / sim->height};
  f32x2 maxCell = {(float)(cols - 1), (float)(rows - 1)};
  f32x2 zero = {0, 0};

  for (int i = 0; i < count; i++) {
    int material = particles.materialIds[i];
    if (material >= 4)
      continue;
    f32x2 p = pos[i];
    if (!std::isfinite(p[0]) || !std::isfinite(p[1]))
      continue;
    f32x2 cell = __builtin_elementwise_floor(p * scale);
    cell = cell < zero ? zero : (cell > maxCell ? maxCell : cell);
    int index = ((int)cell[1] * cols + (int)cell[0]) * 4 + material;
    if (outCounts[index] < 65535)
      outCounts[index]++;
  }

  return outCounts;
}
