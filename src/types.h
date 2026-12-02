#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <vector>
#ifdef __EMSCRIPTEN__
#include <emscripten.h>
#else
#define EMSCRIPTEN_KEEPALIVE
#endif
#ifdef __wasm_simd128__
#include <wasm_simd128.h>
#endif

typedef float f32x2 __attribute__((__vector_size__(8), __aligned__(8)));
typedef float f32x2u __attribute__((__vector_size__(8), __aligned__(1), __may_alias__));
typedef float f32x4 __attribute__((__vector_size__(16), __aligned__(16)));
typedef float f32x4u __attribute__((__vector_size__(16), __aligned__(1), __may_alias__));
typedef int i32x4 __attribute__((__vector_size__(16), __aligned__(16)));
typedef int i32x4u __attribute__((__vector_size__(16), __aligned__(1), __may_alias__));
typedef int i32x2 __attribute__((__vector_size__(8), __aligned__(8)));

inline f32x4 pmax(f32x4 a, f32x4 b) {
#ifdef __wasm_simd128__
  return wasm_f32x4_pmax(a, b);
#else
  return a > b ? a : b;
#endif
}

inline f32x4 pmin(f32x4 a, f32x4 b) {
#ifdef __wasm_simd128__
  return wasm_f32x4_pmin(a, b);
#else
  return a < b ? a : b;
#endif
}

inline bool anyTrue(i32x4 mask) {
#ifdef __wasm_simd128__
  return wasm_v128_any_true((v128_t)mask);
#else
  return (mask[0] | mask[1] | mask[2] | mask[3]) != 0;
#endif
}

namespace pvfs {
struct Material {
  float particleMass;
  float restDensity;
  float stiffness;
  float stiffnessNear;
};

struct ParticleData {
  std::vector<f32x2> positions[2];
  std::vector<f32x2> velocities;
  std::vector<uint8_t> materialIds;
  std::vector<uint32_t> lockedBitset;
  std::vector<f32x2> lockedPositions;
  int readBufferId;

  // Particles removed because a position or velocity stopped being finite. Cumulative.
  int droppedCount = 0;

  void resize(int size) {
    size = std::max(0, size);
    positions[0].resize(size);
    positions[1].resize(size);
    velocities.resize(size);
    materialIds.resize(size);
    lockedBitset.resize((size + 31) / 32, 0U);
    if ((size & 31) != 0)
      lockedBitset.back() &= (1U << (size & 31)) - 1U;
    lockedPositions.resize(size);
  }

  inline bool isLocked(int i) const {
    return lockedBitset[i / 32] & (1U << (i % 32));
  }

  inline void setLocked(int i, bool locked) {
    uint32_t mask = 1U << (i % 32);
    if (locked)
      lockedBitset[i / 32] |= mask;
    else
      lockedBitset[i / 32] &= ~mask;
  }

  // Removes every particle for which keep(i) is false, preserving order and keeping all
  // per-particle arrays aligned. Returns the number of particles removed.
  template <typename Keep> int compact(Keep keep) {
    auto &posA = positions[0];
    auto &posB = positions[1];
    int count = posA.size();
    int writeIndex = 0;

    for (int i = 0; i < count; i++) {
      if (!keep(i))
        continue;

      if (writeIndex != i) {
        posA[writeIndex] = posA[i];
        posB[writeIndex] = posB[i];
        velocities[writeIndex] = velocities[i];
        materialIds[writeIndex] = materialIds[i];
        lockedPositions[writeIndex] = lockedPositions[i];
        setLocked(writeIndex, isLocked(i));
      }

      writeIndex++;
    }

    int removed = count - writeIndex;
    if (removed)
      resize(writeIndex);
    return removed;
  }

  // True when both position buffers and the velocity of particle i are finite.
  // (x != x) catches NaN; |x| < FLT_MAX catches infinity. Lane math on one f32x4 per array.
  inline bool isFinite(int i) const {
    f32x2 a = positions[0][i], b = positions[1][i], v = velocities[i];
    f32x4 ab = {a[0], a[1], b[0], b[1]};
    f32x4 vv = {v[0], v[1], v[0], v[1]};
    i32x4 bad = (ab != ab) | (vv != vv) | (__builtin_elementwise_abs(ab) > __FLT_MAX__) | (__builtin_elementwise_abs(vv) > __FLT_MAX__);
    return !anyTrue(bad);
  }

  // Drops any particle whose position (either buffer) or velocity is NaN or infinite.
  int removeNonFinite() {
    int removed = compact([&](int i) { return isFinite(i); });
    droppedCount += removed;
    return removed;
  }

  // Index of the first particle with a non-finite position or velocity, or -1.
  int firstNonFinite() const {
    int count = positions[0].size();
    for (int i = 0; i < count; i++) {
      if (!isFinite(i))
        return i;
    }
    return -1;
  }
};

struct SpatialHash {
  std::vector<int> headParticleIds;
  std::vector<int> nextParticleIds;
  std::vector<int> occupiedCellIds;
  int numCellsX, numCellsY;
  int numOccupiedCells;

  void resize(int numCellsX, int numCellsY, int maxParticles) {
    this->numCellsX = numCellsX;
    this->numCellsY = numCellsY;

    int numCells = numCellsX * numCellsY;

    headParticleIds.resize(numCells, -1);
    occupiedCellIds.resize(numCells);
  }

  // Cells are column-major: id = x * numCellsY + y. Bounds are clamped to the grid.
  inline int getCellId(int x, int y) const {
    return x * numCellsY + y;
  }

  void getCellBounds(float kernelRadius, float minX, float minY, float maxX, float maxY, int &outMinX, int &outMinY, int &outMaxX, int &outMaxY) const {
    if (numCellsX <= 0 || numCellsY <= 0 || !(kernelRadius > 0.0f) ||
        !std::isfinite(minX) || !std::isfinite(minY) || !std::isfinite(maxX) || !std::isfinite(maxY)) {
      outMinX = 1;
      outMinY = 1;
      outMaxX = 0;
      outMaxY = 0;
      return;
    }

    float fMinX = std::clamp(floorf(minX / kernelRadius), 0.0f, (float)(numCellsX - 1));
    float fMinY = std::clamp(floorf(minY / kernelRadius), 0.0f, (float)(numCellsY - 1));
    float fMaxX = std::clamp(ceilf(maxX / kernelRadius), 0.0f, (float)(numCellsX - 1));
    float fMaxY = std::clamp(ceilf(maxY / kernelRadius), 0.0f, (float)(numCellsY - 1));

    outMinX = (int)fMinX;
    outMinY = (int)fMinY;
    outMaxX = (int)fMaxX;
    outMaxY = (int)fMaxY;
  }
};

struct Scratch {
  std::vector<int> localParticleIds;
  std::vector<float> localX, localY, localMass;
  std::vector<int> localMaterialIds;
  std::vector<float> nbodyX, nbodyY, nbodyMass, nbodyAx, nbodyAy;
};

struct Simulation {
  std::vector<Material> materials;
  ParticleData particles;
  SpatialHash spatialHash;
  Scratch scratch;

  float width, height;
  float kernelRadius;

  f32x2 posMin, posMax;

  // Parameters
  float sameSurfaceTension = 2.0f;
  float diffSurfaceTension = 0.0f;
  float stiffness = 1.0f;
  float stiffnessNear = 1.0f;

  float gravX = 0.0f;
  float gravY = 0.0f;

  // Largest distance a particle may travel in one step, in kernel radii. Bounds the
  // velocity derived from position deltas so a hard push cannot run away to infinity.
  float maxStepKernels = 4.0f;

  // Upper bound on particle count enforced by the add calls; 0 means unlimited.
  int maxParticles = 0;

  // Scratch outputs handed to JavaScript by pointer so callers need no allocator.
  float queryOut[16] = {};
  std::vector<uint16_t> gridCounts;
  std::vector<float> ops;

  // Which position buffer the spatial hash currently describes, or -1 when stale.
  // Rebuilt every step; invalidated by anything that adds, removes or teleports particles.
  int hashedBufferId = -1;

  inline bool hashDescribes(int bufferId) const {
    return hashedBufferId == bufferId && spatialHash.nextParticleIds.size() >= particles.positions[bufferId].size();
  }
};

// Visits every particle whose position in `bufferId` may lie inside the box. Walks the
// spatial hash when it describes that buffer, otherwise every particle. Particles outside
// the grid are hashed into its edge cells, so the clamped cell walk still reaches them.
template <typename Fn>
inline void forEachParticleNear(const Simulation *sim, int bufferId, float minX, float minY, float maxX, float maxY, Fn fn) {
  int count = sim->particles.positions[bufferId].size();

  if (!sim->hashDescribes(bufferId)) {
    for (int id = 0; id < count; id++)
      fn(id);
    return;
  }

  const SpatialHash &hash = sim->spatialHash;
  int cellMinX, cellMinY, cellMaxX, cellMaxY;
  hash.getCellBounds(sim->kernelRadius, minX, minY, maxX, maxY, cellMinX, cellMinY, cellMaxX, cellMaxY);

  for (int cx = cellMinX; cx <= cellMaxX; cx++) {
    for (int cy = cellMinY; cy <= cellMaxY; cy++) {
      for (int id = hash.headParticleIds[hash.getCellId(cx, cy)]; id != -1; id = hash.nextParticleIds[id])
        fn(id);
    }
  }
}
} // namespace pvfs
