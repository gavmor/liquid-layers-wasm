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
static constexpr int kMaxMaterials = 16;
static constexpr int8_t kMatKeep = -1;
static constexpr int8_t kMatEvaporate = -2;

struct Material {
  float particleMass;
  float restDensity;
  float stiffness;
  float stiffnessNear;

  // Extended per-material physics, phase-transition, and viscoelastic spring parameters.
  // Defaults preserve original multi-phase fluid behavior bit-for-bit.
  float gravityScale = 1.0f;
  float lockStiffness = 0.1f;
  float decayRate = 0.0f;
  float surfacePopDensity = 0.0f;
  float depletedCharge = 1.0f;
  float unlockCharge = 0.0f;
  float springStiffness = 0.0f;
  float springYield = 0.1f;
  float springPlasticity = 0.3f;
  float springBreakCharge = 0.35f;
  float springFormRatio = 0.0f;
  int8_t depletedMaterialId = kMatKeep;
};

struct ReactionRule {
  float rate = 0.0f;
  float stoich = 0.0f;
  float gasChance = 0.0f;
  float fizzImpulse = 0.0f;
  int8_t gasMaterialId = kMatKeep;
};

struct Spring {
  int a;
  int b;
  float restLength;
};

struct ParticleData {
  std::vector<f32x2> positions[2];
  std::vector<f32x2> velocities;
  std::vector<uint8_t> materialIds;
  std::vector<float> charges;
  std::vector<uint8_t> reactionFlash;
  std::vector<uint32_t> lockedBitset;
  std::vector<f32x2> lockedPositions;
  int readBufferId;

  // Particles removed because a position or velocity stopped being finite. Cumulative.
  int droppedCount = 0;

  void resize(int size) {
    size = std::max(0, size);
    int oldSize = positions[0].size();
    positions[0].resize(size);
    positions[1].resize(size);
    velocities.resize(size);
    materialIds.resize(size);
    charges.resize(size, 1.0f);
    reactionFlash.resize(size, 0);
    lockedBitset.resize((size + 31) / 32, 0U);
    if ((size & 31) != 0)
      lockedBitset.back() &= (1U << (size & 31)) - 1U;
    lockedPositions.resize(size);
    if (size > oldSize) {
      std::fill(charges.begin() + oldSize, charges.end(), 1.0f);
      std::fill(reactionFlash.begin() + oldSize, reactionFlash.end(), (uint8_t)0);
    }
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
  // per-particle arrays aligned. If `remap` is non-null, writes new index (or -1) per old index.
  template <typename Keep> int compact(Keep keep, std::vector<int> *remap = nullptr) {
    auto &posA = positions[0];
    auto &posB = positions[1];
    int count = posA.size();
    if (remap)
      remap->resize(count);
    int writeIndex = 0;

    for (int i = 0; i < count; i++) {
      if (!keep(i)) {
        if (remap)
          (*remap)[i] = -1;
        continue;
      }

      if (remap)
        (*remap)[i] = writeIndex;

      if (writeIndex != i) {
        posA[writeIndex] = posA[i];
        posB[writeIndex] = posB[i];
        velocities[writeIndex] = velocities[i];
        materialIds[writeIndex] = materialIds[i];
        charges[writeIndex] = charges[i];
        reactionFlash[writeIndex] = reactionFlash[i];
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
  int removeNonFinite(std::vector<int> *remap = nullptr) {
    int removed = compact([&](int i) { return isFinite(i); }, remap);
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
  std::vector<float> localCharge;
  std::vector<float> nbodyX, nbodyY, nbodyMass, nbodyAx, nbodyAy;
  std::vector<float> chemDeltaCharge;
  std::vector<float> chemDensity;
  std::vector<int8_t> chemGasCandidate;
  std::vector<float> chemGasChance;
  std::vector<uint8_t> chemEvaporate;
  std::vector<int> compactRemap;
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
  float gravUnitX = 0.0f;
  float gravUnitY = 1.0f;

  // Largest unconstrained distance per step, in kernel radii. Collider corrections
  // may exceed it; velocity derived from position deltas is capped independently.
  float maxStepKernels = 4.0f;

  // Upper bound on particle count enforced by the add calls; 0 means unlimited.
  int maxParticles = 0;

  // Scratch outputs handed to JavaScript by pointer so callers need no allocator.
  float queryOut[16] = {};
  std::vector<uint16_t> gridCounts;
  std::vector<float> ops;

  // Chemistry state (zero cost when hasChemistry is false).
  ReactionRule reactions[kMaxMaterials * kMaxMaterials] = {};
  uint32_t attackerMask = 0;
  uint32_t targetMask = 0;
  float flashDecay = 18.0f;
  int lastReactionCount = 0;
  int phaseTransitionCount = 0;
  uint32_t rngState = 0x6D2B79F5U;
  bool hasCustomGravity = false;
  bool hasChemistry = false;

  // Viscoelastic spring state (Clavet Alg. 4; zero cost when hasSprings is false).
  std::vector<Spring> springs;
  std::vector<int> springHead;
  std::vector<int> springNext;
  std::vector<int> springEndpointScratch;
  bool hasSprings = false;
  bool springIndexDirty = true;

  // Which position buffer the spatial hash currently describes, or -1 when stale.
  // Rebuilt every step; invalidated by anything that adds, removes or teleports particles.
  int hashedBufferId = -1;

  inline bool hashDescribes(int bufferId) const {
    return hashedBufferId == bufferId && spatialHash.nextParticleIds.size() >= particles.positions[bufferId].size();
  }

  inline float nextRandUnit() {
    uint32_t x = rngState;
    x ^= x << 13;
    x ^= x >> 17;
    x ^= x << 5;
    rngState = x;
    return (float)(x & 0xFFFFFFU) * (1.0f / 16777216.0f);
  }

  inline void refreshFeatureFlags() {
    hasCustomGravity = false;
    hasSprings = !springs.empty();
    hasChemistry = (attackerMask != 0U && targetMask != 0U);
    for (const Material &m : materials) {
      if (m.gravityScale != 1.0f)
        hasCustomGravity = true;
      if (m.springStiffness > 0.0f)
        hasSprings = true;
      if (m.decayRate > 0.0f || m.surfacePopDensity > 0.0f || m.depletedMaterialId != kMatKeep || m.unlockCharge > 0.0f)
        hasChemistry = true;
    }
  }

  inline void remapSpringsAfterCompact(const std::vector<int> &remap) {
    if (springs.empty())
      return;
    size_t writeIdx = 0;
    for (size_t i = 0; i < springs.size(); i++) {
      Spring s = springs[i];
      int na = (s.a >= 0 && s.a < (int)remap.size()) ? remap[s.a] : -1;
      int nb = (s.b >= 0 && s.b < (int)remap.size()) ? remap[s.b] : -1;
      if (na < 0 || nb < 0 || na == nb)
        continue;
      if (na > nb)
        std::swap(na, nb);
      s.a = na;
      s.b = nb;
      springs[writeIdx++] = s;
    }
    springs.resize(writeIdx);
    springIndexDirty = true;
  }

  template <typename Keep> int compactParticles(Keep keep) {
    if (springs.empty())
      return particles.compact(keep);
    int removed = particles.compact(keep, &scratch.compactRemap);
    if (removed > 0)
      remapSpringsAfterCompact(scratch.compactRemap);
    return removed;
  }

  inline int removeNonFinite() {
    if (springs.empty())
      return particles.removeNonFinite();
    int removed = particles.removeNonFinite(&scratch.compactRemap);
    if (removed > 0)
      remapSpringsAfterCompact(scratch.compactRemap);
    return removed;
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
