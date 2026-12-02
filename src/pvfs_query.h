#pragma once

#include "types.h"

// Which aggregates a query computes. Counting is free once a particle is visited; the other
// fields cost extra reads (velocities, lock bits) so callers request only what they consume.
enum PvfsQueryField {
  PVFS_Q_COUNT = 1 << 0,    // out[0] total, out[1..4] count per material 0..3
  PVFS_Q_CENTROID = 1 << 1, // out[5..6] mass-weighted mean position
  PVFS_Q_VELOCITY = 1 << 2, // out[7..8] mass-weighted mean velocity
  PVFS_Q_BOUNDS = 1 << 3,   // out[9..12] minX, minY, maxX, maxY of matched particles
  PVFS_Q_ENERGY = 1 << 4,   // out[13] sum of 0.5 * m * |v|^2
  PVFS_Q_LOCKED = 1 << 5,   // out[14] matched particles that are anchored
  PVFS_Q_NEAREST = 1 << 6,  // out[15] distance from the shape centre to the closest match
};

// Fixed slot layout so one reusable 16-float buffer serves every query. Slots not
// requested in fieldMask are left untouched.
#define PVFS_QUERY_OUT_SIZE 16

extern "C" {
// materialMask has one bit per material id (0xF = all four). Both return the match count,
// so the common "is anything here" case never reads the buffer. `out` may be null when
// fieldMask is 0.
EMSCRIPTEN_KEEPALIVE
int pvfs_query_circle(pvfs::Simulation *sim, float x, float y, float radius, uint32_t materialMask, uint32_t fieldMask, float *out);

EMSCRIPTEN_KEEPALIVE
int pvfs_query_rect(pvfs::Simulation *sim, float minX, float minY, float maxX, float maxY, uint32_t materialMask, uint32_t fieldMask, float *out);

// A 16-float scratch buffer owned by the simulation, for use as `out` above.
EMSCRIPTEN_KEEPALIVE
float *pvfs_query_out(pvfs::Simulation *sim);

// Buckets every particle into a cols x rows grid over the simulation size and returns the
// simulation-owned buffer: counts[(row * cols + col) * 4 + material], saturating at 65535.
// Materials >= 4 are ignored. Replaces per-particle bucketing in JavaScript.
EMSCRIPTEN_KEEPALIVE
uint16_t *pvfs_fill_grid(pvfs::Simulation *sim, int cols, int rows);
}
