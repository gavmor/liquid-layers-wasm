#pragma once

#include "types.h"

// Batched operations. The app fills a simulation-owned float buffer with fixed-size records
// and runs a range of them in one call, instead of one wasm call per entity per substep.
//
// Each record is PVFS_OP_SIZE floats: [0] opcode, [1..15] parameters, [16..31] outputs.
// Interaction ops read the current (read) buffer and belong before a step; collider ops act
// on the in-flight (write) buffer and belong between update_sim_before_collisions and
// update_sim_after_collisions. Query ops read the current buffer and write 16 floats of
// output in the pvfs_query_* layout; collider ops write a PVFS_REACTION_OUT_SIZE reaction.
#define PVFS_OP_SIZE 32
#define PVFS_OP_OUT 16

enum PvfsOp {
  PVFS_OP_NONE = 0,
  // interactions (read buffer)
  PVFS_OP_EMIT = 1,    // material, count, minX, minY, maxX, maxY, vx, vy, jitter
  PVFS_OP_ATTRACT = 2, // x, y, radius, strength
  PVFS_OP_VORTEX = 3,  // x, y, radius, strength
  PVFS_OP_DRAG = 4,    // x, y, radius, vx, vy
  PVFS_OP_DELETE = 5,  // x, y, radius, material (-1 = any)
  PVFS_OP_LOCK = 6,           // x, y, radius
  PVFS_OP_UNLOCK = 7,         // x, y, radius
  PVFS_OP_LOCK_MAT = 8,       // x, y, radius, material (-1 = any)
  PVFS_OP_UNLOCK_MAT = 9,     // x, y, radius, material (-1 = any)
  // colliders (write buffer)
  PVFS_OP_LINE = 10,          // x0, y0, x1, y1, thickness, vx, vy, omega, grip
  PVFS_OP_CIRCLE = 11,        // cx, cy, radius, vx, vy, omega, grip
  PVFS_OP_RECT = 12,          // minX, minY, maxX, maxY, vx, vy, grip
  PVFS_OP_BOX = 13,           // cx, cy, halfW, halfH, angle, vx, vy, omega, grip
  // chemistry & solid spawners (read buffer)
  PVFS_OP_SET_CHARGE = 14,    // x, y, radius, material (-1 = any), charge
  PVFS_OP_ADD_SOLID_RECT = 15,// material, minX, minY, maxX, maxY, spacingRatio, locked, buildSprings
  // queries (read buffer)
  PVFS_OP_QUERY_CIRCLE = 20,  // x, y, radius, materialMask, fieldMask
  PVFS_OP_QUERY_RECT = 21,    // minX, minY, maxX, maxY, materialMask, fieldMask
};

extern "C" {
// Returns the op buffer, grown to hold at least `opCapacity` records. Contents are kept
// across calls; the pointer is invalidated by a call that grows it.
EMSCRIPTEN_KEEPALIVE
float *pvfs_ops_buffer(pvfs::Simulation *sim, int opCapacity);

// Runs records [firstOp, firstOp + opCount). Unknown opcodes are skipped. Returns the number
// of records executed.
EMSCRIPTEN_KEEPALIVE
int pvfs_run_ops(pvfs::Simulation *sim, int firstOp, int opCount);
}
