#pragma once

#include "types.h"

extern "C" {
EMSCRIPTEN_KEEPALIVE
void pvfs_collide_particles_circle(pvfs::Simulation *sim, float centerX, float centerY, float radius);

EMSCRIPTEN_KEEPALIVE
void pvfs_collide_particles_line(pvfs::Simulation *sim, float minX, float minY, float maxX, float maxY, float thickness);

EMSCRIPTEN_KEEPALIVE
void pvfs_collide_particles_line_cap(pvfs::Simulation *sim, float capX, float capY, float unitX1, float unitY1, float unitX2, float unitY2, float thickness);

EMSCRIPTEN_KEEPALIVE
void pvfs_collide_particles_line_no_cap(pvfs::Simulation *sim, float x1, float y1, float x2, float y2, float thickness);

EMSCRIPTEN_KEEPALIVE
void pvfs_collide_particles_rect(pvfs::Simulation *sim, float minX, float minY, float maxX, float maxY);

EMSCRIPTEN_KEEPALIVE
void pvfs_collide_particles_rotated_rect(pvfs::Simulation *sim, float x, float y, float w, float h, float angle, float zoom);
}

// Moving colliders. Penetrating particles are projected to the surface; particles within
// `grip` of the surface also have their tangential velocity pulled toward the surface's
// (vx, vy plus omega about the shape centre, all per step), fully on the surface and fading
// to zero at `grip`. Resting particles re-penetrate every step, so grip 0 still carries them.
// Each returns the penetrating count and, when `out` is non-null, writes the reaction:
//   out[0] contact weight (1 per penetrating particle, fractional inside the grip band)
//   out[1..2] total displacement applied to the liquid; the reaction on the shape is minus this
//   out[3..4] mean velocity of contacted particles before this step's contact
//   out[5] penetrating count
#define PVFS_REACTION_OUT_SIZE 6

extern "C" {
EMSCRIPTEN_KEEPALIVE
int pvfs_collide_line_moving(pvfs::Simulation *sim, float x0, float y0, float x1, float y1, float thickness, float vx, float vy, float omega, float grip, float *out);

EMSCRIPTEN_KEEPALIVE
int pvfs_collide_circle_moving(pvfs::Simulation *sim, float cx, float cy, float radius, float vx, float vy, float omega, float grip, float *out);

EMSCRIPTEN_KEEPALIVE
int pvfs_collide_rect_moving(pvfs::Simulation *sim, float minX, float minY, float maxX, float maxY, float vx, float vy, float grip, float *out);

// Box centred on (cx, cy) with half extents, rotated by angle.
EMSCRIPTEN_KEEPALIVE
int pvfs_collide_box_moving(pvfs::Simulation *sim, float cx, float cy, float halfW, float halfH, float angle, float vx, float vy, float omega, float grip, float *out);
}
