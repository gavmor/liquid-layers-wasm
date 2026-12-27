#pragma once

#include "types.h"

extern "C" {
EMSCRIPTEN_KEEPALIVE
void pvfs_delete_particles(pvfs::Simulation *sim, float centerX, float centerY, float radius);

EMSCRIPTEN_KEEPALIVE
void pvfs_delete_particles_of_material(pvfs::Simulation *sim, float centerX, float centerY, float radius, int materialId);

// Deletes particles inside the circle whose material id bit is set in materialMask.
EMSCRIPTEN_KEEPALIVE
void pvfs_delete_particles_masked(pvfs::Simulation *sim, float centerX, float centerY, float radius, uint32_t materialMask);

EMSCRIPTEN_KEEPALIVE
void pvfs_drag_particles(pvfs::Simulation *sim, float centerX, float centerY, float radius, float velX, float velY);

EMSCRIPTEN_KEEPALIVE
void pvfs_attract_particles(pvfs::Simulation *sim, float centerX, float centerY, float radius, float strength);

EMSCRIPTEN_KEEPALIVE
void pvfs_rotate_sim(pvfs::Simulation *sim, float angle);

EMSCRIPTEN_KEEPALIVE
void pvfs_vortex_sim(pvfs::Simulation *sim, float centerX, float centerY, float radius, float strength);

EMSCRIPTEN_KEEPALIVE
void pvfs_lock_particles(pvfs::Simulation *sim, float centerX, float centerY, float radius);

EMSCRIPTEN_KEEPALIVE
void pvfs_unlock_particles(pvfs::Simulation *sim, float centerX, float centerY, float radius);

EMSCRIPTEN_KEEPALIVE
void pvfs_lock_particles_of_material(pvfs::Simulation *sim, float centerX, float centerY, float radius, int materialId);

EMSCRIPTEN_KEEPALIVE
void pvfs_unlock_particles_of_material(pvfs::Simulation *sim, float centerX, float centerY, float radius, int materialId);

// Sets particle charge in [0, 1] inside the circle (materialId < 0 matches all materials).
EMSCRIPTEN_KEEPALIVE
void pvfs_set_particle_charges(pvfs::Simulation *sim, float centerX, float centerY, float radius, int materialId, float charge);
}
