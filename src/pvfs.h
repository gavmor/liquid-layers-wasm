#pragma once

#include "types.h"

extern "C" {
EMSCRIPTEN_KEEPALIVE
pvfs::Simulation *pvfs_new_sim(int reserveParticleCount, int reserveMaterialCount, int reserveCellCount, int reserveLocalCount);

EMSCRIPTEN_KEEPALIVE
void pvfs_delete_sim(pvfs::Simulation *simulation);

EMSCRIPTEN_KEEPALIVE
void pvfs_set_sim_size(pvfs::Simulation *sim, float width, float height, float moveX, float moveY, int firstTime);

EMSCRIPTEN_KEEPALIVE
void pvfs_move_sim(pvfs::Simulation *sim, float moveX, float moveY);

EMSCRIPTEN_KEEPALIVE
void pvfs_add_material(pvfs::Simulation *sim, float particleMass, float restDensity, float stiffness, float stiffnessNear);

// Spawns particles at rest, uniformly inside the box. Returns how many were added, which is
// fewer than requested when the particle budget (pvfs_set_max_particles) would be exceeded.
EMSCRIPTEN_KEEPALIVE
int pvfs_add_particles(pvfs::Simulation *sim, int particleCount, int materialId, float minX, float minY, float maxX, float maxY);

// Like pvfs_add_particles, with an initial velocity (per step) plus uniform random jitter of
// up to +-jitter on each axis. Sprayers, pipes and fountains.
EMSCRIPTEN_KEEPALIVE
int pvfs_add_particles_vel(pvfs::Simulation *sim, int particleCount, int materialId, float minX, float minY, float maxX, float maxY, float vx, float vy, float jitter);

// Particle budget for the add calls; 0 (default) means unlimited. Existing particles are kept.
EMSCRIPTEN_KEEPALIVE
void pvfs_set_max_particles(pvfs::Simulation *sim, int maxParticles);

EMSCRIPTEN_KEEPALIVE
void pvfs_update_sim_before_collisions(pvfs::Simulation *sim, float dt);

EMSCRIPTEN_KEEPALIVE
void pvfs_update_sim_after_collisions(pvfs::Simulation *sim, float dt);

EMSCRIPTEN_KEEPALIVE
float *pvfs_get_particle_positions(pvfs::Simulation *sim);

EMSCRIPTEN_KEEPALIVE
uint8_t *pvfs_get_particle_material_ids(pvfs::Simulation *sim);

// Per-particle chemical charge / structural integrity in [0, 1] (zero-copy WASM buffer).
EMSCRIPTEN_KEEPALIVE
float *pvfs_get_particle_charges(pvfs::Simulation *sim);

// Per-particle active reaction glow in [0, 255] for WebGL fizz rendering.
EMSCRIPTEN_KEEPALIVE
uint8_t *pvfs_get_particle_reaction_flash(pvfs::Simulation *sim);

EMSCRIPTEN_KEEPALIVE
int pvfs_get_particle_count(pvfs::Simulation *sim);

EMSCRIPTEN_KEEPALIVE
float pvfs_get_kernel_radius(pvfs::Simulation *sim);

EMSCRIPTEN_KEEPALIVE
void pvfs_dampen_sim(pvfs::Simulation *sim, float velocityMul);

EMSCRIPTEN_KEEPALIVE
void pvfs_set_sim_gravity(pvfs::Simulation *sim, float x, float y);

EMSCRIPTEN_KEEPALIVE
void pvfs_set_parameters(pvfs::Simulation *sim, float sameSurfaceTension, float diffSurfaceTension, float stiffness, float stiffnessNear, float pMass0, float pMass1, float pMass2, float pMass3);

// Per-material physics overrides (works for any material id in [0, kMaxMaterials)).
EMSCRIPTEN_KEEPALIVE
void pvfs_set_material_physics(pvfs::Simulation *sim, int materialId, float particleMass, float gravityScale, float lockStiffness);

// Per-material phase transition & decay rules.
// depletedMaterialId: >= 0 flips to that material, -1 keeps material, -2 evaporates particle.
EMSCRIPTEN_KEEPALIVE
void pvfs_set_material_phase(pvfs::Simulation *sim, int materialId, float decayRate, float surfacePopDensity, int depletedMaterialId, float depletedCharge, float unlockCharge);

// Spawns a regular hexagonal-ish lattice of solid particles spaced by spacingRatio * kernelRadius.
// Optionally locks them in place and/or builds viscoelastic springs between neighbors.
EMSCRIPTEN_KEEPALIVE
int pvfs_add_solid_rect(pvfs::Simulation *sim, int materialId, float minX, float minY, float maxX, float maxY, float spacingRatio, int locked, int buildSprings);

// Like pvfs_add_solid_rect, snapped onto a global triangular lattice anchored at (originX, originY)
// over half-open [minX, maxX) x [minY, maxY) so abutting multi-material rects pack seamlessly with
// zero seam cracks and zero duplicate boundary particles.
EMSCRIPTEN_KEEPALIVE
int pvfs_add_solid_rect_aligned(pvfs::Simulation *sim, int materialId, float minX, float minY, float maxX, float maxY, float spacingRatio, int locked, int buildSprings, float originX, float originY);

EMSCRIPTEN_KEEPALIVE
void pvfs_nbody(pvfs::Simulation *sim, float strength);

// Cap on per-step travel, in kernel radii (default 4). Bounds derived velocities.
EMSCRIPTEN_KEEPALIVE
void pvfs_set_max_step(pvfs::Simulation *sim, float kernelMultiples);

// Cumulative number of particles removed for having a non-finite position or velocity.
EMSCRIPTEN_KEEPALIVE
int pvfs_get_dropped_count(pvfs::Simulation *sim);

// Debug: index of the first particle with a non-finite position or velocity, or -1.
EMSCRIPTEN_KEEPALIVE
int pvfs_check_finite(pvfs::Simulation *sim);
}
