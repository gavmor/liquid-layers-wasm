#pragma once

#include "types.h"

extern "C" {
// Configures Clavet Alg. 4 viscoelastic springs for `materialId`.
// springStiffness == 0 disables springs for this material (pure fluid).
// formRatio > 0 enables dynamic spring formation within formRatio * kernelRadius (viscoelastic
// goo), gated on charge > breakCharge so corroded particles never re-heal; formRatio == 0 keeps
// only pre-built structural bonds (solid metal/stone beams).
EMSCRIPTEN_KEEPALIVE
void pvfs_set_material_springs(pvfs::Simulation *sim, int materialId, float springStiffness, float yieldRatio, float plasticity, float breakCharge, float formRatio);

// Eagerly connects same-material particles within maxDistRatio * kernelRadius with springs.
// Returns the number of newly created springs.
EMSCRIPTEN_KEEPALIVE
int pvfs_build_springs(pvfs::Simulation *sim, int materialId, float maxDistRatio);

// Like pvfs_build_springs, connecting any pair of particles whose material id bits are set
// in materialMask (enabling cross-material viscoelastic bonds across composite solids).
EMSCRIPTEN_KEEPALIVE
int pvfs_build_springs_mask(pvfs::Simulation *sim, uint32_t materialMask, float maxDistRatio);

// Removes all active springs.
EMSCRIPTEN_KEEPALIVE
void pvfs_clear_springs(pvfs::Simulation *sim);

// Current number of active viscoelastic springs.
EMSCRIPTEN_KEEPALIVE
int pvfs_get_spring_count(pvfs::Simulation *sim);

// Packs active spring endpoints into a flat [a0, b0, a1, b1, ...] scratch buffer owned by
// the simulation (zero-copy pointer for WebGL line rendering). Length is 2 * spring_count.
EMSCRIPTEN_KEEPALIVE
int *pvfs_get_spring_indices(pvfs::Simulation *sim);

// Runs one Clavet viscoelastic spring pass (dynamic creation, plasticity, fracture, and
// displacement). Invoked automatically by pvfs_update_sim_before_collisions when active.
EMSCRIPTEN_KEEPALIVE
void pvfs_step_springs(pvfs::Simulation *sim, float dt);
}
