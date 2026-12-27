#pragma once

#include "types.h"

extern "C" {
// Configures a directed reaction rule: attackerMat corrodes targetMat at rate `rate`
// (target charge lost per q * attackerCharge * dt), consuming `stoich` attacker charge per
// unit target charge removed. When a target dissolves via this reaction, it flips to
// `gasMat` with probability `gasChance` instead of its material's depletedMaterialId.
// `fizzImpulse` applies a gentle outward separation impulse along the pair normal.
EMSCRIPTEN_KEEPALIVE
void pvfs_set_reaction(pvfs::Simulation *sim, int attackerMat, int targetMat, float rate, float stoich, int gasMat, float gasChance, float fizzImpulse);

// Clears all reaction rules and resets reaction masks.
EMSCRIPTEN_KEEPALIVE
void pvfs_clear_reactions(pvfs::Simulation *sim);

// Sets how fast per-particle reactionFlash (0..255) decays per step (default 18).
EMSCRIPTEN_KEEPALIVE
void pvfs_set_reaction_flash_decay(pvfs::Simulation *sim, float decayPerStep);

// Number of active reacting particle-neighbor interactions on the last step.
EMSCRIPTEN_KEEPALIVE
int pvfs_get_reaction_count(pvfs::Simulation *sim);

// Cumulative number of material phase transitions / evaporations.
EMSCRIPTEN_KEEPALIVE
int pvfs_get_phase_transition_count(pvfs::Simulation *sim);

// Runs one chemistry & phase-transition pass over the current write buffer using the spatial hash.
// Invoked automatically by pvfs_update_sim_before_collisions whenever chemistry is active.
EMSCRIPTEN_KEEPALIVE
void pvfs_step_chemistry(pvfs::Simulation *sim, float dt);
}
