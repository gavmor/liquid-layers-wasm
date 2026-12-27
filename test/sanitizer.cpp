#include <cassert>
#include <cmath>
#include <cstdio>
#include <limits>

#include "../src/pvfs.h"
#include "../src/pvfs_chemistry.h"
#include "../src/pvfs_collision.h"
#include "../src/pvfs_interaction.h"
#include "../src/pvfs_ops.h"
#include "../src/pvfs_query.h"
#include "../src/pvfs_springs.h"

static void step(pvfs::Simulation *sim, float dt = 1.0f) {
  pvfs_update_sim_before_collisions(sim, dt);
  pvfs_update_sim_after_collisions(sim, dt);
}

int main() {
  // 1. Negative reserve counts must not throw/abort.
  pvfs::Simulation *negSim = pvfs_new_sim(-10, -5, -100, -10);
  pvfs_delete_sim(negSim);

  // 2. Basic sim + all 6 legacy colliders BEFORE first step (stale/unbuilt hash).
  pvfs::Simulation *sim = pvfs_new_sim(1024, 4, 256, 128);
  pvfs_add_material(sim, 1.0f, 1.0f, 1.0f, 1.0f);
  pvfs_add_material(sim, 1.5f, 1.0f, 1.0f, 1.0f);
  pvfs_add_material(sim, 2.0f, 1.0f, 1.0f, 1.0f);
  pvfs_add_material(sim, 2.5f, 1.0f, 1.0f, 1.0f);

  // Calling colliders and fill_grid before pvfs_set_sim_size must not crash or OOB.
  pvfs_add_particles(sim, 64, 0, 10, 10, 100, 100);
  pvfs_collide_particles_circle(sim, 50, 50, 30);
  pvfs_collide_particles_line(sim, 10, 10, 90, 90, 10);
  pvfs_collide_particles_line_cap(sim, 50, 50, 1, 0, 0, 1, 10);
  pvfs_collide_particles_line_no_cap(sim, 10, 10, 90, 90, 10);
  pvfs_collide_particles_rect(sim, 20, 20, 80, 80);
  pvfs_collide_particles_rotated_rect(sim, 30, 30, 40, 20, 0.5f, 1.0f);
  pvfs_fill_grid(sim, 8, 8);
  pvfs_nbody(sim, 1.0f);

  // 3. Resize shrink regression (previously wrote OOB past headParticleIds).
  pvfs_set_sim_size(sim, 1200.0f, 900.0f, 0.0f, 0.0f, 1);
  pvfs_add_particles(sim, 1000, 1, 0, 0, 1200, 900);
  step(sim);
  // Shrink dramatically so old occupied cell IDs exceed new numCells.
  pvfs_set_sim_size(sim, 200.0f, 150.0f, 0.0f, 0.0f, 0);
  step(sim);
  // Legacy colliders right after delete (stale hash) must not OOB.
  pvfs_delete_particles(sim, 100, 75, 50);
  pvfs_collide_particles_circle(sim, 100, 75, 40);
  pvfs_collide_particles_rect(sim, 40, 40, 120, 120);
  step(sim);
  assert(pvfs_check_finite(sim) == -1);

  // 4. Bitset lock at index >= 31 (tests j == 31 shift UB) + compact shrink tail bits.
  pvfs_lock_particles(sim, 100, 75, 1000);
  step(sim);
  pvfs_delete_particles(sim, 100, 75, 80);
  step(sim);
  assert(pvfs_check_finite(sim) == -1);

  // 5. Divide-by-zero / non-finite input guards.
  pvfs_attract_particles(sim, 50, 50, 0.0f, 1.0f);
  pvfs_attract_particles(sim, 50, 50, -5.0f, 1.0f);
  pvfs_vortex_sim(sim, 50, 50, 0.0f, 1.0f);
  pvfs_set_sim_size(sim, 0.0f, 0.0f, 0.0f, 0.0f, 0);
  pvfs_update_sim_after_collisions(sim, 0.0f);
  assert(pvfs_check_finite(sim) == -1);

  // 6. NaN particle before fill_grid must not OOB.
  float *pos = pvfs_get_particle_positions(sim);
  if (pvfs_get_particle_count(sim) > 0) {
    pos[0] = std::numeric_limits<float>::quiet_NaN();
    pvfs_fill_grid(sim, 8, 8);
    step(sim);
    assert(pvfs_check_finite(sim) == -1);
  }

  // 7. Multi-sim nbody isolation (no shared global buffers).
  pvfs::Simulation *sim2 = pvfs_new_sim(512, 4, 256, 128);
  pvfs_add_material(sim2, 1.0f, 1.0f, 1.0f, 1.0f);
  pvfs_set_sim_size(sim2, 400.0f, 400.0f, 0.0f, 0.0f, 1);
  pvfs_add_particles(sim2, 200, 0, 50, 50, 350, 350);
  pvfs_update_sim_before_collisions(sim, 1.0f);
  pvfs_update_sim_before_collisions(sim2, 1.0f);
  pvfs_nbody(sim, 1.0f);
  pvfs_nbody(sim2, 1.0f);
  pvfs_update_sim_after_collisions(sim, 1.0f);
  pvfs_update_sim_after_collisions(sim2, 1.0f);
  assert(pvfs_check_finite(sim) == -1);
  assert(pvfs_check_finite(sim2) == -1);

  // 8. Query with materialIds and moving colliders + ops buffer.
  float out[16] = {};
  pvfs_query_circle(sim2, 200, 200, 150, 0xFU, 0xFFFFU, out);
  pvfs_collide_box_moving(sim2, 200, 200, 40, 20, 0.4f, 1.0f, -0.5f, 0.02f, 10.0f, out);
  float *ops = pvfs_ops_buffer(sim2, 2);
  ops[0] = PVFS_OP_EMIT;
  ops[1] = 0;
  ops[2] = 10;
  ops[3] = 100;
  ops[4] = 100;
  ops[5] = 150;
  ops[6] = 150;
  ops[7] = 1.0f;
  ops[8] = 0.0f;
  ops[9] = 0.1f;
  pvfs_run_ops(sim2, 0, 1);
  step(sim2);
  assert(pvfs_check_finite(sim2) == -1);

  // 9. Chemistry, gas evaporation, viscoelastic springs, and compaction-safe spring remapping.
  pvfs::Simulation *chem = pvfs_new_sim(4096, 8, 4096, 512);
  pvfs_set_sim_size(chem, 640.0f, 480.0f, 0.0f, 0.0f, 1);
  for (int m = 0; m < 6; m++)
    pvfs_add_material(chem, 1.0f, 2.0f, 0.25f, 0.25f);
  pvfs_set_sim_gravity(chem, 0.0f, 0.85f);
  pvfs_set_parameters(chem, 6.5f, 0.08f, 0.15f, 2.0f, 1.5f, 1.0f, 0.8f, 1.2f);
  // 0: SLUDGE, 1: ACID, 2: WATER, 3: METAL (springy), 4: GLASS (inert), 5: GAS (evaporates)
  pvfs_set_material_physics(chem, 0, 1.5f, 1.0f, 0.1f);
  pvfs_set_material_physics(chem, 1, 1.0f, 1.0f, 0.1f);
  pvfs_set_material_physics(chem, 2, 0.8f, 1.0f, 0.1f);
  pvfs_set_material_physics(chem, 3, 1.2f, 1.0f, 0.8f);
  pvfs_set_material_physics(chem, 4, 1.4f, 1.0f, 1.0f);
  pvfs_set_material_physics(chem, 5, 0.2f, -0.5f, 0.1f);

  pvfs_set_material_phase(chem, 1, 0.0f, 0.0f, 2, 1.0f, 0.0f);
  pvfs_set_material_phase(chem, 3, 0.0f, 0.0f, 0, 1.0f, 0.25f);
  pvfs_set_material_phase(chem, 5, 0.05f, 2.0f, -2, 0.0f, 0.0f);
  pvfs_set_material_springs(chem, 3, 0.35f, 0.1f, 0.25f, 0.35f, 0.0f);
  pvfs_set_reaction(chem, 1, 3, 0.08f, 0.6f, 5, 0.35f, 0.04f);

  int glassCount = pvfs_add_solid_rect(chem, 4, 120, 260, 160, 320, 0.55f, 1, 0);
  int metalCount = pvfs_add_solid_rect(chem, 3, 165, 260, 420, 295, 0.55f, 0, 1);
  assert(glassCount > 0 && metalCount > 0);
  assert(pvfs_get_spring_count(chem) > 0);
  pvfs_lock_particles_of_material(chem, 175, 275, 30, 3);
  pvfs_lock_particles_of_material(chem, 410, 275, 30, 3);
  pvfs_add_particles(chem, 400, 1, 240, 220, 340, 265);

  for (int s = 0; s < 120; s++) {
    step(chem);
    if (s == 30) {
      // Force compaction while springs are active (tests spring index remapping under ASan).
      pvfs_delete_particles(chem, 130, 280, 18);
      int sc = pvfs_get_spring_count(chem);
      int *idx = pvfs_get_spring_indices(chem);
      int pc = pvfs_get_particle_count(chem);
      for (int k = 0; k < sc * 2; k++)
        assert(idx[k] >= 0 && idx[k] < pc);
    }
    if (s == 60 && pvfs_get_particle_count(chem) > 10) {
      // Inject a NaN particle while springs are active to test removeNonFinite spring remap.
      pvfs_get_particle_positions(chem)[4] = std::numeric_limits<float>::quiet_NaN();
    }
  }
  assert(pvfs_check_finite(chem) == -1);
  assert(pvfs_get_phase_transition_count(chem) > 0);
  pvfs_delete_sim(chem);

  // 10. Upstream ergonomics: locked-anchor translation, preserved gravity across resize,
  //     masked deletion, global-lattice aligned solid rects, and cross-material springs.
  pvfs::Simulation *erg = pvfs_new_sim(2048, 6, 2048, 512);
  pvfs_set_sim_size(erg, 600.0f, 400.0f, 0.0f, 0.0f, 1);
  for (int m = 0; m < 4; m++)
    pvfs_add_material(erg, 1.0f, 2.0f, 0.25f, 0.25f);
  pvfs_set_material_physics(erg, 2, 1.2f, 1.0f, 0.9f);
  pvfs_set_material_physics(erg, 3, 1.4f, 1.0f, 0.9f);
  pvfs_set_material_springs(erg, 2, 0.35f, 0.1f, 0.2f, 0.35f, 0.0f);
  pvfs_set_material_springs(erg, 3, 0.6f, 0.05f, 0.05f, 0.25f, 0.0f);

  int leftN = pvfs_add_solid_rect_aligned(erg, 2, 100.0f, 200.0f, 160.0f, 250.0f, 0.6f, 1, 0, 100.0f, 200.0f);
  int rightN = pvfs_add_solid_rect_aligned(erg, 3, 160.0f, 200.0f, 220.0f, 250.0f, 0.6f, 1, 0, 100.0f, 200.0f);
  assert(leftN > 0 && rightN > 0);
  int springsBuilt = pvfs_build_springs_mask(erg, (1U << 2) | (1U << 3), 0.85f);
  assert(springsBuilt > 0);

  // Verify at least one spring bridges materials 2 and 3.
  int scErg = pvfs_get_spring_count(erg);
  int *sIdx = pvfs_get_spring_indices(erg);
  uint8_t *mIds = pvfs_get_particle_material_ids(erg);
  int crossCount = 0;
  for (int k = 0; k < scErg; k++) {
    if (mIds[sIdx[2 * k]] != mIds[sIdx[2 * k + 1]])
      crossCount++;
  }
  assert(crossCount > 0);

  // Move locked solids + preserve custom gravity across resize.
  pvfs_set_sim_gravity(erg, 0.7f, 0.2f);
  pvfs_set_sim_size(erg, 800.0f, 500.0f, 50.0f, 30.0f, 0);
  pvfs_add_particles(erg, 50, 0, 150.0f, 230.0f, 270.0f, 280.0f);
  pvfs_add_particles(erg, 50, 1, 150.0f, 230.0f, 270.0f, 280.0f);
  for (int s = 0; s < 20; s++)
    step(erg);
  assert(pvfs_check_finite(erg) == -1);

  // Masked deletion removes only materials 0 and 1, sparing locked solids 2 and 3.
  pvfs_delete_particles_masked(erg, 210.0f, 255.0f, 300.0f, (1U << 0) | (1U << 1));
  assert(pvfs_get_particle_count(erg) == leftN + rightN);
  assert(pvfs_check_finite(erg) == -1);
  pvfs_delete_sim(erg);

  pvfs_delete_sim(sim2);
  pvfs_delete_sim(sim);
  std::printf("ok   native ASan+UBSan suite passed\n");
  return 0;
}
