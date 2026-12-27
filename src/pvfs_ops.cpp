#include "pvfs_ops.h"

#include "pvfs.h"
#include "pvfs_collision.h"
#include "pvfs_interaction.h"
#include "pvfs_query.h"

float *pvfs_ops_buffer(pvfs::Simulation *sim, int opCapacity) {
  size_t needed = (size_t)std::max(0, opCapacity) * PVFS_OP_SIZE;
  if (sim->ops.size() < needed)
    sim->ops.resize(needed, 0.0f);
  return sim->ops.data();
}

int pvfs_run_ops(pvfs::Simulation *sim, int firstOp, int opCount) {
  int available = sim->ops.size() / PVFS_OP_SIZE;
  firstOp = std::max(0, firstOp);
  int end = std::min(available, firstOp + std::max(0, opCount));
  int executed = 0;

  for (int index = firstOp; index < end; index++) {
    float *op = sim->ops.data() + (size_t)index * PVFS_OP_SIZE;
    const float *p = op + 1;
    float *out = op + PVFS_OP_OUT;
    executed++;

    switch ((int)op[0]) {
    case PVFS_OP_EMIT:
      out[0] = pvfs_add_particles_vel(sim, (int)p[1], (int)p[0], p[2], p[3], p[4], p[5], p[6], p[7], p[8]);
      break;
    case PVFS_OP_ATTRACT:
      pvfs_attract_particles(sim, p[0], p[1], p[2], p[3]);
      break;
    case PVFS_OP_VORTEX:
      pvfs_vortex_sim(sim, p[0], p[1], p[2], p[3]);
      break;
    case PVFS_OP_DRAG:
      pvfs_drag_particles(sim, p[0], p[1], p[2], p[3], p[4]);
      break;
    case PVFS_OP_DELETE:
      if (p[3] < 0.0f)
        pvfs_delete_particles(sim, p[0], p[1], p[2]);
      else
        pvfs_delete_particles_of_material(sim, p[0], p[1], p[2], (int)p[3]);
      break;
    case PVFS_OP_LOCK:
      pvfs_lock_particles(sim, p[0], p[1], p[2]);
      break;
    case PVFS_OP_UNLOCK:
      pvfs_unlock_particles(sim, p[0], p[1], p[2]);
      break;
    case PVFS_OP_LOCK_MAT:
      pvfs_lock_particles_of_material(sim, p[0], p[1], p[2], (int)p[3]);
      break;
    case PVFS_OP_UNLOCK_MAT:
      pvfs_unlock_particles_of_material(sim, p[0], p[1], p[2], (int)p[3]);
      break;
    case PVFS_OP_LINE:
      pvfs_collide_line_moving(sim, p[0], p[1], p[2], p[3], p[4], p[5], p[6], p[7], p[8], out);
      break;
    case PVFS_OP_CIRCLE:
      pvfs_collide_circle_moving(sim, p[0], p[1], p[2], p[3], p[4], p[5], p[6], out);
      break;
    case PVFS_OP_RECT:
      pvfs_collide_rect_moving(sim, p[0], p[1], p[2], p[3], p[4], p[5], p[6], out);
      break;
    case PVFS_OP_BOX:
      pvfs_collide_box_moving(sim, p[0], p[1], p[2], p[3], p[4], p[5], p[6], p[7], p[8], out);
      break;
    case PVFS_OP_SET_CHARGE:
      pvfs_set_particle_charges(sim, p[0], p[1], p[2], (int)p[3], p[4]);
      break;
    case PVFS_OP_ADD_SOLID_RECT:
      out[0] = pvfs_add_solid_rect(sim, (int)p[0], p[1], p[2], p[3], p[4], p[5], (int)p[6], (int)p[7]);
      break;
    case PVFS_OP_QUERY_CIRCLE:
      pvfs_query_circle(sim, p[0], p[1], p[2], (uint32_t)p[3], (uint32_t)p[4], out);
      break;
    case PVFS_OP_QUERY_RECT:
      pvfs_query_rect(sim, p[0], p[1], p[2], p[3], (uint32_t)p[4], (uint32_t)p[5], out);
      break;
    default:
      executed--;
      break;
    }
  }

  return executed;
}
