// TypeScript bindings for emscripten-generated code.  Automatically generated at compile time.
declare var RuntimeExports: {
    /** @type {!Float32Array} */
    HEAPF32: Float32Array;
    /** @type {!Uint8Array} */
    HEAPU8: Uint8Array;
    /** @type {!Uint16Array} */
    HEAPU16: Uint16Array;
    /** @type {!Int32Array} */
    HEAP32: Int32Array;
};
interface WasmModule {
  _pvfs_new_sim(_0: number, _1: number, _2: number, _3: number): number;
  _pvfs_delete_sim(_0: number): void;
  _pvfs_set_sim_size(_0: number, _1: number, _2: number, _3: number, _4: number, _5: number): void;
  _pvfs_move_sim(_0: number, _1: number, _2: number): void;
  _pvfs_add_material(_0: number, _1: number, _2: number, _3: number, _4: number): void;
  _pvfs_add_particles_vel(_0: number, _1: number, _2: number, _3: number, _4: number, _5: number, _6: number, _7: number, _8: number, _9: number): number;
  _pvfs_add_particles(_0: number, _1: number, _2: number, _3: number, _4: number, _5: number, _6: number): number;
  _pvfs_add_solid_rect(_0: number, _1: number, _2: number, _3: number, _4: number, _5: number, _6: number, _7: number, _8: number): number;
  _pvfs_build_springs(_0: number, _1: number, _2: number): number;
  _pvfs_add_solid_rect_aligned(_0: number, _1: number, _2: number, _3: number, _4: number, _5: number, _6: number, _7: number, _8: number, _9: number, _10: number): number;
  _pvfs_set_max_particles(_0: number, _1: number): void;
  _pvfs_update_sim_before_collisions(_0: number, _1: number): void;
  _pvfs_step_chemistry(_0: number, _1: number): void;
  _pvfs_step_springs(_0: number, _1: number): void;
  _pvfs_update_sim_after_collisions(_0: number, _1: number): void;
  _pvfs_get_particle_positions(_0: number): number;
  _pvfs_get_particle_material_ids(_0: number): number;
  _pvfs_get_particle_charges(_0: number): number;
  _pvfs_get_particle_reaction_flash(_0: number): number;
  _pvfs_get_particle_count(_0: number): number;
  _pvfs_get_kernel_radius(_0: number): number;
  _pvfs_dampen_sim(_0: number, _1: number): void;
  _pvfs_set_sim_gravity(_0: number, _1: number, _2: number): void;
  _pvfs_set_parameters(_0: number, _1: number, _2: number, _3: number, _4: number, _5: number, _6: number, _7: number, _8: number): void;
  _pvfs_set_material_physics(_0: number, _1: number, _2: number, _3: number, _4: number): void;
  _pvfs_set_material_phase(_0: number, _1: number, _2: number, _3: number, _4: number, _5: number, _6: number): void;
  _pvfs_set_max_step(_0: number, _1: number): void;
  _pvfs_get_dropped_count(_0: number): number;
  _pvfs_check_finite(_0: number): number;
  _pvfs_nbody(_0: number, _1: number): void;
  _pvfs_set_reaction(_0: number, _1: number, _2: number, _3: number, _4: number, _5: number, _6: number, _7: number): void;
  _pvfs_clear_reactions(_0: number): void;
  _pvfs_set_reaction_flash_decay(_0: number, _1: number): void;
  _pvfs_get_reaction_count(_0: number): number;
  _pvfs_get_phase_transition_count(_0: number): number;
  _pvfs_collide_particles_circle(_0: number, _1: number, _2: number, _3: number): void;
  _pvfs_collide_particles_line(_0: number, _1: number, _2: number, _3: number, _4: number, _5: number): void;
  _pvfs_collide_particles_line_cap(_0: number, _1: number, _2: number, _3: number, _4: number, _5: number, _6: number, _7: number): void;
  _pvfs_collide_particles_line_no_cap(_0: number, _1: number, _2: number, _3: number, _4: number, _5: number): void;
  _pvfs_collide_particles_rect(_0: number, _1: number, _2: number, _3: number, _4: number): void;
  _pvfs_collide_particles_rotated_rect(_0: number, _1: number, _2: number, _3: number, _4: number, _5: number, _6: number): void;
  _pvfs_collide_line_moving(_0: number, _1: number, _2: number, _3: number, _4: number, _5: number, _6: number, _7: number, _8: number, _9: number, _10: number): number;
  _pvfs_collide_circle_moving(_0: number, _1: number, _2: number, _3: number, _4: number, _5: number, _6: number, _7: number, _8: number): number;
  _pvfs_collide_rect_moving(_0: number, _1: number, _2: number, _3: number, _4: number, _5: number, _6: number, _7: number, _8: number): number;
  _pvfs_collide_box_moving(_0: number, _1: number, _2: number, _3: number, _4: number, _5: number, _6: number, _7: number, _8: number, _9: number, _10: number): number;
  _pvfs_delete_particles(_0: number, _1: number, _2: number, _3: number): void;
  _pvfs_delete_particles_of_material(_0: number, _1: number, _2: number, _3: number, _4: number): void;
  _pvfs_delete_particles_masked(_0: number, _1: number, _2: number, _3: number, _4: number): void;
  _pvfs_drag_particles(_0: number, _1: number, _2: number, _3: number, _4: number, _5: number): void;
  _pvfs_attract_particles(_0: number, _1: number, _2: number, _3: number, _4: number): void;
  _pvfs_rotate_sim(_0: number, _1: number): void;
  _pvfs_vortex_sim(_0: number, _1: number, _2: number, _3: number, _4: number): void;
  _pvfs_lock_particles_of_material(_0: number, _1: number, _2: number, _3: number, _4: number): void;
  _pvfs_unlock_particles_of_material(_0: number, _1: number, _2: number, _3: number, _4: number): void;
  _pvfs_lock_particles(_0: number, _1: number, _2: number, _3: number): void;
  _pvfs_unlock_particles(_0: number, _1: number, _2: number, _3: number): void;
  _pvfs_set_particle_charges(_0: number, _1: number, _2: number, _3: number, _4: number, _5: number): void;
  _pvfs_query_circle(_0: number, _1: number, _2: number, _3: number, _4: number, _5: number, _6: number): number;
  _pvfs_query_rect(_0: number, _1: number, _2: number, _3: number, _4: number, _5: number, _6: number, _7: number): number;
  _pvfs_query_out(_0: number): number;
  _pvfs_fill_grid(_0: number, _1: number, _2: number): number;
  _pvfs_ops_buffer(_0: number, _1: number): number;
  _pvfs_run_ops(_0: number, _1: number, _2: number): number;
  _pvfs_set_material_springs(_0: number, _1: number, _2: number, _3: number, _4: number, _5: number, _6: number): void;
  _pvfs_clear_springs(_0: number): void;
  _pvfs_get_spring_count(_0: number): number;
  _pvfs_get_spring_indices(_0: number): number;
  _pvfs_build_springs_mask(_0: number, _1: number, _2: number): number;
}

export type MainModule = WasmModule & typeof RuntimeExports;
export default function MainModuleFactory (options?: unknown): Promise<MainModule>;
