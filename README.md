# Liquid Layers WASM (`pvfs2d`)

[![CI](https://github.com/kotsoft/liquid-layers-wasm/actions/workflows/ci.yml/badge.svg)](https://github.com/kotsoft/liquid-layers-wasm/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![WASM SIMD128](https://img.shields.io/badge/WebAssembly-SIMD128-654FF0.svg)](https://webassembly.org/)

A fast, zero-dependency **2D multi-phase fluid simulation** written in **C++23 + WebAssembly SIMD128**, powering [Liquid Layers](https://grantkot.com/ll/).

The entire Release solver compiles to a **~50 KB `.wasm` binary** (with TypeScript definitions via `--emit-tsd`), simulating thousands of interacting, immiscible fluid particles at 60+ fps in the browser, Web Workers, or Node.js.

**[Try the live demo → grantkot.com/ll](https://grantkot.com/ll/)**

**[Try the fork's Corrosion Lab → www.gavmor.com/liquid-layers-wasm/](https://www.gavmor.com/liquid-layers-wasm/)** — interactive acid corrosion and viscoelastic metal springs built on this fork's chemistry and solver additions.

---

## Features

- **Emergent Multi-Phase Physics (PVFS):** Double-density relaxation with per-material particle mass, gravity scale, stiffness, near-pressure, and immiscible surface tension — buoyancy and layering emerge naturally from real mass ratios under gravity or radial N-body attraction.
- **Particle Chemistry & Acidic Corrosion (`pvfs_chemistry`):** Dual-purpose per-particle `charge` (reagent potency / solid integrity), `N × N` reaction lookup table with `q`-weighted kinetics, stoichiometric neutralization, reaction fizz impulses, gas bubble nucleation/free-surface popping, and in-place phase transitions (e.g. `METAL → SLUDGE` self-passivation, `ACID → WATER`). Zero overhead when unused.
- **Clavet Viscoelastic Springs (`pvfs_springs`):** Intrusive-list Alg. 4 spring networks with plastic creep, corrosion-driven stiffness softening and fracture (`min(charge) < breakCharge`), re-heal prevention, and compaction-safe index remapping.
- **Data-Oriented WASM SIMD128:** Sparse occupied-cell spatial hashing (`10,000`-cell target grid), contiguous SoA neighbor gathering, and 4-wide `f32x4` SIMD inner loops (with portable native fallbacks for ASan/UBSan).
- **Static & Moving 2-Way Colliders:** Line segments, circles, AABBs, and rotated boxes with tangential `grip` (drag/spin coupling) and exact 6-float reaction force readouts (`contact weight`, `impulse`, `mean velocity`, `penetration count`).
- **Spatial Queries & Fill Grid:** Fast circle/rect aggregate queries (per-material counts, mass-weighted centroid/velocity, bounds, kinetic energy, nearest distance) and native WASM grid bucketing (`pvfs_fill_grid`).
- **Batched Command Buffer (`pvfs_run_ops`):** Submit emitters, solid-lattice spawners, forces, moving colliders, and queries in a single flat `Float32Array` to eliminate JS↔WASM boundary overhead.
- **Numerically Hardened:** Overlap-clamped pairwise push, spring overshoot clamping, configurable unconstrained per-step travel cap (`pvfs_set_max_step`), non-finite particle compaction (`removeNonFinite`), and automated Node smoke + native ASan/UBSan suites. Collision corrections may exceed the travel cap to keep particles outside solids.

---

## Quick Start (ES Module / TypeScript)

```ts
import createPVFS from './build/Release/pvfs2d.js'

const pvfs = await createPVFS()

// Create simulation (reserve particles, materials, hash cells, cell scratch)
const sim = pvfs._pvfs_new_sim(10000, 4, 12000, 512)
pvfs._pvfs_set_sim_size(sim, 800, 600, 0, 0, 1)

// Add two immiscible layers with different masses (buoyancy emerges naturally)
pvfs._pvfs_add_material(sim, 1.0, 2.0, 0.08, 0.12) // light fluid (id 0)
pvfs._pvfs_add_material(sim, 2.5, 2.0, 0.08, 0.12) // heavy fluid (id 1)

// Spawn 2,000 particles of each material
pvfs._pvfs_add_particles(sim, 2000, 0, 100, 100, 700, 300)
pvfs._pvfs_add_particles(sim, 2000, 1, 100, 300, 700, 500)

// Step loop
function step(dt = 1.0) {
  pvfs._pvfs_update_sim_before_collisions(sim, dt)
  // Optional: apply static/moving colliders here
  pvfs._pvfs_collide_particles_circle(sim, 400, 350, 60)
  pvfs._pvfs_update_sim_after_collisions(sim, dt)

  const count = pvfs._pvfs_get_particle_count(sim)
  const posPtr = pvfs._pvfs_get_particle_positions(sim) >>> 2
  const positions = pvfs.HEAPF32.subarray(posPtr, posPtr + count * 2) // [x0, y0, x1, y1, ...]
  return { count, positions }
}
```

---

## Build, Test & Run Demo

Requires [Emscripten (`emsdk`)](https://emscripten.org/), CMake ≥ 3.21, and Node.js ≥ 20 (plus `clang++` for the native sanitizer suite).

```bash
# Build Release WASM (ES module pvfs2d.js + classic script pvfs2d_v2_8.js + pvfs2d.d.ts)
make build

# Run the full Node.js WASM smoke & physics regression suite
make test

# Run the native C++23 ASan + UBSan memory/UB sanitizer suite
make sanitizer

# Serve the interactive WebGL/Canvas demos locally at http://localhost:8080
# (open /index.html for classic Liquid Layers, /corrosion.html for the Corrosion Lab)
make serve
```

---

## API Overview

| Module | Header | Key Exports |
| --- | --- | --- |
| **Core Solver** | [`src/pvfs.h`](src/pvfs.h) | `pvfs_new_sim`, `pvfs_delete_sim`, `pvfs_set_sim_size`, `pvfs_add_material`, `pvfs_set_material_physics`, `pvfs_set_material_phase`, `pvfs_add_particles`, `pvfs_add_particles_vel`, `pvfs_add_solid_rect`, `pvfs_add_solid_rect_aligned`, `pvfs_set_max_particles`, `pvfs_update_sim_before_collisions`, `pvfs_update_sim_after_collisions`, `pvfs_set_sim_gravity`, `pvfs_nbody`, `pvfs_set_max_step`, `pvfs_get_particle_positions`, `pvfs_get_particle_material_ids`, `pvfs_get_particle_charges`, `pvfs_get_particle_reaction_flash` |
| **Chemistry** | [`src/pvfs_chemistry.h`](src/pvfs_chemistry.h) | `pvfs_set_reaction`, `pvfs_clear_reactions`, `pvfs_set_reaction_flash_decay`, `pvfs_get_reaction_count`, `pvfs_get_phase_transition_count`, `pvfs_step_chemistry` |
| **Viscoelastic Springs** | [`src/pvfs_springs.h`](src/pvfs_springs.h) | `pvfs_set_material_springs`, `pvfs_build_springs`, `pvfs_build_springs_mask`, `pvfs_clear_springs`, `pvfs_get_spring_count`, `pvfs_get_spring_indices`, `pvfs_step_springs` |
| **Collisions** | [`src/pvfs_collision.h`](src/pvfs_collision.h) | `pvfs_collide_particles_{circle,line,rect,rotated_rect}`, `pvfs_collide_{line,circle,rect,box}_moving` (with `vx, vy, omega, grip` & 6-float reaction output) |
| **Interactions** | [`src/pvfs_interaction.h`](src/pvfs_interaction.h) | `pvfs_drag_particles`, `pvfs_attract_particles`, `pvfs_vortex_sim`, `pvfs_rotate_sim`, `pvfs_delete_particles`, `pvfs_delete_particles_of_material`, `pvfs_delete_particles_masked`, `pvfs_lock_particles`, `pvfs_unlock_particles`, `pvfs_lock_particles_of_material`, `pvfs_unlock_particles_of_material`, `pvfs_set_particle_charges` |
| **Queries** | [`src/pvfs_query.h`](src/pvfs_query.h) | `pvfs_query_circle`, `pvfs_query_rect`, `pvfs_query_out`, `pvfs_fill_grid` |
| **Batched Ops** | [`src/pvfs_ops.h`](src/pvfs_ops.h) | `pvfs_ops_buffer`, `pvfs_run_ops` (`PVFS_OP_EMIT`, `ATTRACT`, `VORTEX`, `DRAG`, `DELETE`, `LOCK`, `LOCK_MAT`, `SET_CHARGE`, `ADD_SOLID_RECT`, `LINE`, `CIRCLE`, `RECT`, `BOX`, `QUERY_*`) |

---

## Repository Layout

```text
src/
  types.h               # SIMD vector types, ParticleData, SpatialHash, Simulation state
  pvfs.{h,cpp}          # Core PVFS double-density relaxation & velocity/gravity solver
  pvfs_chemistry.{h,cpp}# Spatial-hash reaction LUT, stoichiometry, gas nucleation & phase flips
  pvfs_springs.{h,cpp}  # Clavet Alg. 4 viscoelastic springs with corrosion softening & fracture
  pvfs_collision.{h,cpp}# Static & moving colliders with tangential grip and reactions
  pvfs_interaction.{h,cpp}# Pointer drag, attract, vortex, delete, charge brush & anchoring
  pvfs_query.{h,cpp}    # Masked circle/rect aggregate queries & fill-grid bucketing
  pvfs_ops.{h,cpp}      # Flat command-buffer batch executor
web/                    # Interactive browser demos (index.html, corrosion.html, canvas.html)
test/
  smoke.test.mjs        # End-to-end WASM physics, chemistry, springs, query & ops tests
  sanitizer.cpp         # Native ASan + UBSan stress harness
CMakeLists.txt          # Emscripten build (ES6 module + classic script + .d.ts)
Makefile                # Convenience build/test/serve targets
```

---

## License

[MIT](LICENSE) © 2026 [Grant Kot](https://grantkot.com)
