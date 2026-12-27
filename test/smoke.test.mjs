// Runs against the Release build: cmake --build build --config Release && node test/smoke.test.mjs
import pvfs from '../build/Release/pvfs2d.js';
const M = await pvfs();
const W = 1280, H = 720;
let failures = 0;
const check = (ok, msg) => { console.log((ok ? 'ok   ' : 'FAIL ') + msg); if (!ok) failures++; };

function newSim() {
  const sim = M._pvfs_new_sim(36000, 4, 36000, 4096);
  M._pvfs_set_sim_size(sim, W, H, 0, 0, 1);
  for (const m of [1, .7, .48, .32]) M._pvfs_add_material(sim, m, 2, .25, .25);
  M._pvfs_set_sim_gravity(sim, 0, .82);
  M._pvfs_set_parameters(sim, 7.3, .08, .22, 2.15, 1, .7, .48, .32);
  return sim;
}
const count = sim => M._pvfs_get_particle_count(sim);
const positions = sim => new Float32Array(M.HEAPF32.buffer, M._pvfs_get_particle_positions(sim), count(sim) * 2);
const materials = sim => new Uint8Array(M.HEAPU8.buffer, M._pvfs_get_particle_material_ids(sim), count(sim));
function step(sim, n = 1) {
  for (let i = 0; i < n; i++) {
    M._pvfs_update_sim_before_collisions(sim, 1);
    M._pvfs_collide_particles_line(sim, 200, 500, 1000, 520, 12);
    M._pvfs_update_sim_after_collisions(sim, 1);
  }
}
const allFinite = sim => positions(sim).every(Number.isFinite);
const kr = sim => M._pvfs_get_kernel_radius(sim);
const near2 = (a, b, tol) => Math.abs(a - b) <= tol;
const o5 = sim => new Float32Array(M.HEAPF32.buffer, M._pvfs_query_out(sim), 6)[5];

// A large collision correction must not be undone by the travel limiter.
for (const n of [1, 2]) {
  const sim = newSim();
  M._pvfs_set_sim_gravity(sim, 0, 0);
  M._pvfs_set_max_step(sim, 0.1);
  M._pvfs_add_particles(sim, n, 0, 100, 100, 100, 100);
  M._pvfs_update_sim_before_collisions(sim, 1);
  M._pvfs_collide_particles_rect(sim, 90, 90, 110, 110);
  M._pvfs_update_sim_after_collisions(sim, 1);
  const pos = positions(sim);
  check(Array.from({length:n}, (_, i) => !(pos[2*i] > 90 && pos[2*i] < 110 && pos[2*i+1] > 90 && pos[2*i+1] < 110)).every(Boolean), `collision correction survives travel limiter (${n} particles): ${Array.from(pos)}`);
  M._pvfs_delete_sim(sim);
}

// 1. Baseline: settle a pool, nothing dropped.
{
  const sim = newSim();
  for (let i = 0; i < 4; i++) M._pvfs_add_particles(sim, 2000, i, 100 + i * 250, 60, 300 + i * 250, 400);
  step(sim, 120);
  check(count(sim) === 8000 && allFinite(sim) && M._pvfs_get_dropped_count(sim) === 0, `baseline: 8000 particles, finite, dropped=${M._pvfs_get_dropped_count(sim)}`);
  check(M._pvfs_check_finite(sim) === -1, 'check_finite reports -1 on a healthy sim');
  M._pvfs_delete_sim(sim);
}

// 2. Inject NaNs into scattered particles (including the last one) and confirm exactly those are removed
//    while every survivor keeps its own material id.
{
  const sim = newSim();
  for (let i = 0; i < 4; i++) M._pvfs_add_particles(sim, 2001, i, 100 + i * 250, 60, 300 + i * 250, 400); // odd count exercises tails
  step(sim, 30);
  const n = count(sim);
  const mats = Array.from(materials(sim));
  const pos = positions(sim);
  const victims = [0, 5, 40, 63, 64, 1000, 4000, n - 2, n - 1];
  for (const v of victims) pos[v * 2] = NaN;
  check(M._pvfs_check_finite(sim) === 0, 'check_finite finds the first bad index');
  step(sim, 1);
  check(count(sim) === n - victims.length, `dropped exactly ${victims.length} (count ${n} -> ${count(sim)})`);
  check(M._pvfs_get_dropped_count(sim) === victims.length, `dropped_count = ${M._pvfs_get_dropped_count(sim)}`);
  const expectedMats = mats.filter((_, i) => !victims.includes(i));
  const gotMats = Array.from(materials(sim));
  check(gotMats.every((m, i) => m === expectedMats[i]), 'surviving material ids stay aligned in order');
  step(sim, 60);
  check(allFinite(sim) && count(sim) === n - victims.length, 'no re-infection over 60 more steps');
  M._pvfs_delete_sim(sim);
}

// 3. NaN velocity (not position) is also caught, and does not spread through a cell.
{
  const sim = newSim();
  M._pvfs_add_particles(sim, 3000, 0, 300, 100, 500, 300);
  step(sim, 30);
  const n = count(sim);
  // Corrupt a position so the derived velocity of one particle is NaN next step; the old code would keep that velocity.
  positions(sim)[10 * 2 + 1] = Infinity;
  step(sim, 5);
  check(count(sim) === n - 1 && allFinite(sim), `single inf particle removed, rest intact (${count(sim)} of ${n})`);
  M._pvfs_delete_sim(sim);
}

// 4. Delete in a circle keeps lock data aligned: lock a clump, delete elsewhere, locked clump must stay put.
{
  const sim = newSim();
  M._pvfs_add_particles(sim, 1500, 1, 100, 100, 300, 300);   // will be deleted
  M._pvfs_add_particles(sim, 200, 2, 900, 300, 940, 340);    // will be locked
  step(sim, 5);
  M._pvfs_lock_particles(sim, 920, 320, 60);
  const before = positions(sim).slice();
  const lockedIdx = [];
  const mats = materials(sim);
  for (let i = 0; i < count(sim); i++) if (mats[i] === 2) lockedIdx.push(i);
  M._pvfs_delete_particles(sim, 200, 200, 400);
  check(count(sim) === 200 && Array.from(materials(sim)).every(m => m === 2), `delete_particles removed the clump, kept ${count(sim)} locked`);
  step(sim, 60);
  const after = positions(sim);
  let maxDrift = 0;
  for (let i = 0; i < 200; i++) {
    const src = lockedIdx[i];
    maxDrift = Math.max(maxDrift, Math.hypot(after[i * 2] - before[src * 2], after[i * 2 + 1] - before[src * 2 + 1]));
  }
  check(maxDrift < kr(sim), `locked particles still anchored after compaction (max drift ${maxDrift.toFixed(2)}px, kr ${kr(sim).toFixed(2)})`);
  M._pvfs_delete_sim(sim);
}

// 5. Per-step travel cap: a violent drag cannot move a particle more than maxStep in one step.
{
  const sim = newSim();
  M._pvfs_add_particles(sim, 500, 0, 600, 300, 700, 400);
  step(sim, 10);
  const before = positions(sim).slice();
  M._pvfs_drag_particles(sim, 650, 350, 200, 5000, -5000);
  step(sim, 1);
  const after = positions(sim);
  let maxMove = 0;
  for (let i = 0; i < count(sim); i++) maxMove = Math.max(maxMove, Math.hypot(after[i * 2] - before[i * 2], after[i * 2 + 1] - before[i * 2 + 1]));
  check(maxMove <= 4 * kr(sim) + 1e-3, `travel capped at 4 kr (moved ${maxMove.toFixed(2)}, cap ${(4 * kr(sim)).toFixed(2)})`);
  M._pvfs_set_max_step(sim, 1);
  M._pvfs_drag_particles(sim, 650, 350, 400, 5000, -5000);
  step(sim, 1);
  const after2 = positions(sim);
  maxMove = 0;
  for (let i = 0; i < count(sim); i++) maxMove = Math.max(maxMove, Math.hypot(after2[i * 2] - after[i * 2], after2[i * 2 + 1] - after[i * 2 + 1]));
  check(maxMove <= kr(sim) + 1e-3, `set_max_step(1) caps at 1 kr (moved ${maxMove.toFixed(2)})`);
  check(allFinite(sim) && count(sim) === 500, 'nothing dropped by the cap');
  M._pvfs_delete_sim(sim);
}

// 6. Out-of-range material ids and zero masses are tolerated.
{
  const sim = newSim();
  M._pvfs_add_particles(sim, 100, 9, 100, 100, 200, 200);
  M._pvfs_add_particles(sim, 100, -3, 100, 100, 200, 200);
  M._pvfs_set_parameters(sim, 7.3, .08, .22, 2.15, 0, 0, 0, 0);
  step(sim, 30);
  const mats = Array.from(materials(sim));
  check(count(sim) === 200 && mats.slice(0, 100).every(m => m === 3) && mats.slice(100).every(m => m === 0) && allFinite(sim), 'material ids clamped, zero masses do not NaN');
  M._pvfs_delete_sim(sim);
}

// 7. Exact-zero collider paths (0/0 in the push direction) must not produce NaN.
{
  const sim = newSim();
  M._pvfs_set_sim_gravity(sim, 0, 0);
  M._pvfs_add_particles(sim, 1, 0, 300, 300, 300, 300); // exactly at the circle centre
  M._pvfs_add_particles(sim, 1, 1, 400, 500, 400, 500); // exactly on the line axis
  for (let s = 0; s < 3; s++) {
    M._pvfs_update_sim_before_collisions(sim, 1);
    M._pvfs_collide_particles_circle(sim, 300, 300, 40);
    M._pvfs_collide_particles_line(sim, 200, 500, 600, 500, 12);
    M._pvfs_update_sim_after_collisions(sim, 1);
  }
  check(count(sim) === 2 && allFinite(sim), 'particle at circle centre / on line axis stays finite');
  M._pvfs_delete_sim(sim);
}

// 8. Emitter overpressure without colliders: unconstrained travel stays under the cap.
//    Collision projections can exceed the cap when needed to leave a solid.
{
  const sim = newSim();
  let worst = 0;
  for (let s = 0; s < 400; s++) {
    for (let m = 0; m < 4; m++) M._pvfs_add_particles(sim, 10, m, 638, 470, 642, 474);
    const before = positions(sim).slice();
    M._pvfs_update_sim_before_collisions(sim, 1);
    M._pvfs_update_sim_after_collisions(sim, 1);
    const after = positions(sim);
    const n = Math.min(before.length, after.length) / 2;
    for (let i = 0; i < n; i++) worst = Math.max(worst, Math.hypot(after[i * 2] - before[i * 2], after[i * 2 + 1] - before[i * 2 + 1]));
  }
  check(worst <= 4 * kr(sim) + 1e-3 && allFinite(sim) && M._pvfs_get_dropped_count(sim) === 0, `emitter overpressure: worst step ${worst.toFixed(1)}px, ${count(sim)} particles, none dropped`);
  M._pvfs_delete_sim(sim);
}

// 9. unlock_particles releases anchored particles; delete_particles_of_material is selective.
{
  const sim = newSim();
  M._pvfs_add_particles(sim, 300, 0, 600, 100, 700, 200);
  M._pvfs_add_particles(sim, 300, 2, 600, 100, 700, 200);
  step(sim, 5);
  M._pvfs_lock_particles(sim, 650, 150, 200);
  step(sim, 60);
  const lockedY = positions(sim).filter((_, i) => i % 2 === 1);
  const avgLocked = lockedY.reduce((a, b) => a + b, 0) / lockedY.length;
  check(avgLocked < 260, `locked particles held against gravity (avg y ${avgLocked.toFixed(0)})`);
  M._pvfs_unlock_particles(sim, 650, 150, 200);
  step(sim, 120);
  const freeY = positions(sim).filter((_, i) => i % 2 === 1);
  const avgFree = freeY.reduce((a, b) => a + b, 0) / freeY.length;
  check(avgFree > avgLocked + 100, `unlocked particles fall (avg y ${avgFree.toFixed(0)})`);
  M._pvfs_delete_particles_of_material(sim, 650, avgFree, 2000, 2);
  check(count(sim) === 300 && Array.from(materials(sim)).every(m => m === 0), 'delete_particles_of_material removed only material 2');
  M._pvfs_delete_sim(sim);
}

// 10. Rotated box collider keeps particles out of its interior.
{
  const sim = newSim();
  M._pvfs_add_particles(sim, 2000, 0, 400, 50, 900, 200);
  const angle = .4, bx = 640, by = 420, bw = 300, bh = 80;
  for (let s = 0; s < 240; s++) {
    M._pvfs_update_sim_before_collisions(sim, 1);
    M._pvfs_collide_particles_rotated_rect(sim, bx, by, bw, bh, angle, 1);
    M._pvfs_update_sim_after_collisions(sim, 1);
  }
  const pos = positions(sim);
  let inside = 0;
  const c = Math.cos(angle), s = Math.sin(angle);
  for (let i = 0; i < pos.length; i += 2) {
    const dx = pos[i] - bx, dy = pos[i + 1] - by;
    const u = dx * c + dy * s, v = -dx * s + dy * c;
    if (u > 2 && u < bw - 2 && v > 2 && v < bh - 2) inside++;
  }
  check(inside === 0 && allFinite(sim), `rotated rect: ${inside} particles inside after settling`);
  M._pvfs_delete_sim(sim);
}

// 11. Queries agree with a brute-force pass over the readback arrays, for both the hashed
//     path (right after a step) and the fallback path (after add_particles invalidates it).
{
  const Q = {COUNT:1, CENTROID:2, VELOCITY:4, BOUNDS:8, ENERGY:16, LOCKED:32, NEAREST:64};
  const ALL = 127;
  const masses = [1, .7, .48, .32];
  const sim = newSim();
  for (let i = 0; i < 4; i++) M._pvfs_add_particles(sim, 1500, i, 100 + i * 250, 60, 300 + i * 250, 400);
  step(sim, 40);
  M._pvfs_lock_particles(sim, 640, 300, 60);
  const outPtr = M._pvfs_query_out(sim);
  const out = () => new Float32Array(M.HEAPF32.buffer, outPtr, 16);

  function brute(inside, materialMask) {
    const pos = positions(sim), mats = materials(sim);
    // velocities are not exported; recover them from the query's own velocity slot only via consistency checks below
    const r = {count:0, per:[0,0,0,0], mass:0, cx:0, cy:0, minX:Infinity, minY:Infinity, maxX:-Infinity, maxY:-Infinity};
    for (let i = 0; i < count(sim); i++) {
      const m = mats[i];
      if (!((materialMask >> m) & 1)) continue;
      const x = pos[i * 2], y = pos[i * 2 + 1];
      if (!inside(x, y)) continue;
      r.count++; r.per[m]++;
      r.mass += masses[m]; r.cx += masses[m] * x; r.cy += masses[m] * y;
      r.minX = Math.min(r.minX, x); r.minY = Math.min(r.minY, y); r.maxX = Math.max(r.maxX, x); r.maxY = Math.max(r.maxY, y);
    }
    return r;
  }
  const near = (a, b, tol = 1e-3) => Math.abs(a - b) <= tol * Math.max(1, Math.abs(b));

  function checkCircle(label, x, y, radius, materialMask) {
    const n = M._pvfs_query_circle(sim, x, y, radius, materialMask, ALL, outPtr);
    const o = out();
    const b = brute((px, py) => (px - x) ** 2 + (py - y) ** 2 < radius * radius, materialMask);
    const ok = n === b.count && o[0] === b.count && [0,1,2,3].every(m => o[1 + m] === b.per[m])
      && (b.count === 0 || (near(o[5], b.cx / b.mass) && near(o[6], b.cy / b.mass)
      && near(o[9], b.minX) && near(o[10], b.minY) && near(o[11], b.maxX) && near(o[12], b.maxY)));
    check(ok, `${label}: circle query count ${n} (brute ${b.count}), per-material ${Array.from(o.slice(1, 5))}`);
    return n;
  }
  function checkRect(label, minX, minY, maxX, maxY, materialMask) {
    const n = M._pvfs_query_rect(sim, minX, minY, maxX, maxY, materialMask, ALL, outPtr);
    const o = out();
    const b = brute((px, py) => px >= minX && px < maxX && py >= minY && py < maxY, materialMask);
    const ok = n === b.count && o[0] === b.count && [0,1,2,3].every(m => o[1 + m] === b.per[m])
      && (b.count === 0 || (near(o[5], b.cx / b.mass) && near(o[6], b.cy / b.mass)));
    check(ok, `${label}: rect query count ${n} (brute ${b.count})`);
    return n;
  }

  checkCircle('hashed', 640, 300, 120, 0xF);
  checkCircle('hashed, material 2 only', 640, 300, 200, 1 << 2);
  checkRect('hashed', 300, 100, 900, 380, 0xF);
  checkRect('hashed, materials 0+3', 0, 0, 1280, 720, 0b1001);
  const lockedInside = M._pvfs_query_circle(sim, 640, 300, 60, 0xF, Q.LOCKED | Q.COUNT, outPtr);
  check(lockedInside > 0 && out()[14] === lockedInside, `locked slot counts the anchored particles (${out()[14]} of ${lockedInside})`);
  M._pvfs_query_circle(sim, 640, 300, 60, 0xF, Q.NEAREST, outPtr);
  check(out()[15] >= 0 && out()[15] < 60, `nearest distance ${out()[15].toFixed(2)}px`);
  check(M._pvfs_query_circle(sim, 5000, 5000, 10, 0xF, ALL, outPtr) === 0 && out()[15] === -1, 'empty query returns 0 and nearest -1');
  // fieldMask 0 with a null buffer is the cheap existence check
  check(M._pvfs_query_circle(sim, 640, 300, 120, 0xF, 0, 0) > 0, 'count-only query with null out');

  // Velocity + energy: set a known velocity with drag, query before the next step.
  M._pvfs_drag_particles(sim, 640, 300, 80, 3, -2);
  M._pvfs_query_circle(sim, 640, 300, 80, 0xF, Q.VELOCITY | Q.ENERGY | Q.COUNT, outPtr);
  const vo = out();
  check(near(vo[7], 3, 1e-4) && near(vo[8], -2, 1e-4), `velocity slot reflects dragged velocity (${vo[7].toFixed(3)}, ${vo[8].toFixed(3)})`);
  check(vo[13] > 0, `energy slot positive (${vo[13].toFixed(2)})`);

  // Stale hash: add particles (invalidates) and query again via the full-scan path.
  M._pvfs_add_particles(sim, 200, 1, 600, 250, 680, 350);
  checkCircle('stale hash', 640, 300, 120, 0xF);
  checkRect('stale hash', 300, 100, 900, 380, 0b0010);

  // fill_grid matches JS bucketing.
  const cols = 32, rows = 18;
  const gridPtr = M._pvfs_fill_grid(sim, cols, rows);
  const grid = new Uint16Array(M.HEAPU16.buffer, gridPtr, cols * rows * 4);
  const js = new Uint16Array(cols * rows * 4);
  const pos = positions(sim), mats = materials(sim);
  for (let i = 0; i < count(sim); i++) {
    const c = Math.max(0, Math.min(cols - 1, Math.floor(pos[i * 2] / W * cols)));
    const r = Math.max(0, Math.min(rows - 1, Math.floor(pos[i * 2 + 1] / H * rows)));
    js[(r * cols + c) * 4 + mats[i]]++;
  }
  let mismatches = 0;
  for (let i = 0; i < js.length; i++) if (js[i] !== grid[i]) mismatches++;
  check(mismatches === 0, `fill_grid matches JS bucketing (${mismatches} mismatched cells)`);
  M._pvfs_delete_sim(sim);
}

// 12. Moving colliders: carry, reaction, rotation, grip, and containment.
{
  const out = sim => new Float32Array(M.HEAPF32.buffer, M._pvfs_query_out(sim), 6);
  const meanVelocity = (sim, x, y, r) => { M._pvfs_query_circle(sim, x, y, r, 0xF, 4 | 1, M._pvfs_query_out(sim)); const o = new Float32Array(M.HEAPF32.buffer, M._pvfs_query_out(sim), 16); return {count:o[0], vx:o[7], vy:o[8]}; };

  // (a) Liquid resting on a horizontal line that slides right rides along with it.
  {
    const sim = newSim();
    M._pvfs_add_particles(sim, 1500, 0, 450, 380, 830, 470);
    const settle = () => { for (let i = 0; i < 90; i++) { M._pvfs_update_sim_before_collisions(sim, 1); M._pvfs_collide_line_moving(sim, 400, 500, 880, 500, 8, 0, 0, 0, 0, 0); M._pvfs_update_sim_after_collisions(sim, 1); } };
    settle();
    let lineX = 0;
    for (let i = 0; i < 40; i++) {
      lineX += 1.5;
      M._pvfs_update_sim_before_collisions(sim, 1);
      M._pvfs_collide_line_moving(sim, 400 + lineX, 500, 880 + lineX, 500, 8, 1.5, 0, 0, kr(sim) * .5, 0);
      M._pvfs_update_sim_after_collisions(sim, 1);
    }
    // filter_velocities clamps each particle to its cell mean +-0.05 kr per step, so the
    // contact layer cannot fully hold the platform speed while the layer above lags.
    M._pvfs_query_rect(sim, 480 + lineX, 500 - 8 - kr(sim) * .5, 800 + lineX, 500 - 8, 0xF, 4 | 1, M._pvfs_query_out(sim));
    const layer = new Float32Array(M.HEAPF32.buffer, M._pvfs_query_out(sim), 16);
    check(layer[0] > 50 && layer[7] > .6 && layer[7] < 1.8, `sliding platform: contact layer follows the platform (mean vx ${layer[7].toFixed(2)} of 1.5, ${layer[0]} particles)`);
    const v = meanVelocity(sim, 640 + lineX, 470, 150);
    check(v.count > 200 && v.vx > .2, `momentum spreads into the pool (mean vx ${v.vx.toFixed(2)})`);
    M._pvfs_delete_sim(sim);
  }

  // (b) A lift rising into a pool reports an upward push on the liquid and a contact count.
  {
    const sim = newSim();
    M._pvfs_add_particles(sim, 3000, 1, 400, 200, 880, 500);
    for (let i = 0; i < 60; i++) { M._pvfs_update_sim_before_collisions(sim, 1); M._pvfs_collide_line_moving(sim, 300, 560, 980, 560, 8, 0, 0, 0, 0, 0); M._pvfs_update_sim_after_collisions(sim, 1); }
    let top = 540, contact = 0, pushY = 0, count = 0;
    for (let i = 0; i < 30; i++) {
      top -= 2;
      M._pvfs_update_sim_before_collisions(sim, 1);
      M._pvfs_collide_line_moving(sim, 300, 560, 980, 560, 8, 0, 0, 0, 0, 0);
      const n = M._pvfs_collide_rect_moving(sim, 600, top, 680, top + 40, 0, -2, kr(sim) * .5, M._pvfs_query_out(sim));
      const o = out(sim);
      contact += o[0]; pushY += o[2]; count += n;
      M._pvfs_update_sim_after_collisions(sim, 1);
    }
    check(count > 0 && o5(sim) >= 0 && pushY < 0 && contact > 0, `rising lift: ${count} penetrations, push y ${pushY.toFixed(1)} (upward), contact ${contact.toFixed(1)}`);
    check(allFinite(sim), 'lift scenario stays finite');
    M._pvfs_delete_sim(sim);
  }

  // (c) A spinning box imparts tangential velocity to liquid around it.
  {
    const sim = newSim();
    M._pvfs_set_sim_gravity(sim, 0, 0);
    M._pvfs_add_particles(sim, 4000, 2, 440, 160, 840, 560);
    for (let i = 0; i < 30; i++) { M._pvfs_update_sim_before_collisions(sim, 1); M._pvfs_collide_box_moving(sim, 640, 360, 90, 20, 0, 0, 0, 0, 0, 0); M._pvfs_update_sim_after_collisions(sim, 1); }
    let angle = 0; const omega = .04;
    for (let i = 0; i < 60; i++) {
      angle += omega;
      M._pvfs_update_sim_before_collisions(sim, 1);
      M._pvfs_collide_box_moving(sim, 640, 360, 90, 20, angle, 0, 0, omega, kr(sim), 0);
      M._pvfs_update_sim_after_collisions(sim, 1);
    }
    // Angular momentum about the centre over the surrounding ring.
    const pos = positions(sim);
    M._pvfs_query_circle(sim, 640, 360, 160, 0xF, 1, M._pvfs_query_out(sim));
    let spin = 0, n = 0;
    const o = new Float32Array(M.HEAPF32.buffer, M._pvfs_query_out(sim), 16);
    // approximate: sample velocity on 4 points around the box via small circle queries
    for (const [x, y, ex, ey] of [[640, 250, 1, 0], [750, 360, 0, 1], [640, 470, -1, 0], [530, 360, 0, -1]]) {
      const v = meanVelocity(sim, x, y, 45);
      spin += v.vx * ex + v.vy * ey; n += v.count;
    }
    check(spin > .1 && allFinite(sim), `spinning box drives circulation (tangential sum ${spin.toFixed(2)})`);
    M._pvfs_delete_sim(sim);
  }

  // (d) Static moving-colliders contain liquid like the originals.
  {
    const sim = newSim();
    M._pvfs_add_particles(sim, 2000, 0, 400, 50, 900, 200);
    for (let i = 0; i < 240; i++) {
      M._pvfs_update_sim_before_collisions(sim, 1);
      M._pvfs_collide_box_moving(sim, 640, 420, 150, 40, .4, 0, 0, 0, 0, 0);
      M._pvfs_collide_circle_moving(sim, 400, 420, 50, 0, 0, 0, 0, 0);
      M._pvfs_update_sim_after_collisions(sim, 1);
    }
    const pos = positions(sim);
    let inside = 0;
    const c = Math.cos(.4), s = Math.sin(.4);
    for (let i = 0; i < pos.length; i += 2) {
      const dx = pos[i] - 640, dy = pos[i + 1] - 420;
      const u = dx * c + dy * s, v = -dx * s + dy * c;
      if (Math.abs(u) < 148 && Math.abs(v) < 38) inside++;
      if (Math.hypot(pos[i] - 400, pos[i + 1] - 420) < 48) inside++;
    }
    check(inside === 0 && allFinite(sim), `static box/circle moving-colliders: ${inside} particles inside`);
    M._pvfs_delete_sim(sim);
  }
}

// 13. Emitters with velocity, and the particle budget.
{
  const sim = newSim();
  M._pvfs_set_sim_gravity(sim, 0, 0);
  const added = M._pvfs_add_particles_vel(sim, 200, 1, 300, 300, 320, 320, 4, -1, .2);
  M._pvfs_query_rect(sim, 0, 0, 1280, 720, 0xF, 4 | 1, M._pvfs_query_out(sim));
  const o = new Float32Array(M.HEAPF32.buffer, M._pvfs_query_out(sim), 16);
  check(added === 200 && near2(o[7], 4, .15) && near2(o[8], -1, .15), `add_particles_vel: ${added} added with mean velocity (${o[7].toFixed(2)}, ${o[8].toFixed(2)})`);
  step(sim, 5);
  M._pvfs_query_rect(sim, 0, 0, 1280, 720, 0xF, 2 | 1, M._pvfs_query_out(sim));
  check(o[5] > 320, `jet has travelled right (centroid x ${o[5].toFixed(0)})`);

  M._pvfs_set_max_particles(sim, 250);
  const a1 = M._pvfs_add_particles(sim, 100, 0, 100, 100, 200, 200);
  const a2 = M._pvfs_add_particles(sim, 100, 0, 100, 100, 200, 200);
  check(a1 === 50 && a2 === 0 && count(sim) === 250, `budget: ${a1} then ${a2} added, count ${count(sim)} of 250`);
  M._pvfs_set_max_particles(sim, 0);
  check(M._pvfs_add_particles(sim, 10, 0, 100, 100, 200, 200) === 10, 'budget 0 lifts the cap');
  M._pvfs_delete_sim(sim);
}

// 14. Batched ops reproduce the individual calls and write outputs in place.
{
  const OP = 32, OUT = 16;
  const build = (sim, records) => {
    const ptr = M._pvfs_ops_buffer(sim, records.length);
    const buf = new Float32Array(M.HEAPF32.buffer, ptr, records.length * OP);
    buf.fill(0);
    records.forEach((r, i) => buf.set(r, i * OP));
    return buf;
  };
  const simA = newSim(), simB = newSim();
  for (const sim of [simA, simB]) { M._pvfs_add_particles(sim, 3000, 0, 300, 100, 900, 300); M._pvfs_set_sim_gravity(sim, 0, .82); }
  // A: direct calls. B: the same work as ops. Both start from identical particle sets.
  new Float32Array(M.HEAPF32.buffer, M._pvfs_get_particle_positions(simB), 6000).set(new Float32Array(M.HEAPF32.buffer, M._pvfs_get_particle_positions(simA), 6000));
  for (let s = 0; s < 40; s++) {
    // before step
    M._pvfs_attract_particles(simA, 640, 250, 120, .3);
    M._pvfs_vortex_sim(simA, 500, 250, 100, .4);
    const pre = build(simB, [[2, 640, 250, 120, .3], [3, 500, 250, 100, .4], [20, 640, 300, 200, 0xF, 127]]);
    M._pvfs_run_ops(simB, 0, 2);
    // step + colliders
    M._pvfs_update_sim_before_collisions(simA, 1); M._pvfs_update_sim_before_collisions(simB, 1);
    M._pvfs_collide_line_moving(simA, 300, 500, 980, 520, 10, 0, 0, 0, 0, 0);
    M._pvfs_collide_box_moving(simA, 640, 400, 60, 20, .3, 0, 0, .01, 4, 0);
    build(simB, [[2, 640, 250, 120, .3], [3, 500, 250, 100, .4], [20, 640, 300, 200, 0xF, 127], [10, 300, 500, 980, 520, 10, 0, 0, 0, 0], [13, 640, 400, 60, 20, .3, 0, 0, .01, 4]]);
    M._pvfs_run_ops(simB, 3, 2);
    M._pvfs_update_sim_after_collisions(simA, 1); M._pvfs_update_sim_after_collisions(simB, 1);
  }
  const pa = positions(simA), pb = positions(simB);
  let maxDiff = 0;
  for (let i = 0; i < pa.length; i++) maxDiff = Math.max(maxDiff, Math.abs(pa[i] - pb[i]));
  check(count(simA) === count(simB) && maxDiff === 0, `ops match direct calls bit-for-bit after 40 steps (max diff ${maxDiff})`);

  // Query op output lands in the record; collider op output is a reaction.
  const buf = build(simB, [[20, 640, 300, 200, 0xF, 127], [21, 0, 0, 1280, 720, 0b0001, 1], [12, 600, 380, 680, 420, 0, -2, 4], [0], [0]]);
  M._pvfs_run_ops(simB, 0, 2);
  const direct = M._pvfs_query_circle(simB, 640, 300, 200, 0xF, 127, M._pvfs_query_out(simB));
  const directOut = new Float32Array(M.HEAPF32.buffer, M._pvfs_query_out(simB), 16);
  let same = buf[OUT] === direct;
  for (let k = 0; k < 16; k++) if (buf[OUT + k] !== directOut[k]) same = false;
  check(same, `query op output equals pvfs_query_circle (${direct} matched)`);
  check(buf[OP + OUT] === count(simB), `rect query op over the world counts everything (${buf[OP + OUT]})`);
  M._pvfs_update_sim_before_collisions(simB, 1);
  M._pvfs_run_ops(simB, 2, 1);
  M._pvfs_update_sim_after_collisions(simB, 1);
  check(buf[2 * OP + OUT + 5] >= 0 && Number.isFinite(buf[2 * OP + OUT + 1]), `collider op wrote a reaction (penetrating ${buf[2 * OP + OUT + 5]})`);
  check(M._pvfs_run_ops(simB, 0, 99) === 3 && M._pvfs_run_ops(simB, 5, 5) === 0, 'run_ops clamps ranges and skips empty records');
  M._pvfs_delete_sim(simA); M._pvfs_delete_sim(simB);
}

// 15. Memory safety & edge-case hardening (resize shrink, stale-hash colliders, zero radius/dt, NaN fill_grid).
{
  const sim = newSim();
  M._pvfs_add_particles(sim, 1000, 1, 0, 0, 1280, 720);
  step(sim, 2);
  // Shrink dramatically so old occupied cell IDs exceed new numCells.
  M._pvfs_set_sim_size(sim, 200, 150, 0, 0, 0);
  // Legacy colliders with stale hash after resize + delete.
  M._pvfs_collide_particles_circle(sim, 100, 75, 40);
  M._pvfs_collide_particles_rect(sim, 40, 40, 120, 120);
  step(sim, 2);
  M._pvfs_delete_particles(sim, 100, 75, 50);
  M._pvfs_collide_particles_line(sim, 10, 10, 190, 140, 10);
  // Zero/negative guards.
  M._pvfs_attract_particles(sim, 100, 75, 0, 1);
  M._pvfs_vortex_sim(sim, 100, 75, 0, 1);
  M._pvfs_set_sim_size(sim, 0, 0, 0, 0, 0);
  M._pvfs_update_sim_after_collisions(sim, 0);
  // NaN particle before fill_grid must not OOB.
  if (count(sim) > 0) {
    const pos = positions(sim);
    pos[0] = Number.NaN;
    M._pvfs_fill_grid(sim, 8, 8);
    step(sim, 2);
  }
  check(allFinite(sim), 'resize shrink, stale-hash legacy colliders, zero guards, and NaN fill_grid stay finite');
  M._pvfs_delete_sim(sim);
}

// 16. Particle chemistry: stoichiometry, phase flips (METAL -> SLUDGE/GAS, ACID -> WATER),
//     inert GLASS immunity, and rising GAS free-surface evaporation.
{
  const sim = M._pvfs_new_sim(8000, 8, 8000, 2048);
  M._pvfs_set_sim_size(sim, W, H, 0, 0, 1);
  for (let i = 0; i < 6; i++) M._pvfs_add_material(sim, 1, 2, .25, .25);
  M._pvfs_set_sim_gravity(sim, 0, .85);
  M._pvfs_set_parameters(sim, 6.5, .08, .15, 2.0, 1.45, 1.05, .82, 1.25);
  // 0: SLUDGE, 1: ACID, 2: WATER, 3: METAL, 4: GLASS, 5: GAS
  M._pvfs_set_material_physics(sim, 0, 1.45, 1.0, .1);
  M._pvfs_set_material_physics(sim, 1, 1.05, 1.0, .1);
  M._pvfs_set_material_physics(sim, 2, 0.82, 1.0, .1);
  M._pvfs_set_material_physics(sim, 3, 1.25, 1.0, .85);
  M._pvfs_set_material_physics(sim, 4, 1.50, 1.0, 1.0);
  M._pvfs_set_material_physics(sim, 5, 0.20, -0.5, .1);

  M._pvfs_set_material_phase(sim, 1, 0, 0, 2, 1, 0);
  M._pvfs_set_material_phase(sim, 3, 0, 0, 0, 1, .25);
  M._pvfs_set_material_phase(sim, 5, .03, 1.5, -2, 0, 0);
  M._pvfs_set_reaction(sim, 1, 3, .12, .75, 5, .35, .03);

  const glassLeft = M._pvfs_add_solid_rect(sim, 4, 376, 360, 396, 496, .55, 1, 0);
  const glassRight = M._pvfs_add_solid_rect(sim, 4, 624, 360, 644, 496, .55, 1, 0);
  const glassN = glassLeft + glassRight;
  const metalN = M._pvfs_add_solid_rect(sim, 3, 400, 440, 620, 496, .55, 1, 0);
  const acidN = M._pvfs_add_particles(sim, 360, 1, 408, 385, 612, 438);
  const initialTotal = glassN + metalN + acidN;

  let sawReactions = false, sawFlash = false, sawGas = false;
  for (let s = 0; s < 240; s++) {
    M._pvfs_update_sim_before_collisions(sim, 1);
    M._pvfs_update_sim_after_collisions(sim, 1);
    if (M._pvfs_get_reaction_count(sim) > 0) sawReactions = true;
    const flash = new Uint8Array(M.HEAPU8.buffer, M._pvfs_get_particle_reaction_flash(sim), count(sim));
    if (!sawFlash && flash.some(f => f > 0)) sawFlash = true;
    const mats = materials(sim);
    if (!sawGas && mats.includes(5)) sawGas = true;
  }

  const mats = Array.from(materials(sim));
  const chg = new Float32Array(M.HEAPF32.buffer, M._pvfs_get_particle_charges(sim), count(sim));
  const sludgeAfter = mats.filter(m => m === 0).length;
  const waterAfter = mats.filter(m => m === 2).length;
  const metalAfter = mats.filter(m => m === 3).length;
  const glassAfter = mats.filter(m => m === 4).length;
  let glassIntact = true;
  for (let i = 0; i < mats.length; i++) if (mats[i] === 4 && chg[i] !== 1) glassIntact = false;

  check(sawReactions && sawFlash, 'chemistry: active reactions and reactionFlash triggered');
  check(metalAfter < metalN && sludgeAfter > 0, `corrosion dissolved metal (${metalN} -> ${metalAfter}) into sludge (${sludgeAfter})`);
  check(waterAfter > 0, `stoichiometry neutralized acid into water (${waterAfter})`);
  check(sawGas && count(sim) < initialTotal, `gas bubbles nucleated and evaporated at free surface (${initialTotal} -> ${count(sim)})`);
  check(glassAfter === glassN && glassIntact, `inert glass untouched (${glassAfter}/${glassN}, charge intact)`);
  check(allFinite(sim) && M._pvfs_get_dropped_count(sim) === 0, 'chemistry sim stays finite with zero NaN drops');
  M._pvfs_delete_sim(sim);
}

// 17. Viscoelastic springs: beam holds under load, corrodes & fractures without re-healing,
//     and stays valid across particle deletion/compaction.
{
  const sim = M._pvfs_new_sim(4000, 6, 4000, 1024);
  M._pvfs_set_sim_size(sim, W, H, 0, 0, 1);
  for (let i = 0; i < 4; i++) M._pvfs_add_material(sim, 1, 2, .25, .25);
  M._pvfs_set_sim_gravity(sim, 0, .6);
  M._pvfs_set_parameters(sim, 6.0, .08, .15, 2.0, 1.4, 1.0, .8, 1.2);
  M._pvfs_set_material_physics(sim, 3, 1.2, 1.0, .9);
  M._pvfs_set_material_phase(sim, 3, 0, 0, 0, 1, .25);
  M._pvfs_set_material_springs(sim, 3, .4, .08, .2, .35, 0.0);
  M._pvfs_set_reaction(sim, 1, 3, .08, .4, -1, 0, 0);

  M._pvfs_add_solid_rect(sim, 3, 400, 300, 760, 330, .55, 0, 1);
  M._pvfs_lock_particles_of_material(sim, 410, 315, 32, 3);
  M._pvfs_lock_particles_of_material(sim, 750, 315, 32, 3);
  const initialSprings = M._pvfs_get_spring_count(sim);
  check(initialSprings > 50, `spring bridge built (${initialSprings} springs)`);

  // Settle dry bridge: springs stay intact.
  for (let s = 0; s < 30; s++) { M._pvfs_update_sim_before_collisions(sim, 1); M._pvfs_update_sim_after_collisions(sim, 1); }
  const drySprings = M._pvfs_get_spring_count(sim);
  check(drySprings > 40, `dry bridge retains springs (${drySprings})`);

  // Pour acid onto bridge center: springs sever and corroded region does not re-heal.
  M._pvfs_add_particles(sim, 450, 1, 520, 270, 640, 315);
  for (let s = 0; s < 120; s++) { M._pvfs_update_sim_before_collisions(sim, 1); M._pvfs_update_sim_after_collisions(sim, 1); }
  const wetSprings = M._pvfs_get_spring_count(sim);
  const scWet = wetSprings;
  const idxWet = new Int32Array(M.HEAP32.buffer, M._pvfs_get_spring_indices(sim), scWet * 2);
  const chgWet = new Float32Array(M.HEAPF32.buffer, M._pvfs_get_particle_charges(sim), count(sim));
  let corrodedSpringFound = false;
  for (let s = 0; s < scWet; s++) {
    if (Math.min(chgWet[idxWet[2 * s]], chgWet[idxWet[2 * s + 1]]) < 0.35) corrodedSpringFound = true;
  }
  check(wetSprings < drySprings && !corrodedSpringFound, `acid corrosion fractured springs without re-healing (${drySprings} -> ${wetSprings})`);

  // Delete a region and verify all surviving spring endpoints remain in bounds.
  M._pvfs_delete_particles(sim, 450, 315, 40);
  const sc = M._pvfs_get_spring_count(sim);
  const idx = new Int32Array(M.HEAP32.buffer, M._pvfs_get_spring_indices(sim), sc * 2);
  const pc = count(sim);
  let valid = true;
  for (let i = 0; i < idx.length; i++) if (idx[i] < 0 || idx[i] >= pc) valid = false;
  check(valid && allFinite(sim), `spring indices valid after compaction (${sc} springs, ${pc} particles)`);
  M._pvfs_delete_sim(sim);
}

// 18. New batched ops: ADD_SOLID_RECT, LOCK_MAT, SET_CHARGE.
{
  const OP = 32, OUT = 16;
  const sim = newSim();
  const ptr = M._pvfs_ops_buffer(sim, 3);
  const buf = new Float32Array(M.HEAPF32.buffer, ptr, 3 * OP);
  buf.fill(0);
  buf.set([15, 2, 300, 300, 420, 340, .6, 0, 0], 0);       // PVFS_OP_ADD_SOLID_RECT
  buf.set([8, 360, 320, 100, 2], OP);                      // PVFS_OP_LOCK_MAT
  buf.set([14, 360, 320, 100, 2, .42], 2 * OP);            // PVFS_OP_SET_CHARGE
  const ran = M._pvfs_run_ops(sim, 0, 3);
  const added = buf[OUT];
  const chg = new Float32Array(M.HEAPF32.buffer, M._pvfs_get_particle_charges(sim), count(sim));
  check(ran === 3 && added > 0 && count(sim) === added, `batched ADD_SOLID_RECT spawned ${added} particles`);
  check(chg.every(c => Math.abs(c - 0.42) < 1e-5), 'batched SET_CHARGE updated all spawned particles to 0.42');
  M._pvfs_delete_sim(sim);
}

// 19. pvfs_move_sim / pvfs_set_sim_size shifts lockedPositions so anchored solids do not snap back.
{
  const sim = newSim();
  M._pvfs_set_material_physics(sim, 3, 1.4, 1.0, 0.9);
  const n = M._pvfs_add_solid_rect(sim, 3, 200, 200, 260, 240, 0.65, 1, 0);
  const before = positions(sim).slice();
  const dx = 140, dy = 85;
  M._pvfs_set_sim_size(sim, W + 200, H + 120, dx, dy, 0);
  step(sim, 40);
  const after = positions(sim);
  let maxErr = 0;
  for (let i = 0; i < n; i++) {
    maxErr = Math.max(maxErr, Math.hypot(after[2 * i] - (before[2 * i] + dx), after[2 * i + 1] - (before[2 * i + 1] + dy)));
  }
  check(maxErr < kr(sim) * 0.5, `locked anchors translate with pvfs_set_sim_size (max err ${maxErr.toFixed(2)}px)`);
  M._pvfs_delete_sim(sim);
}

// 20. pvfs_set_sim_size(..., firstTime=0) preserves custom unit gravity set via pvfs_set_sim_gravity.
{
  const sim = newSim();
  M._pvfs_set_sim_gravity(sim, 1.0, 0.0); // horizontal gravity to the right
  M._pvfs_add_particles(sim, 120, 0, 200, 300, 260, 360);
  M._pvfs_set_sim_size(sim, 1000, 600, 0, 0, 0); // resize must NOT reset gravity to (0, 1)
  step(sim, 50);
  M._pvfs_query_rect(sim, 0, 0, 1000, 600, 1, 2 | 1, M._pvfs_query_out(sim));
  const o = new Float32Array(M.HEAPF32.buffer, M._pvfs_query_out(sim), 16);
  check(o[5] > 270 && Math.abs(o[6] - 330) < 20, `custom gravity survives resize (centroid ${o[5].toFixed(1)}, ${o[6].toFixed(1)})`);
  M._pvfs_delete_sim(sim);
}

// 21. pvfs_delete_particles_masked deletes only masked materials and spares unmasked solids.
{
  const sim = newSim();
  M._pvfs_add_particles(sim, 100, 0, 300, 300, 360, 360);
  M._pvfs_add_particles(sim, 100, 1, 300, 300, 360, 360);
  const solidN = M._pvfs_add_solid_rect(sim, 3, 300, 300, 360, 360, 0.7, 1, 0);
  // Drain materials 0 and 1 across the entire region; material 3 must remain completely untouched.
  M._pvfs_delete_particles_masked(sim, 330, 330, 200, (1 << 0) | (1 << 1));
  const mats = Array.from(materials(sim));
  check(count(sim) === solidN && mats.every(m => m === 3), `delete_particles_masked removed fluids, kept all ${solidN} solids`);
  M._pvfs_delete_sim(sim);
}

// 22. pvfs_add_solid_rect_aligned packs abutting rects on one lattice with zero duplicates,
//     and pvfs_build_springs_mask welds cross-material bonds that snap on corrosion.
{
  const sim = M._pvfs_new_sim(4000, 6, 4000, 1024);
  M._pvfs_set_sim_size(sim, W, H, 0, 0, 1);
  for (let i = 0; i < 4; i++) M._pvfs_add_material(sim, 1, 2, .25, .25);
  M._pvfs_set_sim_gravity(sim, 0, 0.5);
  M._pvfs_set_parameters(sim, 6.0, .08, .15, 2.0, 1.0, 1.0, 1.2, 1.4);
  M._pvfs_set_material_physics(sim, 2, 1.2, 1.0, 0.9);
  M._pvfs_set_material_physics(sim, 3, 1.4, 1.0, 0.9);
  M._pvfs_set_material_springs(sim, 2, 0.4, 0.08, 0.2, 0.4, 0.0);
  M._pvfs_set_material_springs(sim, 3, 0.7, 0.04, 0.05, 0.25, 0.0);
  M._pvfs_set_reaction(sim, 1, 2, 0.15, 0.5, -1, 0, 0);

  const spacing = 0.65;
  const dx = spacing * kr(sim);
  const leftN = M._pvfs_add_solid_rect_aligned(sim, 2, 400, 300, 480, 360, spacing, 0, 0, 400, 300);
  const rightN = M._pvfs_add_solid_rect_aligned(sim, 3, 480, 300, 560, 360, spacing, 0, 0, 400, 300);
  const pos = positions(sim);
  const total = count(sim);
  let minPairDist = Infinity;
  for (let i = 0; i < total; i++) {
    for (let j = i + 1; j < total; j++) {
      const d = Math.hypot(pos[2 * i] - pos[2 * j], pos[2 * i + 1] - pos[2 * j + 1]);
      if (d < minPairDist) minPairDist = d;
    }
  }
  check(leftN > 0 && rightN > 0 && minPairDist > dx * 0.95, `aligned abutting rects have zero duplicate seam particles (min dist ${minPairDist.toFixed(2)} vs dx ${dx.toFixed(2)})`);

  const built = M._pvfs_build_springs_mask(sim, (1 << 2) | (1 << 3), spacing * 1.35);
  const mats = materials(sim);
  const idx = new Int32Array(M.HEAP32.buffer, M._pvfs_get_spring_indices(sim), M._pvfs_get_spring_count(sim) * 2);
  let crossBefore = 0;
  for (let s = 0; s < idx.length; s += 2) if (mats[idx[s]] !== mats[idx[s + 1]]) crossBefore++;
  check(built > 0 && crossBefore > 0, `build_springs_mask created ${crossBefore} cross-material seam springs (${built} total)`);

  // Corrode the softer side below its breakCharge (0.4): cross-material springs must sever.
  M._pvfs_set_particle_charges(sim, 480, 330, 30, 2, 0.2);
  step(sim, 2);
  const matsAfter = materials(sim);
  const idxAfter = new Int32Array(M.HEAP32.buffer, M._pvfs_get_spring_indices(sim), M._pvfs_get_spring_count(sim) * 2);
  let crossAfter = 0;
  for (let s = 0; s < idxAfter.length; s += 2) if (matsAfter[idxAfter[s]] !== matsAfter[idxAfter[s + 1]]) crossAfter++;
  check(crossAfter < crossBefore && allFinite(sim), `cross-material springs snapped when softer endpoint corroded (${crossBefore} -> ${crossAfter})`);
  M._pvfs_delete_sim(sim);
}

console.log(failures ? `\n${failures} failure(s)` : '\nall passed');
process.exit(failures ? 1 : 0);
