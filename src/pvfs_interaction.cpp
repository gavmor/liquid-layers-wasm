#include "pvfs_interaction.h"

static inline bool insideCircle(f32x2 pos, f32x2 center, float radiusSq) {
  f32x2 diff = pos - center;
  diff *= diff;
  return diff[0] + diff[1] < radiusSq;
}

void pvfs_delete_particles(pvfs::Simulation *sim, float centerX, float centerY, float radius) {
  sim->hashedBufferId = -1;
  pvfs::ParticleData &particles = sim->particles;
  std::vector<f32x2> &currPositions = particles.positions[particles.readBufferId];
  f32x2 center = {centerX, centerY};
  float radiusSq = radius * radius;

  sim->compactParticles([&](int i) { return !insideCircle(currPositions[i], center, radiusSq); });
}

void pvfs_delete_particles_of_material(pvfs::Simulation *sim, float centerX, float centerY, float radius, int materialId) {
  sim->hashedBufferId = -1;
  pvfs::ParticleData &particles = sim->particles;
  std::vector<f32x2> &currPositions = particles.positions[particles.readBufferId];
  std::vector<uint8_t> &materialIds = particles.materialIds;
  f32x2 center = {centerX, centerY};
  float radiusSq = radius * radius;

  sim->compactParticles([&](int i) { return materialIds[i] != materialId || !insideCircle(currPositions[i], center, radiusSq); });
}

void pvfs_delete_particles_masked(pvfs::Simulation *sim, float centerX, float centerY, float radius, uint32_t materialMask) {
  if (materialMask == 0U || !(radius > 0.0f) || !std::isfinite(radius))
    return;
  sim->hashedBufferId = -1;
  pvfs::ParticleData &particles = sim->particles;
  std::vector<f32x2> &currPositions = particles.positions[particles.readBufferId];
  std::vector<uint8_t> &materialIds = particles.materialIds;
  f32x2 center = {centerX, centerY};
  float radiusSq = radius * radius;

  sim->compactParticles([&](int i) {
    uint8_t mid = materialIds[i];
    bool matches = mid < pvfs::kMaxMaterials && (((materialMask >> mid) & 1U) != 0U);
    return !matches || !insideCircle(currPositions[i], center, radiusSq);
  });
}

void pvfs_drag_particles(pvfs::Simulation *sim, float centerX, float centerY, float radius, float velX, float velY) {
  float radiusSq = radius * radius;

  pvfs::ParticleData &particles = sim->particles;

  std::vector<f32x2> &currPositions = particles.positions[particles.readBufferId];
  std::vector<f32x2> &velocities = particles.velocities;

  f32x2 center = {centerX, centerY};
  f32x2 vel = {velX, velY};

  pvfs::forEachParticleNear(sim, particles.readBufferId, centerX - radius, centerY - radius, centerX + radius, centerY + radius, [&](int i) {
    if (insideCircle(currPositions[i], center, radiusSq))
      velocities[i] = vel;
  });
}

void pvfs_attract_particles(pvfs::Simulation *sim, float centerX, float centerY, float radius, float strength) {
  if (!(radius > 0.0f) || !std::isfinite(radius) || !std::isfinite(strength))
    return;
  float radiusSq = radius * radius;
  float forceMul = 0.05f * sim->kernelRadius / radius;

  pvfs::ParticleData &particles = sim->particles;

  std::vector<f32x2> &currPositions = particles.positions[particles.readBufferId];
  std::vector<f32x2> &velocities = particles.velocities;

  f32x2 center = {centerX, centerY};

  pvfs::forEachParticleNear(sim, particles.readBufferId, centerX - radius, centerY - radius, centerX + radius, centerY + radius, [&](int i) {
    f32x2 diff = currPositions[i] - center;
    f32x2 diffSq = diff * diff;
    float distSq = diffSq[0] + diffSq[1];

    if (distSq < radiusSq && distSq > 0.0f) {
      float dist = sqrtf(distSq);
      float force = strength * (radius - dist) * forceMul;
      velocities[i] -= force * (diff / dist);
    }
  });
}

void pvfs_rotate_sim(pvfs::Simulation *sim, float angle) {
  sim->hashedBufferId = -1;

  float cosAngle = cosf(angle);
  float sinAngle = sinf(angle);

  float centerX = sim->width / 2;
  float centerY = sim->height / 2;

  pvfs::ParticleData &particles = sim->particles;

  std::vector<f32x2> &currPositions = particles.positions[particles.readBufferId];

  for (int i = 0; i < currPositions.size(); i++) {
    f32x2 pos = currPositions[i];
    f32x2 diff = pos - (f32x2){centerX, centerY};

    f32x2 newPos = {centerX + diff[0] * cosAngle - diff[1] * sinAngle, centerY + diff[0] * sinAngle + diff[1] * cosAngle};
    currPositions[i] = newPos;
  }
}

void pvfs_vortex_sim(pvfs::Simulation *sim, float centerX, float centerY, float radius, float strength) {
  if (!(radius > 0.0f) || !std::isfinite(radius) || !std::isfinite(strength))
    return;
  float radiusSq = radius * radius;
  float forceMul = 0.05f * sim->kernelRadius / radius;

  pvfs::ParticleData &particles = sim->particles;

  std::vector<f32x2> &currPositions = particles.positions[particles.readBufferId];
  std::vector<f32x2> &velocities = particles.velocities;

  f32x2 center = {centerX, centerY};

  pvfs::forEachParticleNear(sim, particles.readBufferId, centerX - radius, centerY - radius, centerX + radius, centerY + radius, [&](int i) {
    f32x2 diff = currPositions[i] - center;
    f32x2 diffSq = diff * diff;
    float distSq = diffSq[0] + diffSq[1];

    if (distSq < radiusSq && distSq > 0.0f) {
      float dist = sqrtf(distSq);
      float force = strength * (radius - dist) * forceMul;
      velocities[i] += force * ((f32x2){-diff[1], diff[0]} / dist);
    }
  });
}

void pvfs_lock_particles_of_material(pvfs::Simulation *sim, float centerX, float centerY, float radius, int materialId) {
  pvfs::ParticleData &particles = sim->particles;
  std::vector<f32x2> &readPos = particles.positions[particles.readBufferId];
  f32x2 center = {centerX, centerY};
  float radiusSq = radius * radius;

  pvfs::forEachParticleNear(sim, particles.readBufferId, centerX - radius, centerY - radius, centerX + radius, centerY + radius, [&](int i) {
    if (materialId >= 0 && particles.materialIds[i] != materialId)
      return;
    if (insideCircle(readPos[i], center, radiusSq) && !particles.isLocked(i)) {
      particles.setLocked(i, true);
      particles.lockedPositions[i] = readPos[i];
    }
  });
}

void pvfs_unlock_particles_of_material(pvfs::Simulation *sim, float centerX, float centerY, float radius, int materialId) {
  pvfs::ParticleData &particles = sim->particles;
  std::vector<f32x2> &readPos = particles.positions[particles.readBufferId];
  f32x2 center = {centerX, centerY};
  float radiusSq = radius * radius;

  pvfs::forEachParticleNear(sim, particles.readBufferId, centerX - radius, centerY - radius, centerX + radius, centerY + radius, [&](int i) {
    if (materialId >= 0 && particles.materialIds[i] != materialId)
      return;
    if (insideCircle(readPos[i], center, radiusSq))
      particles.setLocked(i, false);
  });
}

void pvfs_lock_particles(pvfs::Simulation *sim, float centerX, float centerY, float radius) {
  pvfs_lock_particles_of_material(sim, centerX, centerY, radius, -1);
}

void pvfs_unlock_particles(pvfs::Simulation *sim, float centerX, float centerY, float radius) {
  pvfs_unlock_particles_of_material(sim, centerX, centerY, radius, -1);
}

void pvfs_set_particle_charges(pvfs::Simulation *sim, float centerX, float centerY, float radius, int materialId, float charge) {
  if (!(radius > 0.0f) || !std::isfinite(radius) || !std::isfinite(charge))
    return;
  charge = std::clamp(charge, 0.0f, 1.0f);
  pvfs::ParticleData &particles = sim->particles;
  std::vector<f32x2> &readPos = particles.positions[particles.readBufferId];
  f32x2 center = {centerX, centerY};
  float radiusSq = radius * radius;

  pvfs::forEachParticleNear(sim, particles.readBufferId, centerX - radius, centerY - radius, centerX + radius, centerY + radius, [&](int i) {
    if (materialId >= 0 && particles.materialIds[i] != materialId)
      return;
    if (insideCircle(readPos[i], center, radiusSq))
      particles.charges[i] = charge;
  });
}
