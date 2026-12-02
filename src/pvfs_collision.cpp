#include "pvfs_collision.h"

void pvfs_collide_particles_circle(pvfs::Simulation *sim, float centerX, float centerY, float radius) {
  if (!(radius > 0.0f) || !std::isfinite(radius))
    return;
  float radiusSq = radius * radius;
  pvfs::ParticleData &particles = sim->particles;
  int writeId = 1 - particles.readBufferId;
  std::vector<f32x2> &writePos = particles.positions[writeId];

  pvfs::forEachParticleNear(sim, writeId, centerX - radius, centerY - radius, centerX + radius, centerY + radius, [&](int head) {
    f32x2 pos = writePos[head];
    f32x2 diff = pos - (f32x2){centerX, centerY};
    f32x2 diffSq = diff * diff;
    float distSq = diffSq[0] + diffSq[1];

    if (distSq < radiusSq && distSq > 0.0f) {
      float dist = sqrtf(distSq);
      float overlap = (radius - dist) * 0.5f;
      f32x2 dir = diff / dist;
      writePos[head] += overlap * dir;
    }
  });
}

void pvfs_collide_particles_line(pvfs::Simulation *sim, float x0, float y0, float x1, float y1, float thickness) {
  if (!(thickness > 0.0f) || !std::isfinite(thickness))
    return;
  float minX = std::min(x0, x1) - thickness;
  float minY = std::min(y0, y1) - thickness;
  float maxX = std::max(x0, x1) + thickness;
  float maxY = std::max(y0, y1) + thickness;

  float thicknessSq = thickness * thickness;
  pvfs::ParticleData &particles = sim->particles;
  int writeId = 1 - particles.readBufferId;
  std::vector<f32x2> &writePos = particles.positions[writeId];

  float dx = x1 - x0;
  float dy = y1 - y0;
  float lenSq = dx * dx + dy * dy;
  float len = sqrtf(lenSq);

  if (len < __FLT_EPSILON__) {
    return;
  }

  float invLen = 1.0f / len;
  float unitX = dx * invLen;
  float unitY = dy * invLen;

  pvfs::forEachParticleNear(sim, writeId, minX, minY, maxX, maxY, [&](int head) {
    f32x2 pos = writePos[head];
    f32x2 diff = pos - (f32x2){x0, y0};
    float proj = diff[0] * unitX + diff[1] * unitY;
    float projClamp = std::max(0.0f, std::min(proj, len));
    f32x2 projPos = (f32x2){x0, y0} + projClamp * (f32x2){unitX, unitY};
    f32x2 normal = pos - projPos;
    float normalSq = normal[0] * normal[0] + normal[1] * normal[1];

    if (normalSq < thicknessSq && normalSq > 0.0f) {
      float dist = sqrtf(normalSq);
      float overlap = (thickness - dist) * 0.5f;
      f32x2 dir = normal / dist;
      writePos[head] += overlap * dir;
    }
  });
}

void pvfs_collide_particles_line_cap(pvfs::Simulation *sim, float capX, float capY, float unitX1, float unitY1, float unitX2, float unitY2, float thickness) {
  if (!(thickness > 0.0f) || !std::isfinite(thickness))
    return;
  float minX = capX - thickness;
  float minY = capY - thickness;
  float maxX = capX + thickness;
  float maxY = capY + thickness;

  pvfs::ParticleData &particles = sim->particles;
  int writeId = 1 - particles.readBufferId;
  std::vector<f32x2> &writePos = particles.positions[writeId];

  f32x2 cap = {capX, capY};
  f32x2 unit1 = {unitX1, unitY1};
  f32x2 unit2 = {unitX2, unitY2};

  pvfs::forEachParticleNear(sim, writeId, minX, minY, maxX, maxY, [&](int head) {
    f32x2 pos = writePos[head];
    f32x2 diff = pos - cap;

    f32x2 diff_x_unit1 = diff * unit1;
    if (diff_x_unit1[0] + diff_x_unit1[1] > 0)
      return;

    f32x2 diff_x_unit2 = diff * unit2;
    if (diff_x_unit2[0] + diff_x_unit2[1] > 0)
      return;

    f32x2 diffSq = diff * diff;
    float distSq = diffSq[0] + diffSq[1];

    if (distSq < thickness * thickness && distSq > 0.0f) {
      float dist = sqrtf(distSq);
      float overlap = thickness - dist;
      f32x2 dir = diff / dist;
      writePos[head] += overlap * dir;
    }
  });
}

void pvfs_collide_particles_line_no_cap(pvfs::Simulation *sim, float x1, float y1, float x2, float y2, float thickness) {
  if (!(thickness > 0.0f) || !std::isfinite(thickness))
    return;
  float minX = floorf(std::min(x1, x2) - thickness);
  float maxX = ceilf(std::max(x1, x2) + thickness);
  float minY = floorf(std::min(y1, y2) - thickness);
  float maxY = ceilf(std::max(y1, y2) + thickness);

  pvfs::ParticleData &particles = sim->particles;
  int writeId = 1 - particles.readBufferId;
  std::vector<f32x2> &writePos = particles.positions[writeId];

  float dx = x2 - x1;
  float dy = y2 - y1;
  float lenSq = dx * dx + dy * dy;
  float len = sqrtf(lenSq);

  if (len < __FLT_EPSILON__) {
    return;
  }

  float unitX = dx / len;
  float unitY = dy / len;
  float normalX = -unitY;
  float normalY = unitX;

  f32x2 origin = (f32x2){x1, y1};
  f32x2 unit = (f32x2){unitX, unitY};
  f32x2 normal = (f32x2){normalX, normalY};

  pvfs::forEachParticleNear(sim, writeId, minX, minY, maxX, maxY, [&](int head) {
    f32x2 pos = writePos[head];
    f32x2 diff = pos - origin;

    f32x2 diff_x_unit = diff * unit;
    f32x2 diff_x_normal = diff * normal;

    float proj = diff_x_unit[0] + diff_x_unit[1];
    float projNorm = diff_x_normal[0] + diff_x_normal[1];

    if (proj < 0 || proj > len || fabsf(projNorm) > thickness)
      return;

    if (projNorm < 0) {
      float overlap = thickness + projNorm;
      writePos[head] += overlap * -normal;
    } else {
      float overlap = thickness - projNorm;
      writePos[head] += overlap * normal;
    }
  });
}

void pvfs_collide_particles_rect(pvfs::Simulation *sim, float minX, float minY, float maxX, float maxY) {
  pvfs::ParticleData &particles = sim->particles;
  int writeId = 1 - particles.readBufferId;
  std::vector<f32x2> &writePos = particles.positions[writeId];

  pvfs::forEachParticleNear(sim, writeId, minX, minY, maxX, maxY, [&](int head) {
    f32x2 pos = writePos[head];

    float overlapNegX = pos[0] - minX;
    float overlapPosX = maxX - pos[0];
    float overlapNegY = pos[1] - minY;
    float overlapPosY = maxY - pos[1];

    if (overlapNegX > 0 && overlapPosX > 0 && overlapNegY > 0 && overlapPosY > 0) {
      float overlapX = std::min(overlapNegX, overlapPosX);
      float overlapY = std::min(overlapNegY, overlapPosY);

      if (overlapX < overlapY) {
        writePos[head][0] += overlapX * (overlapNegX < overlapPosX ? -1 : 1);
      } else {
        writePos[head][1] += overlapY * (overlapNegY < overlapPosY ? -1 : 1);
      }
    }
  });
}

void pvfs_collide_particles_rotated_rect(pvfs::Simulation *sim, float x, float y, float w, float h, float angle, float zoom) {
  float c = cosf(angle);
  float s = sinf(angle);

  float minX = x, maxX = x;
  float minY = y, maxY = y;

  for (int i = 1; i < 4; i++) {
    float dx = (i & 1) ? w : 0;
    float dy = (i & 2) ? h : 0;

    float rx = x + dx * c - dy * s;
    float ry = y + dx * s + dy * c;

    minX = std::min(minX, rx);
    maxX = std::max(maxX, rx);
    minY = std::min(minY, ry);
    maxY = std::max(maxY, ry);
  }

  x *= zoom;
  y *= zoom;
  w *= zoom;
  h *= zoom;

  minX *= zoom;
  maxX *= zoom;
  minY *= zoom;
  maxY *= zoom;

  pvfs::ParticleData &particles = sim->particles;
  int writeId = 1 - particles.readBufferId;
  std::vector<f32x2> &writePos = particles.positions[writeId];

  f32x2 dirX = (f32x2){c, s};
  f32x2 dirY = (f32x2){-s, c};

  pvfs::forEachParticleNear(sim, writeId, minX, minY, maxX, maxY, [&](int head) {
    f32x2 pos = writePos[head];

    float dx = pos[0] - x;
    float dy = pos[1] - y;

    float dotW = dx * c + dy * s;
    float dotH = dx * -s + dy * c;

    float overlapNegX = dotW;
    float overlapPosX = w - dotW;
    float overlapNegY = dotH;
    float overlapPosY = h - dotH;

    if (overlapNegX > 0 && overlapPosX > 0 && overlapNegY > 0 && overlapPosY > 0) {
      float overlapX = std::min(overlapNegX, overlapPosX);
      float overlapY = std::min(overlapNegY, overlapPosY);

      if (overlapX < overlapY) {
        f32x2 disp = overlapX * (overlapNegX < overlapPosX ? -1 : 1) * dirX;
        writePos[head] += disp;
      } else {
        f32x2 disp = overlapY * (overlapNegY < overlapPosY ? -1 : 1) * dirY;
        writePos[head] += disp;
      }
    }
  });
}

// ---- Moving colliders -------------------------------------------------------------------

namespace {

struct Surface {
  float dist; // signed distance to the surface, negative inside
  f32x2 normal; // outward unit normal at the closest surface point
};

inline float dot2(f32x2 a, f32x2 b) {
  f32x2 p = a * b;
  return p[0] + p[1];
}

inline f32x2 perp2(f32x2 a) {
  return (f32x2){-a[1], a[0]};
}

// Runs the moving-collider core over the write buffer within the box. `surface(p, i)`
// describes the shape at particle i's position p; `centre` is the point omega rotates about.
template <typename Fn>
int collideMoving(pvfs::Simulation *sim, float minX, float minY, float maxX, float maxY, f32x2 centre, f32x2 vel, float omega, float grip, float *out, Fn surface) {
  pvfs::ParticleData &particles = sim->particles;
  int writeId = 1 - particles.readBufferId;
  std::vector<f32x2> &writePos = particles.positions[writeId];
  std::vector<f32x2> &velocities = particles.velocities;

  grip = std::max(0.0f, grip);
  float contactWeight = 0.0f;
  int penetrating = 0;
  f32x2 pushSum = {0, 0};
  f32x2 velSum = {0, 0};

  pvfs::forEachParticleNear(sim, writeId, minX - grip, minY - grip, maxX + grip, maxY + grip, [&](int i) {
    f32x2 p = writePos[i];
    Surface s = surface(p, i);
    if (s.dist >= grip)
      return;

    float weight;
    if (s.dist < 0.0f) {
      f32x2 push = -s.dist * s.normal;
      p += push;
      pushSum += push;
      penetrating++;
      weight = 1.0f;
    } else {
      weight = grip > 0.0f ? 1.0f - s.dist / grip : 0.0f;
    }

    if (weight > 0.0f) {
      // No-slip: move the particle's tangential velocity toward the surface's, weighted by
      // contact. Applied as a position delta since velocity is derived from positions.
      f32x2 relative = vel + omega * perp2(p - centre) - velocities[i];
      f32x2 tangential = relative - dot2(relative, s.normal) * s.normal;
      p += weight * tangential;
      contactWeight += weight;
      velSum += weight * velocities[i];
    }

    writePos[i] = p;
  });

  if (out) {
    out[0] = contactWeight;
    out[1] = pushSum[0];
    out[2] = pushSum[1];
    f32x2 meanVel = contactWeight > 0.0f ? velSum / contactWeight : (f32x2){0, 0};
    out[3] = meanVel[0];
    out[4] = meanVel[1];
    out[5] = penetrating;
  }
  return penetrating;
}

} // namespace

int pvfs_collide_line_moving(pvfs::Simulation *sim, float x0, float y0, float x1, float y1, float thickness, float vx, float vy, float omega, float grip, float *out) {
  f32x2 a = {x0, y0}, b = {x1, y1};
  f32x2 ab = b - a;
  float lenSq = dot2(ab, ab);
  if (lenSq < __FLT_EPSILON__)
    return pvfs_collide_circle_moving(sim, x0, y0, thickness, vx, vy, omega, grip, out);

  f32x2 unit = ab / sqrtf(lenSq);
  f32x2 lineNormal = perp2(unit);
  f32x2 centre = 0.5f * (a + b);
  float minX = std::min(x0, x1) - thickness, maxX = std::max(x0, x1) + thickness;
  float minY = std::min(y0, y1) - thickness, maxY = std::max(y0, y1) + thickness;

  float len = sqrtf(lenSq);
  const std::vector<f32x2> &readPos = sim->particles.positions[sim->particles.readBufferId];

  return collideMoving(sim, minX, minY, maxX, maxY, centre, (f32x2){vx, vy}, omega, grip, out, [&](f32x2 p, int i) {
    float t = std::max(0.0f, std::min(dot2(p - a, unit), len));
    f32x2 closest = a + t * unit;
    f32x2 d = p - closest;
    float distSq = dot2(d, d);
    if (distSq > __FLT_EPSILON__) {
      float dist = sqrtf(distSq);
      return Surface{dist - thickness, d / dist};
    }
    // Exactly on the axis: leave through the side the particle came from.
    float side = dot2(readPos[i] - closest, lineNormal);
    return Surface{-thickness, side < 0.0f ? -lineNormal : lineNormal};
  });
}

int pvfs_collide_circle_moving(pvfs::Simulation *sim, float cx, float cy, float radius, float vx, float vy, float omega, float grip, float *out) {
  f32x2 centre = {cx, cy};
  return collideMoving(sim, cx - radius, cy - radius, cx + radius, cy + radius, centre, (f32x2){vx, vy}, omega, grip, out, [&](f32x2 p, int) {
    f32x2 d = p - centre;
    float distSq = dot2(d, d);
    if (distSq > __FLT_EPSILON__) {
      float dist = sqrtf(distSq);
      return Surface{dist - radius, d / dist};
    }
    return Surface{-radius, (f32x2){0, -1}};
  });
}

// Signed distance and normal for a box centred at the origin in its local frame.
inline Surface boxSurface(f32x2 local, f32x2 half) {
  f32x2 q = __builtin_elementwise_abs(local) - half; // per-axis distance outside (+) or inside (-)
  if (q[0] < 0.0f && q[1] < 0.0f) {
    // Inside: exit through the nearest face.
    if (q[0] > q[1])
      return Surface{q[0], (f32x2){local[0] < 0.0f ? -1.0f : 1.0f, 0.0f}};
    return Surface{q[1], (f32x2){0.0f, local[1] < 0.0f ? -1.0f : 1.0f}};
  }
  f32x2 outside = q > (f32x2){0, 0} ? q : (f32x2){0, 0};
  float dist = sqrtf(dot2(outside, outside));
  f32x2 sign = {local[0] < 0.0f ? -1.0f : 1.0f, local[1] < 0.0f ? -1.0f : 1.0f};
  f32x2 normal = dist > __FLT_EPSILON__ ? sign * outside / dist : sign * (q[0] > q[1] ? (f32x2){1, 0} : (f32x2){0, 1});
  return Surface{dist, normal};
}

int pvfs_collide_rect_moving(pvfs::Simulation *sim, float minX, float minY, float maxX, float maxY, float vx, float vy, float grip, float *out) {
  f32x2 lo = {minX, minY}, hi = {maxX, maxY};
  f32x2 centre = 0.5f * (lo + hi);
  f32x2 half = 0.5f * (hi - lo);
  return collideMoving(sim, minX, minY, maxX, maxY, centre, (f32x2){vx, vy}, 0.0f, grip, out, [&](f32x2 p, int) {
    return boxSurface(p - centre, half);
  });
}

int pvfs_collide_box_moving(pvfs::Simulation *sim, float cx, float cy, float halfW, float halfH, float angle, float vx, float vy, float omega, float grip, float *out) {
  f32x2 centre = {cx, cy};
  f32x2 half = {halfW, halfH};
  float c = cosf(angle), s = sinf(angle);
  f32x2 axisX = {c, s}, axisY = {-s, c};
  float extentX = fabsf(halfW * c) + fabsf(halfH * s);
  float extentY = fabsf(halfW * s) + fabsf(halfH * c);
  return collideMoving(sim, cx - extentX, cy - extentY, cx + extentX, cy + extentY, centre, (f32x2){vx, vy}, omega, grip, out, [&](f32x2 p, int) {
    f32x2 d = p - centre;
    f32x2 local = {dot2(d, axisX), dot2(d, axisY)};
    Surface s = boxSurface(local, half);
    s.normal = s.normal[0] * axisX + s.normal[1] * axisY;
    return s;
  });
}
