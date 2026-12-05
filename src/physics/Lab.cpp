#include "physics/Lab.h"
#include <cmath>
#include <algorithm>

namespace qx::phys {

static constexpr float kRopeRadius = 0.04f;
static constexpr int   kIterations = 16;
static constexpr float kMargin = 0.02f;

void StandAnchor(const LabObject& s, float& x, float& y) { x = s.x + s.arm; y = std::max(0.5f, s.height); }

void StandColliders(const LabObject& s, std::vector<Capsule>& out) {
    float ax, ay; StandAnchor(s, ax, ay);
    out.push_back({ s.x, 0.16f, s.x, ay, 0.07f, s.id });                       // pole
    if (s.arm > 0.15f) out.push_back({ s.x, ay, ax - 0.1f, ay, 0.06f, s.id }); // arm (stops short of the hook)
    out.push_back({ s.x - 0.57f, 0.08f, s.x + 0.57f, 0.08f, 0.08f, s.id });    // base
}

void ShapePolygon(const LabObject& o, std::vector<float>& xs, std::vector<float>& ys) {
    const float w = std::max(0.05f, o.width) * 0.5f, h = std::max(0.05f, o.sheight) * 0.5f;
    std::vector<std::pair<float, float>> local;
    if (o.shape == LabShape::Triangle) local = { { -w, -h }, { w, -h }, { -w + std::clamp(o.apex, 0.0f, 1.0f) * 2 * w, h } };
    else local = { { -w, -h }, { w, -h }, { w, h }, { -w, h } };
    const float a = o.angle * 3.14159265f / 180.0f, c = std::cos(a), s = std::sin(a);
    xs.clear(); ys.clear();
    for (auto& [lx, ly] : local) { xs.push_back(o.x + lx * c - ly * s); ys.push_back(o.y + lx * s + ly * c); }
}

// signed distance from a point to a convex CCW polygon (negative inside) + outward normal
static float PolySignedDistance(const std::vector<float>& xs, const std::vector<float>& ys, float px, float py, float& nx, float& ny) {
    const size_t n = xs.size();
    float maxEdge = -1e30f; float enx = 0, eny = 1;
    bool inside = true;
    float best = 1e30f, bnx = 0, bny = 1;
    for (size_t i = 0; i < n; i++) {
        size_t j = (i + 1) % n;
        float ex = xs[j] - xs[i], ey = ys[j] - ys[i], len = std::sqrt(ex * ex + ey * ey);
        if (len < 1e-7f) continue;
        float ox = ey / len, oy = -ex / len;                       // outward normal for CCW winding
        float dist = (px - xs[i]) * ox + (py - ys[i]) * oy;
        if (dist > 0) inside = false;
        if (dist > maxEdge) { maxEdge = dist; enx = ox; eny = oy; }
        float t = std::clamp(((px - xs[i]) * ex + (py - ys[i]) * ey) / (len * len), 0.0f, 1.0f);
        float cx = xs[i] + ex * t, cy = ys[i] + ey * t, dx = px - cx, dy = py - cy, d = std::sqrt(dx * dx + dy * dy);
        if (d < best) { best = d; if (d > 1e-7f) { bnx = dx / d; bny = dy / d; } else { bnx = ox; bny = oy; } }
    }
    if (inside) { nx = enx; ny = eny; return maxEdge; }
    nx = bnx; ny = bny; return best;
}

bool PointInShape(const LabObject& o, float x, float y, float inflate) {
    std::vector<float> xs, ys; ShapePolygon(o, xs, ys);
    float nx, ny;
    return PolySignedDistance(xs, ys, x, y, nx, ny) <= inflate;
}

void RopeEndpoint(const PhysicsLab& lab, const LabObject& r, bool endB, float& x, float& y) {
    int att = endB ? r.attachB : r.attachA;
    x = endB ? r.bx : r.ax; y = endB ? r.by : r.ay;
    if (const LabObject* o = att ? lab.Find(att) : nullptr) {
        if (o->kind == LabKind::Stand) StandAnchor(*o, x, y);
        else if (o->kind == LabKind::Ball) { x = o->x; y = o->y; }
    }
}

float PointSegmentDistance(float px, float py, float ax, float ay, float bx, float by) {
    float dx = bx - ax, dy = by - ay, l2 = dx * dx + dy * dy;
    float t = l2 > 1e-9f ? std::clamp(((px - ax) * dx + (py - ay) * dy) / l2, 0.0f, 1.0f) : 0.0f;
    return std::hypot(px - (ax + dx * t), py - (ay + dy * t));
}

static void ClosestOnSegment(float px, float py, const Capsule& c, float& cx, float& cy) {
    float dx = c.bx - c.ax, dy = c.by - c.ay, l2 = dx * dx + dy * dy;
    float t = l2 > 1e-9f ? std::clamp(((px - c.ax) * dx + (py - c.ay) * dy) / l2, 0.0f, 1.0f) : 0.0f;
    cx = c.ax + dx * t; cy = c.ay + dy * t;
}

// ------------------------------------------------------------------------------------------------
void LabSim::Build(const PhysicsLab& lab) {
    Clear();
    auto addParticle = [&](float x, float y, float mass, bool pinned, int owner) {
        Particle q; q.x = q.px = x; q.y = q.py = y; q.mass = mass; q.invMass = pinned || mass <= 0 ? 0.0f : 1.0f / mass; q.owner = owner;
        p.push_back(q);
        return (int)p.size() - 1;
    };
    // balls first so ropes can share their particle
    for (auto& o : lab.objects) {
        if (o.kind != LabKind::Ball) continue;
        int i = addParticle(o.x, std::max(o.y, o.radius), o.mass, false, o.id);
        Particle& q = p[i];
        q.radius = o.radius; q.ball = true; q.collide = lab.collisions && o.solid;
        q.bounce = std::clamp(o.bounce, 0.0f, 1.0f); q.friction = std::clamp(o.friction, 0.0f, 1.0f);
        q.invInertia = 1.0f / (0.4f * o.mass * o.radius * o.radius);       // solid sphere
        q.vx = o.vx; q.vy = o.vy;
        ballIndex[o.id] = i;
    }
    for (auto& o : lab.objects) {
        if (!lab.collisions || !o.solid) continue;
        if (o.kind == LabKind::Stand) StandColliders(o, statics);
        if (o.kind == LabKind::Shape) { Poly pg; ShapePolygon(o, pg.x, pg.y); pg.owner = o.id; polys.push_back(std::move(pg)); }
    }

    std::unordered_map<int, int> anchorIndex;   // stand id -> pinned particle
    for (auto& o : lab.objects) {
        if (o.kind != LabKind::Rope) continue;
        const int n = std::clamp(o.segments, 2, 64);
        float ax, ay, bx, by;
        RopeEndpoint(lab, o, false, ax, ay);
        RopeEndpoint(lab, o, true, bx, by);
        const float nodeMass = std::max(0.001f, o.density * o.length / n);
        // a ball hanging on a non-stretch rope starts within the rope's reach
        if (!o.elastic) {
            const LabObject* ta = o.attachA ? lab.Find(o.attachA) : nullptr;
            const LabObject* tb = o.attachB ? lab.Find(o.attachB) : nullptr;
            auto pull = [&](const LabObject* ball, float fx, float fy, float& bx2, float& by2) {
                if (!ball || ball->kind != LabKind::Ball) return;
                float dx = bx2 - fx, dy = by2 - fy, d = std::hypot(dx, dy);
                if (d <= o.length || d < 1e-6f) return;
                Particle& q = p[ballIndex[ball->id]];
                q.x = q.px = fx + dx / d * o.length; q.y = q.py = fy + dy / d * o.length;
                bx2 = q.x; by2 = q.y;
            };
            if (tb && (!ta || ta->kind == LabKind::Stand)) pull(tb, ax, ay, bx, by);
            else if (ta && (!tb || tb->kind == LabKind::Stand)) pull(ta, bx, by, ax, ay);
        }
        auto endParticle = [&](int att, float x, float y) -> int {
            const LabObject* t = att ? lab.Find(att) : nullptr;
            if (t && t->kind == LabKind::Ball) return ballIndex[t->id];
            if (t && t->kind == LabKind::Stand) {
                auto it = anchorIndex.find(t->id);
                if (it != anchorIndex.end()) return it->second;
                int i = addParticle(x, y, 0, true, t->id);
                anchorIndex[t->id] = i;
                return i;
            }
            int i = addParticle(x, y, nodeMass * 0.5f, false, o.id);
            p[i].radius = kRopeRadius; p[i].collide = lab.collisions && o.solid; p[i].friction = 0.5f; p[i].bounce = 0.05f;
            return i;
        };
        std::vector<int> idx;
        idx.push_back(endParticle(o.attachA, ax, ay));
        for (int k = 1; k < n; k++) {
            float t = (float)k / n;
            int i = addParticle(ax + (bx - ax) * t, ay + (by - ay) * t, nodeMass, false, o.id);
            p[i].radius = kRopeRadius; p[i].collide = lab.collisions && o.solid; p[i].friction = 0.5f; p[i].bounce = 0.05f;
            idx.push_back(i);
        }
        idx.push_back(endParticle(o.attachB, bx, by));
        for (int i : idx) if (!p[i].ball && p[i].invMass > 0) { if (o.attachA) ropeOwnerOf[i].insert(o.attachA); if (o.attachB) ropeOwnerOf[i].insert(o.attachB); }
        const float rest = std::max(0.02f, o.length) / n;
        for (int k = 0; k < n; k++) {
            Segment s; s.a = idx[k]; s.b = idx[k + 1]; s.rest = rest; s.elastic = o.elastic; s.k = std::max(1.0f, o.stiffness) * n; s.owner = o.id;
            seg.push_back(s);
        }
        ropeIndex[o.id] = idx;
    }
    built_ = true;
}

// Current contact normal (pointing from b / the static surface toward a) and penetration depth (> 0 = overlapping)
bool LabSim::Normal(const Contact& c, float& nx, float& ny, float& depth) const {
    const Particle& a = p[c.a];
    const float ra = a.radius > 0 ? a.radius : kRopeRadius;
    if (c.b < 0 && c.poly >= 0) { float d = PolySignedDistance(polys[c.poly].x, polys[c.poly].y, a.x, a.y, nx, ny); depth = ra - d; return true; }
    if (c.b < 0 && c.cap < 0) { nx = 0; ny = 1; depth = ra - a.y; return true; }
    float bx, by, rb;
    if (c.b < 0) { const Capsule& cp = statics[c.cap]; ClosestOnSegment(a.x, a.y, cp, bx, by); rb = cp.r; }
    else { const Particle& b = p[c.b]; bx = b.x; by = b.y; rb = b.radius > 0 ? b.radius : kRopeRadius; }
    float dx = a.x - bx, dy = a.y - by, d = std::sqrt(dx * dx + dy * dy);
    if (d < 1e-7f) return false;
    nx = dx / d; ny = dy / d; depth = ra + rb - d;
    return true;
}

void LabSim::Step(const PhysicsLab& lab) {
    const float h = kStep;
    const float g = lab.gravity;
    const float keep = std::clamp(1.0f - lab.airDrag * h, 0.0f, 1.0f);

    // 1. predict
    for (auto& q : p) {
        if (q.invMass == 0) { q.px = q.x; q.py = q.y; q.vx = q.vy = 0; continue; }
        q.vx *= keep; q.vy *= keep; q.omega *= keep;
        q.vy -= g * h;
        q.px = q.x; q.py = q.y;
        q.x += q.vx * h; q.y += q.vy * h;
        q.angle += q.omega * h;
    }

    // 2. find contacts (with a small margin so resting contacts persist)
    contacts_.clear();
    for (int i = 0; i < (int)p.size(); i++) {
        const Particle& a = p[i];
        if (a.invMass == 0 || !a.collide) continue;
        const float ra = a.radius > 0 ? a.radius : kRopeRadius;
        if (a.y - ra < kMargin) contacts_.push_back({ i, -1, -1, -1, a.vy, 0 });
        for (int k = 0; k < (int)polys.size(); k++) {
            float nx, ny, d = PolySignedDistance(polys[k].x, polys[k].y, a.x, a.y, nx, ny);
            if (d - ra < kMargin) contacts_.push_back({ i, -1, -1, k, a.vx * nx + a.vy * ny, 0 });
        }
        auto tied = ropeOwnerOf.find(i);
        for (int c = 0; c < (int)statics.size(); c++) {
            if (tied != ropeOwnerOf.end() && tied->second.count(statics[c].owner)) continue;
            float cx, cy; ClosestOnSegment(a.x, a.y, statics[c], cx, cy);
            float dx = a.x - cx, dy = a.y - cy, d = std::sqrt(dx * dx + dy * dy);
            if (d - ra - statics[c].r < kMargin && d > 1e-7f) contacts_.push_back({ i, -1, c, -1, (a.vx * dx + a.vy * dy) / d, 0 });
        }
        for (int j = i + 1; j < (int)p.size(); j++) {
            const Particle& b = p[j];
            if (!b.collide || (!a.ball && !b.ball)) continue;                        // ropes don't collide with ropes
            if (!a.ball && tied != ropeOwnerOf.end() && tied->second.count(b.owner)) continue;
            auto tb = ropeOwnerOf.find(j);
            if (!b.ball && tb != ropeOwnerOf.end() && tb->second.count(a.owner)) continue;
            const float rb = b.radius > 0 ? b.radius : kRopeRadius;
            float dx = a.x - b.x, dy = a.y - b.y, d = std::sqrt(dx * dx + dy * dy);
            if (d - ra - rb < kMargin && d > 1e-7f) contacts_.push_back({ i, j, -1, -1, ((a.vx - b.vx) * dx + (a.vy - b.vy) * dy) / d, 0 });
        }
    }

    // 3. solve positions: ropes (hard + XPBD elastic) and non-penetration
    std::vector<float> lambda(seg.size(), 0.0f);
    const float h2 = h * h;
    float grabLambda = 0;
    for (int it = 0; it < kIterations; it++) {
        for (size_t si = 0; si < seg.size(); si++) {
            Segment& s = seg[si];
            Particle& a = p[s.a]; Particle& b = p[s.b];
            float dx = b.x - a.x, dy = b.y - a.y, d = std::sqrt(dx * dx + dy * dy);
            if (d <= s.rest || d < 1e-6f) continue;          // ropes go slack, they never push
            float w = a.invMass + b.invMass;
            if (w <= 0) continue;
            float nx = dx / d, ny = dy / d;
            float dl;
            if (s.elastic) {
                float alpha = 1.0f / (s.k * h2);
                dl = (-(d - s.rest) - alpha * lambda[si]) / (w + alpha);
                lambda[si] += dl;
            } else dl = -(d - s.rest) / w;
            a.x -= nx * dl * a.invMass; a.y -= ny * dl * a.invMass;
            b.x += nx * dl * b.invMass; b.y += ny * dl * b.invMass;
        }
        if (grab >= 0 && grab < (int)p.size() && p[grab].invMass > 0) {   // mouse spring (XPBD, k = 400 N/kg)
            Particle& q = p[grab];
            float dx = q.x - grabX, dy = q.y - grabY, d = std::sqrt(dx * dx + dy * dy);
            if (d > 1e-6f) {
                float alpha = 1.0f / (400.0f * q.mass * h2);
                float dl = (-d - alpha * grabLambda) / (q.invMass + alpha);
                grabLambda += dl;
                q.x += dx / d * dl * q.invMass; q.y += dy / d * dl * q.invMass;
            }
        }
        for (auto& c : contacts_) {
            float nx, ny, depth;
            if (!Normal(c, nx, ny, depth) || depth <= 0) continue;
            Particle& a = p[c.a];
            if (c.b < 0) { a.x += nx * depth; a.y += ny * depth; c.push += depth; continue; }
            Particle& b = p[c.b];
            float w = a.invMass + b.invMass;
            if (w <= 0) continue;
            a.x += nx * depth * a.invMass / w; a.y += ny * depth * a.invMass / w;
            b.x -= nx * depth * b.invMass / w; b.y -= ny * depth * b.invMass / w;
            c.push += depth;
        }
    }

    // 4. velocities from positions
    for (auto& q : p) {
        if (q.invMass == 0) continue;
        q.vx = (q.x - q.px) / h; q.vy = (q.y - q.py) / h;
    }

    if (grab >= 0 && grab < (int)p.size() && p[grab].invMass > 0) {   // critically-damped feel: follow the hand's speed
        Particle& q = p[grab];
        float k = 1.0f - std::exp(-14.0f * h);
        q.vx += (grabVX - q.vx) * k; q.vy += (grabVY - q.vy) * k; q.omega *= 1.0f - k;
    }

    // 5. velocity pass: restitution + Coulomb friction (with spin for balls)
    for (auto& c : contacts_) {
        float nx, ny, depth;
        if (!Normal(c, nx, ny, depth) || depth < -2 * kMargin) continue;
        Particle& a = p[c.a];
        Particle* b = c.b >= 0 ? &p[c.b] : nullptr;
        const float ra = a.radius > 0 ? a.radius : kRopeRadius;
        const float rb = b ? (b->radius > 0 ? b->radius : kRopeRadius) : 0.0f;
        const float wa = a.invMass, wb = b ? b->invMass : 0.0f;
        const float ia = a.invInertia, ib = b ? b->invInertia : 0.0f;
        if (wa + wb <= 0) continue;
        // contact-point velocities (omega x r, r = -n*ra for a and +n*rb for b)
        auto relVel = [&](float& vx, float& vy) {
            float vax = a.vx + a.omega * ny * ra, vay = a.vy - a.omega * nx * ra;
            float vbx = 0, vby = 0;
            if (b) { vbx = b->vx - b->omega * ny * rb; vby = b->vy + b->omega * nx * rb; }
            vx = vax - vbx; vy = vay - vby;
        };
        float vx, vy; relVel(vx, vy);
        float vn = vx * nx + vy * ny;
        float e = b ? (a.ball && b->ball ? 0.5f * (a.bounce + b->bounce) : 0.1f) : a.bounce;
        if (-c.vnPre <= 2.0f * g * h * 4.0f) e = 0;           // resting contact: no micro-bounces
        float target = c.vnPre < 0 ? -e * c.vnPre : 0.0f;
        float dvn = target - vn;
        if (c.vnPre >= 0 && dvn < 0) dvn = 0;                   // never pull touching bodies together
        if (dvn < 0) dvn = std::max(dvn, -c.push / h);          // only remove separation that our own push-out created
        float jn = dvn / (wa + wb);
        a.vx += nx * jn * wa; a.vy += ny * jn * wa;
        if (b) { b->vx -= nx * jn * wb; b->vy -= ny * jn * wb; }
        // friction
        float jnTotal = std::max(0.0f, jn + (c.push / h) / (wa + wb));
        relVel(vx, vy);
        float tx = -ny, ty = nx;
        float vt = vx * tx + vy * ty;
        float rta = -ra, rtb = rb;                               // r x t for each body
        float kt = wa + wb + rta * rta * ia + rtb * rtb * ib;
        if (kt <= 0) continue;
        float mu = b ? 0.5f * (a.friction + b->friction) : a.friction;
        float jt = std::clamp(-vt / kt, -mu * jnTotal, mu * jnTotal);
        a.vx += tx * jt * wa; a.vy += ty * jt * wa; a.omega += rta * jt * ia;
        if (b) { b->vx -= tx * jt * wb; b->vy -= ty * jt * wb; b->omega -= rtb * jt * ib; }
        if (a.ball && !b) a.omega *= 1.0f - h * (0.01f + 0.04f * a.friction);  // small rolling resistance so balls eventually stop
    }
    time += h;
}

void LabSim::Advance(float dt, const PhysicsLab& lab) {
    if (!built_) return;
    acc_ += std::min(dt, 0.1f);
    int guard = 0;
    while (acc_ >= kStep && guard++ < 400) { Step(lab); acc_ -= kStep; }
}

void LabSim::Velocity(int i, float& vx, float& vy) const {
    if (i < 0 || i >= (int)p.size()) { vx = vy = 0; return; }
    vx = p[i].vx; vy = p[i].vy;
}

Energy LabSim::EnergyOf(int id, float g) const {
    Energy e;
    auto particleEnergy = [&](int i) {
        const Particle& q = p[i];
        if (q.invMass == 0) return;
        e.ke += 0.5 * q.mass * ((double)q.vx * q.vx + (double)q.vy * q.vy);
        if (q.invInertia > 0) e.ke += 0.5 * (1.0 / q.invInertia) * (double)q.omega * q.omega;   // spin
        e.gpe += q.mass * g * q.y;
    };
    if (auto b = ballIndex.find(id); b != ballIndex.end()) particleEnergy(b->second);
    if (auto r = ropeIndex.find(id); r != ropeIndex.end()) {
        for (int i : r->second) if (p[i].owner == id) particleEnergy(i);   // own nodes only
        for (auto& s : seg) {
            if (s.owner != id || !s.elastic) continue;
            const Particle& a = p[s.a]; const Particle& c = p[s.b];
            double d = std::hypot(c.x - a.x, c.y - a.y);
            if (d > s.rest) e.epe += 0.5 * s.k * (d - s.rest) * (d - s.rest);
        }
    }
    return e;
}

Energy LabSim::Total(const std::set<int>& objects, float g) const {
    Energy t;
    std::set<int> ids = objects;
    if (ids.empty()) { for (auto& [k, v] : ballIndex) ids.insert(k); for (auto& [k, v] : ropeIndex) ids.insert(k); }
    for (int id : ids) { Energy e = EnergyOf(id, g); t.ke += e.ke; t.gpe += e.gpe; t.epe += e.epe; }
    return t;
}

std::vector<float> LabSim::Save() const {
    std::vector<float> s;
    s.reserve(2 + p.size() * 6);
    s.push_back((float)time); s.push_back((float)(time - (double)(float)time));
    for (auto& q : p) { s.push_back(q.x); s.push_back(q.y); s.push_back(q.vx); s.push_back(q.vy); s.push_back(q.angle); s.push_back(q.omega); }
    return s;
}

bool LabSim::Load(const std::vector<float>& s) {
    if (!built_ || s.size() != 2 + p.size() * 6) return false;
    time = (double)s[0] + (double)s[1];
    for (size_t i = 0; i < p.size(); i++) {
        const float* f = &s[2 + i * 6];
        p[i].x = p[i].px = f[0]; p[i].y = p[i].py = f[1]; p[i].vx = f[2]; p[i].vy = f[3]; p[i].angle = f[4]; p[i].omega = f[5];
    }
    acc_ = 0;
    return true;
}

} // namespace qx::phys
