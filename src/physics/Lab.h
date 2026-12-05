#pragma once
// Physics Lab engine: 2D (x-y plane) XPBD rigid-ball + rope dynamics.
//  - substepped position-based dynamics with explicit velocities (Macklin/Mueller "small steps" style)
//  - inextensible ropes (hard constraints) and elastic ropes (XPBD springs with exact stiffness k)
//  - contacts: floor, stands (static capsules), ball-ball, rope-ball, rope-stand
//  - velocity-level restitution and Coulomb friction; balls spin and roll (I = 2/5 m r^2)
// Units: metres, kilograms, seconds. The floor is y = 0 and is the zero of gravitational energy.
#include <vector>
#include <unordered_map>
#include <set>
#include "core/Project.h"

namespace qx::phys {

struct Particle {
    float x = 0, y = 0;            // position
    float px = 0, py = 0;          // position at the start of the sub-step
    float vx = 0, vy = 0;          // velocity
    float angle = 0, omega = 0;    // rotation (balls)
    float mass = 1, invMass = 1, invInertia = 0;
    float radius = 0;              // collision radius
    float bounce = 0.5f, friction = 0.3f;
    bool  ball = false, collide = true;
    int   owner = 0;               // lab object id
};

struct Segment { int a = 0, b = 0; float rest = 1; bool elastic = false; float k = 0; int owner = 0; };

struct Capsule { float ax, ay, bx, by, r; int owner; };   // static collider (stands)
struct Poly { std::vector<float> x, y; int owner; };      // static convex polygon (boxes, triangles), counter-clockwise

struct Energy {
    double ke = 0, gpe = 0, epe = 0;
    double Pe() const { return gpe + epe; }
    double Me() const { return ke + gpe + epe; }
};

class LabSim {
public:
    static constexpr float kStep = 1.0f / 480.0f;

    void Build(const PhysicsLab& lab);
    void Advance(float dt, const PhysicsLab& lab);   // runs fixed sub-steps
    void Step(const PhysicsLab& lab);                // exactly one sub-step
    bool Built() const { return built_; }
    void Clear() { built_ = false; p.clear(); seg.clear(); statics.clear(); polys.clear(); grab = -1; ballIndex.clear(); ropeIndex.clear(); ropeOwnerOf.clear(); time = 0; acc_ = 0; }

    Energy EnergyOf(int objectId, float g) const;
    Energy Total(const std::set<int>& objects, float g) const;   // empty set = every object
    void   Velocity(int particle, float& vx, float& vy) const;
    int    BallParticle(int id) const { auto it = ballIndex.find(id); return it == ballIndex.end() ? -1 : it->second; }
    const std::vector<int>* RopeParticles(int id) const { auto it = ropeIndex.find(id); return it == ropeIndex.end() ? nullptr : &it->second; }

    std::vector<float> Save() const;                  // [time hi, time lo, per particle: x y vx vy angle omega]
    bool Load(const std::vector<float>& state);

    std::vector<Particle> p;
    std::vector<Segment>  seg;
    std::vector<Capsule>  statics;
    std::vector<Poly>     polys;

    // mouse grab ("interfere" while running): a stiff spring pulling one particle toward the cursor
    int   grab = -1;
    float grabX = 0, grabY = 0, grabVX = 0, grabVY = 0;   // cursor position and velocity in the lab plane
    std::unordered_map<int, int> ballIndex;
    std::unordered_map<int, std::vector<int>> ropeIndex;
    double time = 0;

private:
    struct Contact { int a, b, cap, poly; float vnPre; float push; };   // b = -1 for static: cap = capsule, poly = polygon, both -1 = floor
    std::vector<Contact> contacts_;
    std::unordered_map<int, std::set<int>> ropeOwnerOf;           // particle -> stand/ball ids its rope is tied to (no self-collision)
    bool  built_ = false;
    float acc_ = 0;
    bool  Normal(const Contact& c, float& nx, float& ny, float& depth) const;
};

// Helpers shared by the editor
void  StandAnchor(const LabObject& stand, float& x, float& y);
void  StandColliders(const LabObject& stand, std::vector<Capsule>& out);
void  ShapePolygon(const LabObject& shape, std::vector<float>& xs, std::vector<float>& ys);   // world-space, counter-clockwise
bool  PointInShape(const LabObject& shape, float x, float y, float inflate = 0.0f);
void  RopeEndpoint(const PhysicsLab& lab, const LabObject& rope, bool endB, float& x, float& y);
float PointSegmentDistance(float px, float py, float ax, float ay, float bx, float by);

} // namespace qx::phys
