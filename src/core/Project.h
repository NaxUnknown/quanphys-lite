#pragma once
// Cut-down copy of Quantix's core/Project.h: only the Physics Lab scene types the engine reads.
// The type definitions below are copied unchanged from Quantix.
#include <string>
#include <vector>
#include <cstdint>

namespace qx {

// ---- Physics lab -----------------------------------------------------------------------------
enum class LabKind : int { Ball = 0, Stand = 1, Rope = 2, Shape = 3 };
enum class LabShape : int { Box = 0, Triangle = 1 };
struct LabObject {
    int id = 0;
    LabKind kind = LabKind::Ball;
    std::string name;
    float x = 0, y = 0;               // ball centre / stand base (m)
    float vx = 0, vy = 0;             // ball launch velocity (m/s)
    float mass = 1.0f, radius = 0.3f, bounce = 0.6f, friction = 0.3f;
    uint32_t color = 0x3BA0FF;
    float height = 4.0f, arm = 1.4f;  // stand: anchor at (x + arm, height)
    int attachA = 0, attachB = 0;     // rope ends: object id (0 = free end)
    float ax = 0, ay = 0, bx = 0, by = 0;
    float length = 2.0f;
    int   segments = 16;
    bool  elastic = false;
    float stiffness = 80.0f;          // N/m for the whole rope when elastic
    float density = 0.05f;            // kg/m
    bool  solid = true;               // takes part in collisions
    LabShape shape = LabShape::Box;   // Shape: fixed block or wedge (x, y = centre)
    float width = 2.0f, sheight = 1.0f, angle = 0.0f;   // m, m, degrees (counter-clockwise)
    float apex = 0.0f;                // triangle: where the top corner sits (0 = left, 1 = right)
};
struct LabCheckpoint { std::string name; double time = 0; int particles = 0; std::vector<float> state; int64_t created = 0; };
struct PhysicsLab {
    std::vector<LabObject> objects;
    int   nextId = 1;
    float gravity = 9.81f;
    float airDrag = 0.02f;
    bool  collisions = true;          // balls hit stands, ropes and each other
    bool  showVelocity = true, showTrails = true, showLabels = true;
    std::vector<LabCheckpoint> checkpoints;
    LabObject* Find(int id) { for (auto& o : objects) if (o.id == id) return &o; return nullptr; }
    const LabObject* Find(int id) const { for (auto& o : objects) if (o.id == id) return &o; return nullptr; }
};

} // namespace qx
