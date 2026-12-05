#pragma once

#include <memory>

#include <antikythera/antikythera.hpp>

namespace filament {

class Engine;
class Scene;


}


namespace mechanics::presentation {

enum class SceneView { Theatre, Gearing, Front, Back };
enum class Finish { Bronze, Crystal };


// Only this presentation boundary knows graphics types. State is read-only.
class RenderAdapter {
  public:
    RenderAdapter(filament::Engine &, filament::Scene &, const Antikythera &);
    ~RenderAdapter();
    void render_state(const PhysicalState &, float exploded_distance = 0,
                      SceneView = SceneView::Theatre);
    void set_roughness(float);
    void set_finish(Finish);
    RenderAdapter(const RenderAdapter &) = delete;
    RenderAdapter &operator=(const RenderAdapter &) = delete;


  private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};


}
