#include <cmath>
#include <stdexcept>

#include <mechanics/physics/constraints/gear_mesh.hpp>

namespace mechanics::constraints {

IdealGearMesh::IdealGearMesh(BodyId first, BodyId second, BodyId carrier, double first_radius,
                             double second_radius, double rolling_constant)
    : first_(first), second_(second), carrier_(carrier), first_radius_(first_radius),
      second_radius_(second_radius), rolling_constant_(rolling_constant) {
    if (first == second || carrier == first || carrier == second || !(first_radius > 0) ||
        !std::isfinite(first_radius) || !(second_radius > 0) || !std::isfinite(second_radius) ||
        !std::isfinite(rolling_constant))
        throw std::invalid_argument("a gear mesh requires distinct wheels and support, positive "
                                    "radii and a finite rolling constant");
}


ConstraintEquation equation(const IdealGearMesh &mesh, const PhysicalState &state,
                            std::size_t rotating_body_count) {
    ConstraintRow jacobian(rotating_body_count);
    jacobian[mesh.first()] += mesh.first_radius();
    jacobian[mesh.second()] += mesh.second_radius();

    if (mesh.carrier() != 0)
        jacobian[mesh.carrier()] -= mesh.first_radius() + mesh.second_radius();

    std::vector<double> angles(state.bodies().size() - 1);
    for (BodyId body = 1; body < state.bodies().size(); ++body)
        if (const auto *hinged = std::get_if<HingedBodyState>(&state.body(body)))
            angles[body - 1] = hinged->angle();
    const double value =
        math::affine_form(std::span{jacobian}.subspan(1), angles, -mesh.rolling_constant());

    return {value, std::move(jacobian)};
}

}
