#include <cmath>
#include <stdexcept>
#include <utility>

#include <mechanics/physics/definitions/force.hpp>

namespace mechanics::definitions {

Force::Force(BodyId body, math::Vec3 force_vector, math::Vec3 point_of_application)
    : body_(body), vector_(force_vector), point_of_application_(point_of_application) {
    if (!math::finite(force_vector) || !math::finite(point_of_application))
        throw std::invalid_argument("a force requires a finite vector and point of application");
}


double Force::magnitude() const {
    return std::hypot(vector_.x, vector_.y, vector_.z);
}


math::Line Force::line_of_action() const {
    return {point_of_application_, vector_};
}


math::Vec3 Force::torque_about(math::Vec3 point) const {
    if (!math::finite(point))
        throw std::invalid_argument("force torque requires a finite reference point");
    return math::cross(point_of_application_ - point, vector_);
}


double Force::torque_about(const math::Line &axis) const {
    return math::dot(torque_about(axis.point()), axis.direction());
}


Torque::Torque(BodyId body, math::Vec3 torque_vector, math::Vec3 reference_point)
    : body_(body), vector_(torque_vector), reference_point_(reference_point) {
    if (!math::finite(torque_vector) || !math::finite(reference_point))
        throw std::invalid_argument("a torque requires a finite vector and reference point");
}


double Torque::magnitude() const {
    return std::hypot(vector_.x, vector_.y, vector_.z);
}


Torque Torque::about(math::Vec3 reference_point, math::Vec3 resultant_force) const {
    if (!math::finite(reference_point) || !math::finite(resultant_force))
        throw std::invalid_argument("torque transfer requires a finite resultant force");
    if (resultant_force.x == 0 && resultant_force.y == 0 && resultant_force.z == 0)
        return {body_, vector_, reference_point};
    return {body_, vector_ + math::cross(reference_point_ - reference_point, resultant_force),
            reference_point};
}


ForceSystem::ForceSystem(std::vector<Force> forces, std::vector<Torque> torques)
    : forces_(std::move(forces)), torques_(std::move(torques)) {}


void ForceSystem::add(Force force) {
    forces_.push_back(std::move(force));
}


void ForceSystem::add(Torque torque) {
    torques_.push_back(std::move(torque));
}


Forces::Forces(ForceSystem interaction, ForceSystem reaction, ForceSystem external)
    : interaction_(std::move(interaction)), reaction_(std::move(reaction)),
      external_(std::move(external)) {}
}
