#pragma once

#include <cmath>
#include <stdexcept>
#include <variant>
#include <vector>

#include <mechanics/physics/definitions/motion.hpp>
#include <mechanics/physics/definitions/rigid_body.hpp>

namespace mechanics {

// The coordinates and quantities of motion left free by rigidity.
class FreeBodyState {
  public:
    FreeBodyState(definitions::Configuration configuration = {},
                  definitions::QuantityOfMotion motion = {})
        : configuration_(configuration), motion_(motion) {}
    FreeBodyState(math::Vec3 position, math::Quaternion orientation, math::Vec3 momentum,
                  math::Vec3 angular_momentum)
        : configuration_(position, orientation), motion_(momentum, angular_momentum) {}

    const definitions::Configuration &configuration() const { return configuration_; }
    const definitions::QuantityOfMotion &motion() const { return motion_; }
    math::Vec3 position() const { return configuration_.position(); }
    math::Quaternion orientation() const { return configuration_.orientation(); }
    math::Vec3 momentum() const { return motion_.momentum(); }
    math::Vec3 angular_momentum() const { return motion_.angular_momentum(); }
    void set_position(math::Vec3 position) { configuration_ = {position, orientation()}; }
    void set_orientation(math::Quaternion orientation) {
        configuration_ = {position(), orientation};
    }
    void set_momentum(math::Vec3 momentum) { motion_ = {momentum, angular_momentum()}; }
    void set_angular_momentum(math::Vec3 angular_momentum) {
        motion_ = {momentum(), angular_momentum};
    }

  private:
    definitions::Configuration configuration_;
    definitions::QuantityOfMotion motion_;
};


// A hinge leaves one rotational coordinate and its conjugate quantity of motion.
class HingedBodyState {
  public:
    HingedBodyState(double angle = 0, double angular_momentum = 0)
        : angle_(angle), angular_momentum_(angular_momentum) {
        if (!std::isfinite(angle) || !std::isfinite(angular_momentum))
            throw std::invalid_argument(
                "a hinged state requires finite angle and angular momentum");
    }
    double angle() const { return angle_; }
    double angular_momentum() const { return angular_momentum_; }
    void set_angle(double angle) { *this = {angle, angular_momentum_}; }
    void set_angular_momentum(double angular_momentum) { *this = {angle_, angular_momentum}; }
    void apply_angular_impulse(double torque, double duration) {
        double angular_momentum = angular_momentum_;
        angular_momentum += torque * duration;
        set_angular_momentum(angular_momentum);
    }

  private:
    double angle_;
    double angular_momentum_;
};


// Its motion is prescribed to be rest, so this body has no free coordinate.
class RestingBodyState {};


using BodyState = std::variant<FreeBodyState, HingedBodyState, RestingBodyState>;


class PhysicalState {
  public:
    PhysicalState(std::vector<BodyState> bodies = {RestingBodyState{}}, double time = 0)
        : time_(time), bodies_(std::move(bodies)) {
        if (bodies_.empty() || !std::holds_alternative<RestingBodyState>(bodies_.front()))
            throw std::invalid_argument("the first body state is prescribed rest");
        if (!std::isfinite(time))
            throw std::invalid_argument("a state requires finite time");
    }
    double time() const { return time_; }
    void set_time(double time) {
        if (!std::isfinite(time))
            throw std::invalid_argument("a state requires finite time");
        time_ = time;
    }
    const std::vector<BodyState> &bodies() const { return bodies_; }
    const BodyState &body(definitions::BodyId body) const { return bodies_.at(body); }
    void add_body(BodyState body) { bodies_.push_back(std::move(body)); }
    FreeBodyState &free(definitions::BodyId body) {
        return std::get<FreeBodyState>(bodies_.at(body));
    }
    const FreeBodyState &free(definitions::BodyId body) const {
        return std::get<FreeBodyState>(bodies_.at(body));
    }
    HingedBodyState &hinged(definitions::BodyId body) {
        return std::get<HingedBodyState>(bodies_.at(body));
    }
    const HingedBodyState &hinged(definitions::BodyId body) const {
        return std::get<HingedBodyState>(bodies_.at(body));
    }

  private:
    double time_;
    std::vector<BodyState> bodies_;
};

}
