#include <cmath>
#include <stdexcept>

#include <mechanics/physics/constraints/angular_stop.hpp>

namespace mechanics::constraints {

AngularStop::AngularStop(BodyId body, double lower, double upper, BodyId reference)
    : body_(body), lower_(lower), upper_(upper), reference_(reference) {
    if (body == reference || !std::isfinite(lower) || !std::isfinite(upper) || lower >= upper)
        throw std::invalid_argument("an angular stop requires distinct bodies, an ordered finite "
                                    "interval");
}


double normal_gap(const AngularStop &stop, double angle, int normal_sign) {
    return normal_sign == 1 ? angle - stop.lower() : stop.upper() - angle;
}


ConstraintRow normal_jacobian(const AngularStop &stop, std::size_t rotating_body_count,
                              int normal_sign) {
    ConstraintRow normal(rotating_body_count);
    normal[stop.body()] = normal_sign;
    return normal;
}

}
