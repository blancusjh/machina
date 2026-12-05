#pragma once

#include <memory>
#include <vector>

#include <mechanics/math/geometry/convex_prism.hpp>

namespace mechanics::math {

class Region {
  public:
    explicit Region(std::vector<ConvexPrism>);

    Region placed(math::Vec3 position, math::Quaternion orientation) const;


    const std::vector<ConvexPrism> &pieces() const { return pieces_; }


    double radius() const { return radius_; }


    math::Vec3 minimum() const { return minimum_; }


    math::Vec3 maximum() const { return maximum_; }


    double radial_minimum() const { return radial_minimum_; }


    double radial_maximum() const { return radial_maximum_; }


  private:
    std::vector<ConvexPrism> pieces_;
    double radius_{};
    math::Vec3 minimum_, maximum_;
    double radial_minimum_{}, radial_maximum_{};
};


using RegionShape = std::shared_ptr<const Region>;
RegionShape solid_box(math::Vec3 dimensions);


inline constexpr unsigned default_ring_facets = 64;
inline constexpr unsigned default_bore_facets = 128;


RegionShape solid_ring(double inner, double outer, double depth,
                       unsigned segments = default_ring_facets);


RegionShape solid_annulus(const std::vector<math::Vec3> &outline, double inner, double depth);


std::vector<math::Vec3> refine_bore_outline(const std::vector<math::Vec3> &,
                                            unsigned facets = default_bore_facets);
}
