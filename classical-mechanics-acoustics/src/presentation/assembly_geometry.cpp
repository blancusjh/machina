#include <mechanics/presentation/assembly_geometry.hpp>
#include <algorithm>
#include <limits>

namespace mechanics::presentation {
std::vector<ShaftGeometry> shaft_geometry(const GearTrain& train) {
    std::vector<ShaftGeometry> shafts(train.model.rotating_bodies.size());
    for(std::size_t i=0;i<shafts.size();++i) {
        shafts[i].body=i;shafts[i].lower=std::numeric_limits<double>::infinity();
        shafts[i].upper=-std::numeric_limits<double>::infinity();
    }
    auto attach=[&](BodyId body,double lower,double upper,int group) {
        auto& s=shafts.at(body);
        if(lower<s.lower) {s.lower=lower;s.lower_group=group;}
        if(upper>s.upper) {s.upper=upper;s.upper_group=group;}
    };
    for(const auto& g:train.gears)
        attach(g.body,g.centre.z-g.thickness/2-.0008,g.centre.z+g.thickness/2+.0008,g.centre.z>0?1:3);
    for(const auto& d:train.dials) {
        if(d.name=="carrier") continue;
        if(d.name=="sun") attach(d.body,.0486,.0494,0);
        else if(d.name=="moon") attach(d.body,.0466,.0474,0);
        else attach(d.body,-.049,-.0466,4);
    }
    if(!train.dials.empty()) attach(train.drive,.0246,.0282,1);
    for(const auto& mount:train.mounts) if(mount.carrier) {
        // Carried studs reach the front face of their carrier wheel.
        double plane=-std::numeric_limits<double>::infinity();
        for(const auto& g:train.gears) if(g.body==*mount.carrier&&g.centre.z<shafts.at(mount.body).lower)
            plane=std::max(plane,g.centre.z+g.thickness/2);
        if(std::isfinite(plane)) attach(mount.body,plane-.0006,plane+.0006,plane>0?1:3);
    }
    // Coaxial rotors use nested tubes, with the longest shaft innermost.
    std::vector<bool> assigned(shafts.size());
    for(const auto& mount:train.mounts) {
        if(assigned.at(mount.body)||mount.carrier) continue;
        std::vector<BodyId> coaxial;
        for(const auto& other:train.mounts) if(!other.carrier&&math::norm(other.centre-mount.centre)<1e-8)
            coaxial.push_back(other.body);
        std::sort(coaxial.begin(),coaxial.end(),[&](BodyId a,BodyId b){return shafts[a].upper-shafts[a].lower>shafts[b].upper-shafts[b].lower;});
        for(std::size_t i=0;i<coaxial.size();++i) {
            auto& s=shafts[coaxial[i]];assigned[coaxial[i]]=true;
            if(coaxial.size()>1) {s.radius=.00065+.00045*i;s.inner_radius=i?s.radius-.00030:0;}
        }
    }
    for(const auto& s:shafts) if(!std::isfinite(s.lower)||!std::isfinite(s.upper)||s.upper<=s.lower)
        throw std::invalid_argument("shaft has no valid attachments");
    return shafts;
}
std::vector<RoundBore> cover_bores(const GearTrain& train,const std::vector<ShaftGeometry>& shafts,bool front) {
    std::vector<RoundBore> holes;
    for(const auto& d:train.dials) {
        if(d.name=="carrier"||((d.name=="sun"||d.name=="moon")!=front)) continue;
        const auto& mount=train.mounts.at(d.body);
        if(mount.carrier) throw std::invalid_argument("cover bearing cannot follow a carried arbor");
        auto centre=mount.centre;centre.z=0;
        double radius=shafts.at(d.body).radius+.0004;
        auto existing=std::find_if(holes.begin(),holes.end(),[&](const RoundBore& h){return math::norm(h.centre-centre)<1e-8;});
        if(existing==holes.end()) holes.push_back({centre,radius});
        else existing->radius=std::max(existing->radius,radius);
    }
    return holes;
}
}
