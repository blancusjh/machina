#include <mechanics/elastic/scene_sound.hpp>
#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace mechanics::elastic {
namespace {
bool positive(double x) {return std::isfinite(x)&&x>0;}
const Gear& wheel(const GearTrain& train,BodyId id,double radius) {
    const Gear* found=nullptr;double error=1e100;
    for(const auto& g:train.gears) if(g.body==id&&std::abs(g.pitch_radius()-radius)<error) {
        found=&g;error=std::abs(g.pitch_radius()-radius);
    }
    if(!found||error>1e-8) throw std::invalid_argument("sound mesh has no matching physical gear");
    return *found;
}
double ramp(double x) {x=std::clamp(x,0.,1.);return x*x*(3-2*x);}
}
GearSceneSound::GearSceneSound(const GearTrain& train) {
    rotors=train.model.rotating_bodies;mounts=train.mounts;
    if(mounts.empty()) for(const auto& g:train.gears)
        if(std::none_of(mounts.begin(),mounts.end(),[&](const auto& a){return a.body==g.body;}))
            mounts.push_back({g.body,g.centre,{},g.centre});
    for(const auto& rolling:train.model.gear_meshes) {
        const auto& a=wheel(train,rolling.first,rolling.first_radius);
        const auto& b=wheel(train,rolling.second,rolling.second_radius);
        ElasticGearMesh mesh;mesh.rolling=rolling;mesh.first_teeth=a.teeth;
        mesh.name=a.name+" / "+b.name;
        double contact_direction=std::atan2(b.centre.y-a.centre.y,b.centre.x-a.centre.x);
        mesh.phase_origin=a.teeth*(a.tooth_orientation-contact_direction)/(2*std::numbers::pi);
        auto beam=[&](const Gear& gear) {
            return ToothBeam{cover.material.young_modulus,gear.thickness,
                std::numbers::pi*gear.module/2,2.25*gear.module};
        };
        mesh.first_tooth=beam(a);mesh.second_tooth=beam(b);
        double cosine=std::cos(mesh.pressure_angle),sine=std::sin(mesh.pressure_angle);
        double inverse_mass=cosine*cosine*(rolling.first_radius*rolling.first_radius/rotors[a.body].inertia
            +rolling.second_radius*rolling.second_radius/rotors[b.body].inertia);
        if(rolling.carrier) inverse_mass+=cosine*cosine*std::pow(rolling.first_radius+rolling.second_radius,2)/rotors[*rolling.carrier].inertia;
        mesh.reduced_mass=1/inverse_mass;
        auto approach=[&](double radius,double module) {return std::sqrt(std::pow(radius+module,2)-std::pow(radius*cosine,2));};
        mesh.contact_ratio=(approach(a.pitch_radius(),a.module)+approach(b.pitch_radius(),b.module)
            -(a.pitch_radius()+b.pitch_radius())*sine)/(std::numbers::pi*a.module*cosine);
        meshes.push_back(mesh);
    }
}
double tooth_stiffness(const ToothBeam& b) {
    if(!positive(b.young_modulus)||!positive(b.face_width)||!positive(b.tooth_width)||!positive(b.length))
        throw std::invalid_argument("invalid tooth beam");
    double aspect=b.tooth_width/b.length;
    return b.young_modulus*b.face_width*aspect*aspect*aspect/4;
}
double mesh_stiffness(const ElasticGearMesh& m,double phase) {
    if(!std::isfinite(phase)) throw std::invalid_argument("invalid tooth phase");
    phase-=std::floor(phase);
    auto engagement=[&](double age) {
        return ramp(age/m.entry_fraction)*ramp((m.contact_ratio-age)/m.entry_fraction);
    };
    double first=tooth_stiffness(m.first_tooth),second=tooth_stiffness(m.second_tooth);
    return (engagement(phase)+engagement(phase+1))/(1/first+1/second);
}
double tooth_phase(const ElasticGearMesh& m,const PhysicalState& s) {
    double carrier=m.rolling.carrier?s.rotating_bodies.at(*m.rolling.carrier).angle:0;
    return m.phase_origin+m.first_teeth*(s.rotating_bodies.at(m.rolling.first).angle-carrier)/(2*std::numbers::pi);
}
double tooth_passing_rate(const GearSoundModel& m,const ElasticGearMesh& mesh,const PhysicalState& s) {
    const auto& g=mesh.rolling;
    double rate=angular_velocity(m.rotors.at(g.first),s.rotating_bodies.at(g.first));
    if(g.carrier) rate-=angular_velocity(m.rotors.at(*g.carrier),s.rotating_bodies.at(*g.carrier));
    return mesh.first_teeth*rate/(2*std::numbers::pi);
}
double bending_rigidity(const SimplySupportedPlate& p) {
    return p.material.young_modulus*std::pow(p.thickness,3)/(12*(1-p.material.poisson_ratio*p.material.poisson_ratio));
}
double cover_mode_shape(const SimplySupportedPlate& p,const RectangularBendingMode& mode,Vec3 position) {
    double x=position.x/p.width+.5,y=position.y/p.height+.5;
    if(x<0||x>1||y<0||y>1) throw std::invalid_argument("bearing outside acoustic cover");
    return std::sin(mode.horizontal*std::numbers::pi*x)*std::sin(mode.vertical*std::numbers::pi*y);
}
void validate_model(const GearSoundModel& m) {
    const auto& p=m.cover;const auto& a=p.material;
    if(!positive(p.width)||!positive(p.height)||!positive(p.thickness)||p.thickness/std::min(p.width,p.height)>.05
        ||!positive(a.density)||!positive(a.young_modulus)||!std::isfinite(a.poisson_ratio)||a.poisson_ratio<=-1||a.poisson_ratio>=.5
        ||!std::isfinite(a.loss_factor)||a.loss_factor<0||a.loss_factor>=2||m.cover_modes.empty())
        throw std::invalid_argument("invalid acoustic cover model");
    for(const auto& mode:m.cover_modes) if(!mode.horizontal||!mode.vertical||!positive(mode.modal_mass)||!positive(mode.angular_frequency)
        ||!std::isfinite(mode.area_integral)||!std::isfinite(mode.damping_ratio)||mode.damping_ratio<0||mode.damping_ratio>=1)
        throw std::invalid_argument("invalid cover mode");
    for(const auto& mesh:m.meshes) {
        if(mesh.rolling.first>=m.rotors.size()||mesh.rolling.second>=m.rotors.size()
            ||(mesh.rolling.carrier&&*mesh.rolling.carrier>=m.rotors.size())||!mesh.first_teeth
            ||!std::isfinite(mesh.phase_origin)||!positive(mesh.reduced_mass)||!std::isfinite(mesh.contact_ratio)||mesh.contact_ratio<=1||mesh.contact_ratio>=2
            ||!positive(mesh.entry_fraction)||mesh.entry_fraction>.1||!positive(mesh.pressure_angle)||mesh.pressure_angle>=1
            ||!std::isfinite(mesh.damping_ratio)||mesh.damping_ratio<0||mesh.damping_ratio>=1
            ||!std::isfinite(mesh.axial_misalignment)||std::abs(mesh.axial_misalignment)>.1)
            throw std::invalid_argument("invalid elastic gear mesh");
        tooth_stiffness(mesh.first_tooth);tooth_stiffness(mesh.second_tooth);
    }
    if(!positive(m.air.density)||!positive(m.air.sound_speed)||!positive(m.listener.distance)
        ||m.listener.distance<3*std::max(p.width,p.height)) throw std::invalid_argument("invalid cover radiation distance");
    for(const auto& rotor:m.rotors) if(!positive(rotor.inertia)) throw std::invalid_argument("invalid acoustic rotor");
    std::vector<bool> mounted(m.rotors.size());
    for(const auto& mount:m.mounts) {
        if(mount.body>=m.rotors.size()||(mount.carrier&&*mount.carrier>=m.rotors.size())||!math::finite(mount.centre)||!math::finite(mount.local))
            throw std::invalid_argument("invalid acoustic bearing position");
        if(mounted[mount.body]||(mount.carrier&&!mounted[*mount.carrier]))
            throw std::invalid_argument("acoustic mounts must be unique and carriers precede their children");
        mounted[mount.body]=true;
    }
    for(const auto& mesh:m.meshes) if(!mounted[mesh.rolling.first]||!mounted[mesh.rolling.second])
        throw std::invalid_argument("missing acoustic bearing");
}
void validate_state(const GearSoundModel& m,const GearSoundState& s) {
    if(!std::isfinite(s.time)||s.meshes.size()!=m.meshes.size()||s.cover_displacements.size()!=m.cover_modes.size()
        ||s.cover_momenta.size()!=m.cover_modes.size()) throw std::invalid_argument("invalid scene vibration dimensions");
    for(const auto& contact:s.meshes) if(!std::isfinite(contact.displacement)||!std::isfinite(contact.momentum))
        throw std::invalid_argument("nonfinite mesh vibration");
    for(double q:s.cover_displacements) if(!std::isfinite(q)) throw std::invalid_argument("nonfinite cover displacement");
    for(double p:s.cover_momenta) if(!std::isfinite(p)) throw std::invalid_argument("nonfinite cover momentum");
}
double vibrational_energy(const GearSoundModel& m,const GearSoundState& s,const PhysicalState& rigid) {
    validate_model(m);validate_state(m,s);double energy=0;
    for(std::size_t i=0;i<m.meshes.size();++i) {
        const auto& mesh=m.meshes[i];const auto& state=s.meshes[i];
        double phase=tooth_phase(mesh,rigid);
        energy+=.5*(state.momentum*state.momentum/mesh.reduced_mass+mesh_stiffness(mesh,phase)*state.displacement*state.displacement);
    }
    for(std::size_t i=0;i<m.cover_modes.size();++i) {
        const auto& mode=m.cover_modes[i];energy+=.5*(s.cover_momenta[i]*s.cover_momenta[i]/mode.modal_mass
            +mode.modal_mass*std::pow(mode.angular_frequency*s.cover_displacements[i],2));
    }
    return energy;
}
}
