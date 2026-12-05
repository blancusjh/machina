#include <mechanics/numerics/scene_sound.hpp>
#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace mechanics::numerics {
namespace {
double phase_at(const elastic::ElasticGearMesh& m,const PhysicalState& s) {
    return elastic::tooth_phase(m,s);
}
double phase_rate(const elastic::GearSoundModel& m,const elastic::ElasticGearMesh& mesh,const PhysicalState& s) {
    return elastic::tooth_passing_rate(m,mesh,s);
}
std::vector<Vec3> bearing_positions(const elastic::GearSoundModel& m,const PhysicalState& s) {
    std::vector<Vec3> positions(m.rotors.size());
    for(const auto& mount:m.mounts) {
        positions[mount.body]=mount.centre;
        if(mount.carrier) {
            double theta=s.rotating_bodies[*mount.carrier].angle,c=std::cos(theta),v=std::sin(theta);
            positions[mount.body]=positions[*mount.carrier]+Vec3{c*mount.local.x-v*mount.local.y,
                v*mount.local.x+c*mount.local.y,mount.local.z};
        }
    }
    return positions;
}
std::vector<double> prepared_parameters(const elastic::GearSoundModel& m) {
    const auto& p=m.cover;
    std::vector<double> parameters{p.width,p.height,p.thickness,p.material.density,p.material.young_modulus,p.material.poisson_ratio,
        p.material.loss_factor,m.air.density,m.air.sound_speed,m.listener.distance,double(m.meshes.size()),double(m.cover_modes.size())};
    for(const auto& mesh:m.meshes) for(double value:{elastic::tooth_stiffness(mesh.first_tooth),elastic::tooth_stiffness(mesh.second_tooth),
        mesh.reduced_mass,mesh.contact_ratio,mesh.entry_fraction,mesh.damping_ratio}) parameters.push_back(value);
    for(const auto& mode:m.cover_modes) for(double value:{double(mode.horizontal),double(mode.vertical),mode.modal_mass,mode.angular_frequency,mode.damping_ratio})
        parameters.push_back(value);
    return parameters;
}
}
std::vector<elastic::RectangularBendingMode> analyse_modes(const elastic::SimplySupportedPlate& p) {
    // The sine modes solve the simply supported Kirchhoff-Love plate exactly.
    elastic::ClampedCircularPlate check;check.material=p.material;check.radius=std::min(p.width,p.height);check.thickness=p.thickness;
    elastic::validate_plate(check);
    if(!std::isfinite(p.width)||p.width<=0||!std::isfinite(p.height)||p.height<=0)
        throw std::invalid_argument("invalid rectangular plate");
    double mass=p.material.density*p.thickness*p.width*p.height/4;
    double scale=std::sqrt(elastic::bending_rigidity(p)/(p.material.density*p.thickness));
    std::vector<elastic::RectangularBendingMode> modes;
    // Odd modes dominate radiation towards an on-axis listener by symmetry.
    for(unsigned h:{1u,3u,5u}) for(unsigned v:{1u,3u,5u}) {
        double omega=std::numbers::pi*std::numbers::pi*scale*(h*h/(p.width*p.width)+v*v/(p.height*p.height));
        modes.push_back({h,v,mass,omega,p.material.loss_factor/2,
            4*p.width*p.height/(h*v*std::numbers::pi*std::numbers::pi)});
    }
    return modes;
}
SceneSoundEvolution::SceneSoundEvolution(unsigned rate):rate_(rate) {
    if(rate<32000||rate>192000) throw std::invalid_argument("invalid scene sound sampling rate");
}
void SceneSoundEvolution::reset() {step_=0;cursor_=0;history_.clear();}
SceneSoundEvolution::Subflow SceneSoundEvolution::oscillator(double mass,double stiffness,double ratio,double dt) {
    double w=std::sqrt(stiffness/mass),a=ratio*w,b=w*std::sqrt(1-ratio*ratio);
    double decay=std::exp(-a*dt),c=std::cos(b*dt),sine=std::sin(b*dt)/b;
    Subflow f;f.qq=decay*(c+a*sine);f.qp=decay*sine/mass;
    f.pq=-mass*decay*w*w*sine;f.pp=decay*(c-a*sine);
    f.qf=(1-f.qq)/stiffness;f.pf=-f.pq/stiffness;
    f.stiffness=stiffness;f.damping=2*ratio*w*mass;return f;
}
void SceneSoundEvolution::prepare(const elastic::GearSoundModel& m,double sample_step) {
    double maximum=0;
    for(const auto& mesh:m.meshes) maximum=std::max(maximum,std::sqrt(2*elastic::mesh_stiffness(mesh,.5)/mesh.reduced_mass)/(2*std::numbers::pi));
    oversampling_=unsigned(std::max(4.,std::ceil(8*maximum*sample_step)));
    if(oversampling_>64) throw std::invalid_argument("time scale requires excessive acoustic oversampling");
    double dt=sample_step/oversampling_;
    mesh_flows_.clear();mesh_flows_.reserve(m.meshes.size());
    for(std::size_t i=0;i<m.meshes.size();++i) {
        const auto& mesh=m.meshes[i];mesh_flows_.push_back(oscillator(mesh.reduced_mass,
            elastic::mesh_stiffness(mesh,0),mesh.damping_ratio,dt));
    }
    cover_flows_.clear();
    for(const auto& mode:m.cover_modes) {
        if(mode.angular_frequency*sample_step>2*std::numbers::pi*.4)
            throw std::invalid_argument("time scale moves a cover mode too close to Nyquist");
        cover_flows_.push_back(oscillator(mode.modal_mass,mode.modal_mass*mode.angular_frequency*mode.angular_frequency,mode.damping_ratio,dt));
    }
    // Spatial quadrature of the retarded Rayleigh integral. Linear interpolation
    // of time delays becomes a short sparse FIR for each plate mode.
    constexpr unsigned grid=32;
    double area=m.cover.width*m.cover.height/(grid*grid),distance=m.listener.distance;
    auto longest=std::size_t(std::ceil(std::sqrt(distance*distance+(m.cover.width*m.cover.width+m.cover.height*m.cover.height)/4)
        /m.air.sound_speed/sample_step))+2;
    if(longest>100000) throw std::invalid_argument("radiation delay exceeds experiment budget");
    radiation_.assign(m.cover_modes.size(),{});history_.assign(m.cover_modes.size(),std::vector<double>(longest));cursor_=0;
    for(std::size_t mode=0;mode<m.cover_modes.size();++mode) {
        std::vector<double> weights(longest);
        for(unsigned x=0;x<grid;++x) for(unsigned y=0;y<grid;++y) {
            Vec3 point{m.cover.width*((x+.5)/grid-.5),m.cover.height*((y+.5)/grid-.5),0};
            double d=std::sqrt(distance*distance+point.x*point.x+point.y*point.y);
            double delay=d/m.air.sound_speed/sample_step;auto low=std::size_t(delay);double fraction=delay-low;
            double weight=m.air.density*area*elastic::cover_mode_shape(m.cover,m.cover_modes[mode],point)/(2*std::numbers::pi*d);
            weights[low]+=(1-fraction)*weight;weights[low+1]+=fraction*weight;
        }
        for(std::size_t i=0;i<longest;++i) if(weights[i]!=0) radiation_[mode].push_back({i,weights[i]});
    }
    step_=sample_step;
}
GearSoundResult SceneSoundEvolution::evolve_step(const elastic::GearSoundModel& m,const elastic::GearSoundState& initial,
    const PhysicalState& from,const PhysicalState& to,const std::vector<double>& previous_forces,
    const std::vector<double>& forces,std::size_t frames) {
    elastic::validate_model(m);elastic::validate_state(m,initial);
    double dt=to.time-from.time;
    if(!frames||frames>rate_||!std::isfinite(dt)||dt<=0||std::abs(from.time-initial.time)>1e-9
        ||forces.size()!=m.meshes.size()||previous_forces.size()!=m.meshes.size()
        ||from.rotating_bodies.size()!=m.rotors.size()||to.rotating_bodies.size()!=m.rotors.size())
        throw std::invalid_argument("invalid sound evolution interval or loads");
    for(double f:forces) if(!std::isfinite(f)) throw std::invalid_argument("nonfinite mesh load");
    for(double f:previous_forces) if(!std::isfinite(f)) throw std::invalid_argument("nonfinite mesh load");
    for(const auto* rigid:{&from,&to}) for(const auto& rotor:rigid->rotating_bodies)
        if(!std::isfinite(rotor.angle)||!std::isfinite(rotor.angular_momentum)) throw std::invalid_argument("nonfinite acoustic trajectory");
    double sample_step=dt/frames;
    auto parameters=prepared_parameters(m);
    if(step_==0||std::abs(sample_step-step_)>1e-10*step_||parameters!=parameters_) {
        SceneSoundEvolution prepared(rate_);prepared.prepare(m,sample_step);prepared.parameters_=std::move(parameters);
        *this=std::move(prepared);
    }
    auto positions_from=bearing_positions(m,from),positions_to=bearing_positions(m,to);
    std::vector<std::vector<double>> coupling_from(m.meshes.size(),std::vector<double>(m.cover_modes.size())),coupling_change=coupling_from;
    struct Phase {double start,end,first_rate,last_rate;};std::vector<Phase> phase;
    std::vector<double> normal_start(m.meshes.size()),normal_change(m.meshes.size());
    for(std::size_t i=0;i<m.meshes.size();++i) {
        const auto& mesh=m.meshes[i];auto a=mesh.rolling.first,b=mesh.rolling.second;
        phase.push_back({phase_at(mesh,from),phase_at(mesh,to),phase_rate(m,mesh,from)*dt,phase_rate(m,mesh,to)*dt});
        double cosine=std::cos(mesh.pressure_angle);
        normal_start[i]=previous_forces[i]/cosine;normal_change[i]=forces[i]/cosine-normal_start[i];
        for(std::size_t j=0;j<m.cover_modes.size();++j) {
            const auto& mode=m.cover_modes[j];double factor=std::sin(mesh.axial_misalignment);
            coupling_from[i][j]=factor*(elastic::cover_mode_shape(m.cover,mode,positions_from[a])-elastic::cover_mode_shape(m.cover,mode,positions_from[b]));
            coupling_change[i][j]=factor*(elastic::cover_mode_shape(m.cover,mode,positions_to[a])-elastic::cover_mode_shape(m.cover,mode,positions_to[b]))-coupling_from[i][j];
        }
    }
    GearSoundResult result{initial,std::vector<double>(frames)};auto& state=result.state;
    std::vector<double> cover_load(m.cover_modes.size()),accelerations(m.cover_modes.size());
    for(std::size_t frame=0;frame<frames;++frame) {
        std::fill(accelerations.begin(),accelerations.end(),0);
        for(unsigned sub=0;sub<oversampling_;++sub) {
            double fraction=(frame+(sub+.5)/oversampling_)/frames;
            double s2=fraction*fraction,s3=s2*fraction;
            std::fill(cover_load.begin(),cover_load.end(),0);
            for(std::size_t i=0;i<m.meshes.size();++i) {
                const auto& mesh=m.meshes[i];auto& local=state.meshes[i];const auto& p=phase[i];
                double tooth_phase=(2*s3-3*s2+1)*p.start+(s3-2*s2+fraction)*p.first_rate
                    +(-2*s3+3*s2)*p.end+(s3-s2)*p.last_rate;
                auto& flow=mesh_flows_[i];double stiffness=elastic::mesh_stiffness(mesh,tooth_phase);
                // Phase quantisation turns a continuous stiffness ramp into
                // force jumps. Reuse a subflow only when its stiffness is exact.
                if(flow.stiffness!=stiffness) flow=oscillator(mesh.reduced_mass,stiffness,
                    mesh.damping_ratio,step_/oversampling_);
                double force=normal_start[i]+normal_change[i]*fraction;
                double q=flow.qq*local.displacement+flow.qp*local.momentum+flow.qf*force;
                double pnext=flow.pq*local.displacement+flow.pp*local.momentum+flow.pf*force;
                // Dynamic increment over the quasi-static transmitted load.
                double fluctuation=flow.stiffness*(q+local.displacement)/2
                    +flow.damping*(pnext+local.momentum)/(2*mesh.reduced_mass)-force;
                local={q,pnext};
                for(std::size_t j=0;j<cover_load.size();++j)
                    cover_load[j]+=fluctuation*(coupling_from[i][j]+coupling_change[i][j]*fraction);
            }
            for(std::size_t j=0;j<cover_load.size();++j) {
                const auto& flow=cover_flows_[j];const auto& mode=m.cover_modes[j];
                double q=state.cover_displacements[j],p=state.cover_momenta[j],force=cover_load[j];
                double qnext=flow.qq*q+flow.qp*p+flow.qf*force,pnext=flow.pq*q+flow.pp*p+flow.pf*force;
                accelerations[j]+=(force-flow.stiffness*(q+qnext)/2-flow.damping*(p+pnext)/(2*mode.modal_mass))
                    /(mode.modal_mass*oversampling_);
                state.cover_displacements[j]=qnext;state.cover_momenta[j]=pnext;
            }
        }
        for(std::size_t j=0;j<accelerations.size();++j) {
            history_[j][cursor_]=accelerations[j];
            for(const auto& weight:radiation_[j]) result.pressure[frame]+=weight.weight*
                history_[j][(cursor_+history_[j].size()-weight.delay)%history_[j].size()];
        }
        cursor_=(cursor_+1)%history_.front().size();
        if(!std::isfinite(result.pressure[frame])) throw std::runtime_error("nonfinite scene pressure");
    }
    state.time=to.time;elastic::validate_state(m,state);return result;
}
}
