#include <mechanics/mechanisms/gears.hpp>
#include <mechanics/mechanisms/astronomy.hpp>
#include <mechanics/numerics/evolution.hpp>
#include <mechanics/presentation/render_adapter.hpp>
#ifdef MECHANICS_LIVE_AUDIO
#include <mechanics/presentation/live_audio.hpp>
#include <mechanics/presentation/wav.hpp>
#include <memory>
#endif
#include <SDL.h>
#include <SDL_metal.h>
#include <imgui.h>
#include <imgui_impl_sdl2.h>
#include <filagui/ImGuiHelper.h>
#include <filament/Engine.h>
#include <filament/Camera.h>
#include <filament/ColorGrading.h>
#include <filament/IndirectLight.h>
#include <filament/LightManager.h>
#include <filament/Renderer.h>
#include <filament/Scene.h>
#include <filament/SwapChain.h>
#include <filament/View.h>
#include <filament/Viewport.h>
#include <filament/ToneMapper.h>
#include <filament/Texture.h>
#include <image/Ktx1Bundle.h>
#include <ktxreader/Ktx1Reader.h>
#include <utils/EntityManager.h>
#include <backend/PixelBufferDescriptor.h>
#include <algorithm>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>

namespace {
std::vector<std::uint8_t> read_bytes(const std::string& path) {
    std::ifstream f(path,std::ios::binary);
    if(!f) throw std::runtime_error("cannot open "+path);
    return {std::istreambuf_iterator<char>(f),{}};
}
struct Capture {
    std::vector<std::uint8_t> bytes;
    int width{},height{};
    std::string path;
    bool complete{};
};
void save_capture(void*,std::size_t,void* opaque) {
    auto& c=*static_cast<Capture*>(opaque);
    std::ofstream file(c.path,std::ios::binary);
    file<<"P6\n"<<c.width<<' '<<c.height<<"\n255\n";
    // Metal's readback arrives in top-to-bottom order.
    for(int y=0;y<c.height;++y) for(int x=0;x<c.width;++x) {
        auto offset=4*(y*c.width+x);
        file.write(reinterpret_cast<char*>(c.bytes.data()+offset),3);
    }
    c.complete=true;
}
}
int main(int argc,char** argv) {
    using namespace mechanics;
    using namespace filament;
    using filament::math::float3;
    int frame_limit=0; std::string screenshot,requested_view="theatre"; bool paused=false,demo=false;
    float requested_explode=-1;
    int finish=0;std::string requested_finish="bronze";
    double advance=0;
    bool requested_audio=true;
    float audio_volume=.35f;
    std::string audio_capture;
    for(int i=1;i<argc;++i) {
        std::string a=argv[i];
        if(a=="--help"||a=="-h") {
            std::cout<<"Usage: mechanics_viewer [--frames N] [--screenshot image.ppm] [--paused] [--demo] [--view theatre|gearing|front|back] [--explode metres] [--finish bronze|crystal] [--advance seconds] [--silent] [--audio-volume 0..1] [--audio-capture recording.wav]\n";
            return 0;
        }
        if(a=="--frames"&&i+1<argc) frame_limit=std::stoi(argv[++i]);
        else if(a=="--screenshot"&&i+1<argc) screenshot=argv[++i];
        else if(a=="--paused") paused=true;
        else if(a=="--silent") requested_audio=false;
        else if(a=="--audio-volume"&&i+1<argc) audio_volume=std::stof(argv[++i]);
        else if(a=="--audio-capture"&&i+1<argc) audio_capture=argv[++i];
        else if(a=="--demo") demo=true;
        else if(a=="--finish"&&i+1<argc) requested_finish=argv[++i];
        else if(a=="--advance"&&i+1<argc) advance=std::stod(argv[++i]);
        else if(a=="--view"&&i+1<argc) requested_view=argv[++i];
        else if(a=="--explode"&&i+1<argc) requested_explode=std::stof(argv[++i]);
        else { std::cerr<<"Usage: mechanics_viewer [--frames N] [--screenshot image.ppm] [--paused] [--demo] [--view theatre|gearing|front|back] [--explode metres] [--finish bronze|crystal] [--advance seconds]\n"; return 2; }
    }
    const std::vector<std::string> view_names={"theatre","gearing","front","back"};
    if(!std::isfinite(audio_volume)||audio_volume<0||audio_volume>1||(!requested_audio&&!audio_capture.empty())) {
        std::cerr<<"Invalid audio volume or capture without audio\n";return 2;
    }
#ifndef MECHANICS_LIVE_AUDIO
    if(!audio_capture.empty()) {std::cerr<<"Build with MECHANICS_BUILD_ACOUSTICS=ON to capture scene audio\n";return 2;}
#endif
    auto chosen=std::find(view_names.begin(),view_names.end(),requested_view);
    if(chosen==view_names.end()||!std::isfinite(requested_explode)||requested_explode>.12f||requested_explode< -1) {
        std::cerr<<"Invalid scene view or explosion distance\n";return 2;
    }
    if((requested_finish!="bronze"&&requested_finish!="crystal")||!std::isfinite(advance)||advance<0||advance>600) {
        std::cerr<<"Invalid finish or advance interval (0..600 seconds)\n";return 2;
    }
    finish=requested_finish=="crystal"?1:0;
    int scene_view=int(chosen-view_names.begin());
    if(!screenshot.empty()&&frame_limit==0) frame_limit=90;
    if(SDL_Init(SDL_INIT_VIDEO|SDL_INIT_EVENTS)!=0) {std::cerr<<SDL_GetError()<<'\n';return 1;}
    auto* window=SDL_CreateWindow("Machina — Classical Mechanics",SDL_WINDOWPOS_CENTERED,SDL_WINDOWPOS_CENTERED,
        1440,900,SDL_WINDOW_METAL|SDL_WINDOW_RESIZABLE|SDL_WINDOW_ALLOW_HIGHDPI);
    if(!window) { std::cerr<<SDL_GetError()<<'\n'; SDL_Quit(); return 1; }
    auto metal_view=SDL_Metal_CreateView(window);
    Engine* engine=Engine::create(Engine::Backend::METAL);
    if(!engine) { SDL_Metal_DestroyView(metal_view); SDL_DestroyWindow(window); SDL_Quit(); return 1; }
    int exit_code=0;
    try {
        auto* swap=engine->createSwapChain(SDL_Metal_GetLayer(metal_view));
        auto* renderer=engine->createRenderer();
        renderer->setClearOptions({.clearColor={.014,.012,.010,1},.clear=true,.discard=true});
        auto* scene=engine->createScene();
        auto* view=engine->createView();
        auto* gui_view=engine->createView();
        auto camera_entity=utils::EntityManager::get().create();
        auto* camera=engine->createCamera(camera_entity);
        camera->setExposure(16,1./125,100);
        view->setScene(scene); view->setCamera(camera);
        MultiSampleAntiAliasingOptions msaa; msaa.enabled=true; msaa.sampleCount=4;
        view->setMultiSampleAntiAliasingOptions(msaa);
        view->setAntiAliasing(View::AntiAliasing::FXAA);
        BloomOptions bloom; bloom.enabled=true; bloom.strength=.08;
        view->setBloomOptions(bloom);
        AmbientOcclusionOptions ao; ao.enabled=true; ao.radius=.018; ao.power=1.4;
        ao.quality=QualityLevel::HIGH; ao.resolution=1;
        view->setAmbientOcclusionOptions(ao);
        ACESLegacyToneMapper tone_mapper;
        auto* grading=ColorGrading::Builder().toneMapper(&tone_mapper).build(*engine);
        view->setColorGrading(grading);
        auto ibl_bytes=read_bytes(std::string(MECHANICS_ASSETS)+"/ibl/lightroom_14b/lightroom_14b_ibl.ktx");
        auto* texture=ktxreader::Ktx1Reader::createTexture(engine,new image::Ktx1Bundle(ibl_bytes.data(),ibl_bytes.size()),false);
        float3 sh[9];
        std::ifstream shfile(std::string(MECHANICS_ASSETS)+"/ibl/lightroom_14b/sh.txt");
        std::string line;
        for(int i=0;i<9;++i) {
            if(!std::getline(shfile,line)) throw std::runtime_error("missing IBL harmonics");
            for(char& c:line) if(c=='('||c==')'||c==','||c==';') c=' ';
            std::istringstream parser(line); if(!(parser>>sh[i].x>>sh[i].y>>sh[i].z)) throw std::runtime_error("invalid IBL harmonics");
        }
        auto* ibl=IndirectLight::Builder().reflections(texture).irradiance(3,sh).intensity(14000).build(*engine);
        scene->setIndirectLight(ibl);
        auto& em=utils::EntityManager::get();
        auto key=em.create(),rim=em.create();
        LightManager::ShadowOptions shadows; shadows.mapSize=2048; shadows.normalBias=.0003;
        LightManager::Builder(LightManager::Type::DIRECTIONAL).color({1,.84,.63}).intensity(32000)
            .direction({-.4,-.8,-1}).castShadows(true).shadowOptions(shadows).build(*engine,key);
        LightManager::Builder(LightManager::Type::DIRECTIONAL).color({.82,.88,1}).intensity(40000)
            .direction({.4,-.5,1}).castShadows(true).shadowOptions(shadows).build(*engine,rim);
        scene->addEntity(key); scene->addEntity(rim);
        GearTrain train=demo?demonstration_train():Antikythera{}; auto state=train.initial_state;
#ifdef MECHANICS_LIVE_AUDIO
        // Explicit physical dissipation in this experimental scene. Metallic
        // rendering controls do not change these bearing laws.
        for(std::size_t i=0;i<train.model.rotating_bodies.size();++i) train.model.bearings.push_back({i,1e-6});
#endif
        PhysicalInputs input; input.rotating_torques.resize(train.model.rotating_bodies.size());
        EvolutionDiagnostics diagnostics;
        {
            presentation::RenderAdapter adapter(*engine,*scene,train);
            filagui::ImGuiHelper gui(engine,gui_view,utils::Path(std::string(MECHANICS_ASSETS)+"/fonts/Roboto-Medium.ttf"));
            ImGui_ImplSDL2_InitForOther(window);
            ImGui::GetIO().IniFilename=nullptr;
            auto& style=ImGui::GetStyle();
            style.WindowRounding=6; style.FrameRounding=3; style.WindowPadding={18,16};
            style.Colors[ImGuiCol_WindowBg]={.055f,.049f,.039f,.96f};
            style.Colors[ImGuiCol_TitleBg]={.12f,.095f,.065f,1};
            style.Colors[ImGuiCol_TitleBgActive]={.20f,.15f,.09f,1};
            style.Colors[ImGuiCol_FrameBg]={.16f,.13f,.09f,1};
            style.Colors[ImGuiCol_FrameBgHovered]={.25f,.19f,.12f,1};
            style.Colors[ImGuiCol_FrameBgActive]={.30f,.23f,.14f,1};
            style.Colors[ImGuiCol_Button]={.30f,.23f,.12f,1};
            style.Colors[ImGuiCol_ButtonHovered]={.45f,.34f,.17f,1};
            style.Colors[ImGuiCol_SliderGrab]={.75f,.52f,.24f,1};
            float roughness=.33f,explode=demo?0.f:scene_view==0?.075f:scene_view==1?.006f:0.f,torque=0,time_scale=1;
            if(requested_explode>=0) explode=requested_explode;
            float crank_speed=1;bool motor=!demo;
            float exposure_ev=scene_view==0?14.f:15.f;
            float sunlight=38000,sun_azimuth=-35,sun_altitude=50;
            int integrator=0;
            bool run=true,dragging=false;
            float yaw=.40f,pitch=.20f,distance=.37f;
            Vec3 camera_pan;
            auto set_camera=[&] {
                camera_pan={};
                if(demo) return;
                yaw=scene_view==3?float(std::acos(-1)):scene_view==2?0.f:scene_view==1?.48f:1.02f;
                pitch=scene_view>=2?0.f:.16f;
                distance=scene_view==0?1.16f:.84f;
            };
            set_camera();
            double accumulator=0; constexpr double fixed_dt=1./240;
            int rendered_frames=0;
            Capture capture;
            auto step_physics=[&](double dt) {
                input.rotating_torques[train.drive]=double(torque)*.001;
                if(motor) {
                    double speed=angular_velocity(train.model.rotating_bodies[train.drive],state.rotating_bodies[train.drive]);
                    input.rotating_torques[train.drive]+=std::clamp(.0001*(-crank_speed-speed),-.0004,.0004);
                }
                auto result=integrator==0?evolve_step(train.model,state,dt,input,VelocityVerlet{}):
                    evolve_step(train.model,state,dt,input,SymplecticEuler{});
                state=std::move(result.state);diagnostics=result.diagnostics;
            };
            for(double remaining=advance;remaining>1e-12;) {
                double dt=std::min(fixed_dt,remaining);step_physics(dt);remaining-=dt;
            }
#ifdef MECHANICS_LIVE_AUDIO
            std::unique_ptr<presentation::LiveSceneAudio> live_audio;
            presentation::LiveSceneSnapshot audio_status;
            bool audio_muted=false;
            std::string audio_error;
            auto audio_controls=[&] {
                return presentation::LiveSceneControls{paused,audio_muted,motor,integrator,crank_speed,
                    double(torque)*.001,time_scale,audio_volume};
            };
            if(requested_audio) {
                try {
                    live_audio=std::make_unique<presentation::LiveSceneAudio>(train,state,audio_controls(),!audio_capture.empty());
                    SDL_SetWindowTitle(window,"Machina — Elastic Acoustics");
                    std::cout<<"Live scene audio: 48000 Hz, mono; volume "<<audio_volume<<'\n';
                } catch(const std::exception& e) {audio_error=e.what();std::cerr<<"Live audio unavailable: "<<audio_error<<'\n';}
            }
#endif
            auto previous=std::chrono::steady_clock::now();
            while(run) {
#ifdef MECHANICS_LIVE_AUDIO
                if(live_audio) {audio_status=live_audio->snapshot();state=audio_status.state;diagnostics=audio_status.diagnostics;}
#endif
                auto now=std::chrono::steady_clock::now();
                double elapsed=std::chrono::duration<double>(now-previous).count(); previous=now;
                SDL_Event event;
                while(SDL_PollEvent(&event)) {
                    ImGui_ImplSDL2_ProcessEvent(&event);
                    if(event.type==SDL_QUIT) run=false;
                    if(event.type==SDL_KEYDOWN&&!ImGui::GetIO().WantCaptureKeyboard) {
                        if(event.key.keysym.sym==SDLK_ESCAPE) run=false;
                        if(event.key.keysym.sym==SDLK_SPACE) paused=!paused;
                    }
                    if(event.type==SDL_MOUSEBUTTONDOWN&&event.button.button==SDL_BUTTON_LEFT&&!ImGui::GetIO().WantCaptureMouse) dragging=true;
                    if(event.type==SDL_MOUSEBUTTONUP) dragging=false;
                    if(event.type==SDL_MOUSEMOTION&&dragging) {
                        if(SDL_GetModState()&KMOD_SHIFT) {
                            int pan_w,pan_h;SDL_GetWindowSize(window,&pan_w,&pan_h);
                            double scale=2*distance*std::tan(16*std::acos(-1)/180)/std::max(1,pan_h);
                            Vec3 right{std::cos(yaw),0,-std::sin(yaw)};
                            Vec3 up{-std::sin(yaw)*std::sin(pitch),std::cos(pitch),-std::cos(yaw)*std::sin(pitch)};
                            camera_pan+=scale*(-event.motion.xrel*right+event.motion.yrel*up);
                        } else {
                            yaw+=event.motion.xrel*.006f;pitch=std::clamp(pitch-event.motion.yrel*.006f,-1.52f,1.52f);
                        }
                    }
                    if(event.type==SDL_MOUSEWHEEL&&!ImGui::GetIO().WantCaptureMouse) distance=std::clamp(distance*std::exp(-event.wheel.y*.1f),.15f,2.f);
                }
                if(!run) break;
                int w,h,fw,fh; SDL_GetWindowSize(window,&w,&h); SDL_Metal_GetDrawableSize(window,&fw,&fh);
                if(fw<=0||fh<=0) { SDL_Delay(20); previous=std::chrono::steady_clock::now(); continue; }
                view->setViewport({0,0,std::uint32_t(fw),std::uint32_t(fh)});
                gui_view->setViewport({0,0,std::uint32_t(fw),std::uint32_t(fh)});
                camera->setExposure(std::sqrt(std::exp2(exposure_ev)/125.f),1.f/125,100);
                camera->setProjection(32,double(fw)/fh,.005,5,Camera::Fov::VERTICAL);
                double target_x=(demo?-.02:-.038*std::cos(yaw))+camera_pan.x,target_z=(demo?0:.038*std::sin(yaw))+camera_pan.z;
                camera->lookAt({target_x+distance*std::sin(yaw)*std::cos(pitch),camera_pan.y+distance*std::sin(pitch),target_z+distance*std::cos(yaw)*std::cos(pitch)},
                               {target_x,camera_pan.y,target_z},{0,1,0});
                ImGui_ImplSDL2_NewFrame();
                gui.setDisplaySize(w,h,float(fw)/w,float(fh)/h);
                bool single_step=false;
                gui.render(float(std::clamp(elapsed,1./1000,.1)),[&](Engine*,View*) {
                    ImGui::SetNextWindowPos({24,24},ImGuiCond_Once);
                    ImGui::SetNextWindowSize({325,0},ImGuiCond_Once);
                    ImGui::Begin("Machina",nullptr,ImGuiWindowFlags_NoCollapse);
                    ImGui::TextColored({.9f,.72f,.40f,1},"A THEATRE OF GEARS");
                    ImGui::TextDisabled(demo?"Classical mechanics  /  Compound train":"Antikythera  /  35 wheels, 20 arbors");
                    ImGui::Spacing(); ImGui::Separator(); ImGui::Spacing();
                    if(ImGui::Button(paused?"Resume":"Pause",{78,0})) paused=!paused;
                    ImGui::SameLine(); if(ImGui::Button("Step",{65,0})) { paused=true; single_step=true; }
                    ImGui::SameLine(); if(ImGui::Button("Reset",{65,0})) {
                        state=train.initial_state;accumulator=0;diagnostics={};
#ifdef MECHANICS_LIVE_AUDIO
                        if(live_audio) live_audio->reset();
#endif
                    }
                    if(!demo) {
                        if(ImGui::Combo("Scene",&scene_view,"Theatre\0Gearing\0Front dials\0Rear dials\0")) {
                            explode=scene_view==0?.075f:scene_view==1?.006f:0.f;exposure_ev=scene_view==0?14.f:15.f;set_camera();
                        }
                        ImGui::Checkbox("Crank motor (limited torque)",&motor);
                        ImGui::SliderFloat("Crank speed",&crank_speed,-2.f,2.f,"%.2f rad/s");
                    }
                    ImGui::Combo("Finish",&finish,"Bronze\0Crystal\0");
                    ImGui::Combo("Integrator",&integrator,"Velocity Verlet\0Symplectic Euler\0");
                    ImGui::SliderFloat("Time scale",&time_scale,.1f,3,"%.1fx");
                    ImGui::SliderFloat("Torque",&torque,-.20f,.20f,"%.3f mN m");
#ifdef MECHANICS_LIVE_AUDIO
                    if(live_audio) {
                        ImGui::Checkbox("Mute sound",&audio_muted);
                        ImGui::SliderFloat("Sound volume",&audio_volume,0,1,"%.2f");
                        if(!audio_status.error.empty()) ImGui::TextWrapped("Audio stopped: %s",audio_status.error.c_str());
                        if(ImGui::CollapsingHeader("Sound observations")) {
                            ImGui::Text("Pressure peak %.3g Pa",audio_status.peak_pressure);
                            ImGui::Text("Vibration     %.3g J",audio_status.vibrational_energy);
                            ImGui::Text("Audio queue   %.1f ms",audio_status.queue_seconds*1000);
                            ImGui::Text("Block compute %.2f ms",audio_status.calculation_seconds*1000);
                            ImGui::Text("Limited samples: %zu",audio_status.clipped_samples);
                            ImGui::TextDisabled("Mesh / tooth passage / load");
                            ImGui::BeginChild("Mesh sound sources",{0,150},true);
                            for(const auto& source:audio_status.sources)
                                ImGui::Text("%-9s %5.2f Hz %7.2g N",source.name.c_str(),source.tooth_rate,source.force);
                            ImGui::EndChild();
                        }
                    } else if(!audio_error.empty()) ImGui::TextWrapped("Audio unavailable: %s",audio_error.c_str());
#endif
                    ImGui::SliderFloat("Roughness",&roughness,.15f,.75f);
                    ImGui::SliderFloat("Exposure",&exposure_ev,12.f,17.f,"%.1f EV");
                    ImGui::SliderFloat("Explode",&explode,0,demo?.06f:.12f,"%.3f m");
                    if(ImGui::CollapsingHeader("Sunlight")) {
                        ImGui::SliderFloat("Intensity",&sunlight,10000,80000,"%.0f lux");
                        ImGui::SliderFloat("Azimuth",&sun_azimuth,-180,180,"%.0f deg");
                        ImGui::SliderFloat("Altitude",&sun_altitude,10,80,"%.0f deg");
                    }
                    ImGui::Separator();
                    ImGui::Text("Time          %.3f s",state.time);
                    ImGui::Text("Energy        %.6f mJ",total_energy(train.model,state)*1000);
                    ImGui::Text("Residual      %.2e m",diagnostics.constraint_residual);
                    ImGui::Spacing();
                    if(!demo) {
                        const auto& d=train.dials.front();
                        double years=d.sign*state.rotating_bodies[d.body].angle/(2*std::acos(-1));
                        ImGui::Text("Calendar      %.1f days",365.2422*years);
                        ImGui::Text("Years         %.3f",years);
                        for(const auto& dial:train.dials) {
                            if(dial.name=="carrier") continue;
                            ImGui::Text("%-12s %8.3f turns",dial.name.c_str(),dial.sign*state.rotating_bodies[dial.body].angle/(2*std::acos(-1)));
                        }
                        ImGui::TextDisabled("Moon speed varies with pin and slot");
                    } else for(std::size_t i=0;i<train.model.rotating_bodies.size();++i)
                        ImGui::Text("%-12s %7.3f rad/s",i==0?"Input":i==1?"Compound":"Output",angular_velocity(train.model.rotating_bodies[i],state.rotating_bodies[i]));
                    ImGui::Spacing(); ImGui::Separator();
                    if(ImGui::Button("Recenter camera")) set_camera();
                    ImGui::TextDisabled("Drag: orbit  /  Shift + drag: pan");
                    ImGui::TextDisabled("Scroll: zoom");
                    ImGui::TextDisabled("Space to pause  /  Esc to close");
                    ImGui::End();
                    if(!demo) {
                        const auto reading=read_astronomy(train,state);
                        constexpr const char* zodiac[]={"Aries","Taurus","Gemini","Cancer","Leo","Virgo","Libra","Scorpio","Sagittarius","Capricorn","Aquarius","Pisces"};
                        constexpr const char* egypt[]={"Thoth","Phaophi","Hathyr","Choiak","Tybi","Mechir","Phamenoth","Pharmouthi","Pachon","Payni","Epiphi","Mesore","Epagomenal days"};
                        constexpr const char* months[]={"Phoinikaios","Kraneios","Lanotropios","Machaneus","Dodekateus","Eukleios","Artemisios","Psydreus","Gameilios","Agrianios","Panamos","Apellaios"};
                        constexpr const char* games[]={"Isthmia / Olympia","Nemea / Naa","Isthmia / Pythia","Nemea / Halieia"};
                        ImGui::SetNextWindowPos({float(w)-340,24},ImGuiCond_Once);
                        ImGui::SetNextWindowSize({316,0},ImGuiCond_Once);
                        ImGui::Begin("Reading the dials");
                        ImGui::TextColored({.9f,.72f,.40f,1},"SUN AND MOON");
                        ImGui::Text("Solar calendar: day %u of %s",reading.egyptian_day,egypt[reading.egyptian_month]);
                        ImGui::Text("Sun: %.1f deg of %s",std::fmod(reading.solar_longitude,30),zodiac[reading.solar_sign]);
                        ImGui::Text("Moon: %.1f deg of %s",std::fmod(reading.lunar_longitude,30),zodiac[reading.lunar_sign]);
                        ImGui::Spacing();
                        // Geometric disc, including the curved terminator, from
                        // elongation read from the physical state.
                        auto cursor=ImGui::GetCursorScreenPos();
                        ImVec2 centre{cursor.x+42,cursor.y+42};constexpr float radius=33;
                        auto* draw=ImGui::GetWindowDrawList();
                        draw->AddCircleFilled(centre,radius,IM_COL32(16,20,28,255),96);
                        double elongation=reading.phase_turn*2*std::acos(-1);
                        bool waxing=reading.phase_turn<=.5;
                        constexpr int segments=120;
                        auto span=[&](double y) {
                            double edge=std::sqrt(std::max(0.,double(radius*radius)-y*y));
                            double terminator=std::cos(elongation)*edge;
                            return std::pair{waxing?terminator:-edge,waxing?edge:-terminator};
                        };
                        // Adjacent strips share edges; antialiasing each edge
                        // would leave dark seams across the illuminated disc.
                        auto saved_flags=draw->Flags;
                        draw->Flags&=~ImDrawListFlags_AntiAliasedFill;
                        if(reading.illuminated_fraction>1e-6) for(int j=0;j<segments;++j) {
                            double y0=-radius+2*radius*j/double(segments),y1=-radius+2*radius*(j+1)/double(segments);
                            auto [l0,r0]=span(y0);auto [l1,r1]=span(y1);
                            draw->AddQuadFilled({centre.x+float(l0),centre.y+float(y0)},
                                {centre.x+float(r0),centre.y+float(y0)},
                                {centre.x+float(r1),centre.y+float(y1)},
                                {centre.x+float(l1),centre.y+float(y1)},IM_COL32(221,222,209,255));
                        }
                        draw->Flags=saved_flags;
                        draw->AddCircle(centre,radius,IM_COL32(148,154,163,255),96,1);
                        ImGui::Dummy({84,84});
                        ImGui::Text("%s",lunar_phase_name(reading.phase));
                        ImGui::Text("Illuminated: %.1f%%",reading.illuminated_fraction*100);
                        if(reading.lunar_speed_departure) ImGui::Text("Lunar speed vs mean: %+.1f%%",*reading.lunar_speed_departure*100);
                        ImGui::Separator();
                        ImGui::Text("Metonic: month %u / 235",reading.metonic_cell);
                        ImGui::Text("%s, year %u / 19",months[reading.metonic_month],reading.metonic_year);
                        ImGui::Text("Games: year %u, %s",reading.games_year,games[reading.games_year-1]);
                        ImGui::Text("Callippic: cycle %u / 4",reading.callippic_quarter);
                        ImGui::Text("Saros: month %u / 223",reading.saros_cell);
                        ImGui::Text("Eclipse cell: %s",reading.solar_eclipse_cell?(reading.lunar_eclipse_cell?"Solar and lunar":"Solar"):reading.lunar_eclipse_cell?"Lunar":"None");
                        ImGui::Text("Exeligmos correction: %u h",reading.exeligmos_hours);
                        ImGui::TextDisabled("Eclipse cells follow the reference");
                        ImGui::End();
                    }
                });
                input.rotating_torques[train.drive]=double(torque)*.001;
#ifdef MECHANICS_LIVE_AUDIO
                if(live_audio) {
                    live_audio->set_controls(audio_controls());
                    if(single_step) live_audio->single_step();
                } else {
#endif
                if(!paused) accumulator+=std::min(elapsed,.1)*time_scale;
                if(single_step) accumulator=fixed_dt;
                while(accumulator>=fixed_dt) {
                    step_physics(fixed_dt);accumulator-=fixed_dt;
                }
#ifdef MECHANICS_LIVE_AUDIO
                }
#endif
                auto& lighting=engine->getLightManager();
                auto sun_instance=lighting.getInstance(key);
                double az=sun_azimuth*std::acos(-1)/180,alt=sun_altitude*std::acos(-1)/180;
                lighting.setDirection(sun_instance,{float(-std::cos(alt)*std::sin(az)),float(-std::sin(alt)),float(-std::cos(alt)*std::cos(az))});
                lighting.setIntensity(sun_instance,sunlight);
                adapter.set_finish(static_cast<presentation::Finish>(finish));
                bloom.strength=finish?.20f:.08f;view->setBloomOptions(bloom);
                adapter.set_roughness(roughness); adapter.render_state(state,explode,static_cast<presentation::SceneView>(scene_view));
                if(renderer->beginFrame(swap)) {
                    renderer->render(view); renderer->render(gui_view); ++rendered_frames;
                    if(frame_limit&&rendered_frames>=frame_limit&&!screenshot.empty()) {
                        capture={std::vector<std::uint8_t>(fw*fh*4),fw,fh,screenshot,false};
                        auto parent=std::filesystem::path(screenshot).parent_path();
                        if(!parent.empty()) std::filesystem::create_directories(parent);
                        renderer->readPixels(0,0,fw,fh,backend::PixelBufferDescriptor(capture.bytes.data(),capture.bytes.size(),
                            backend::PixelDataFormat::RGBA,backend::PixelDataType::UBYTE,save_capture,&capture));
                    }
                    renderer->endFrame();
                    if(frame_limit&&rendered_frames>=frame_limit) run=false;
                }
                SDL_Delay(1);
            }
            engine->flushAndWait();
            if(!screenshot.empty()) {
                if(!capture.complete) throw std::runtime_error("screenshot readback incomplete");
                std::cout<<"Saved "<<screenshot<<'\n';
            }
            std::cout<<"Native frames: "<<rendered_frames<<", physical time: "<<state.time<<" s\n";
#ifdef MECHANICS_LIVE_AUDIO
            if(live_audio) {
                live_audio->stop();auto final_audio=live_audio->snapshot();
                std::cout<<"Audio frames: "<<final_audio.audio_frames<<", limited samples: "<<final_audio.clipped_samples<<'\n';
                if(!final_audio.error.empty()) throw std::runtime_error(final_audio.error);
                if(!audio_capture.empty()) {
                    presentation::write_wav(audio_capture,live_audio->captured_audio(),presentation::LiveSceneAudio::sample_rate,1);
                    std::cout<<"Saved scene audio: "<<audio_capture<<'\n';
                }
            } else if(!audio_capture.empty()) throw std::runtime_error("audio capture unavailable: "+audio_error);
#endif
            ImGui_ImplSDL2_Shutdown();
        }
        engine->flushAndWait();
        scene->remove(key); scene->remove(rim); engine->destroy(key); engine->destroy(rim);
        em.destroy(key); em.destroy(rim);
        engine->destroy(ibl); engine->destroy(texture); engine->destroy(grading);
        engine->destroyCameraComponent(camera_entity); em.destroy(camera_entity);
        engine->destroy(gui_view); engine->destroy(view); engine->destroy(scene);
        engine->destroy(renderer); engine->destroy(swap);
    } catch(const std::exception& e) {std::cerr<<e.what()<<'\n';exit_code=1;}
    Engine::destroy(&engine);
    SDL_Metal_DestroyView(metal_view); SDL_DestroyWindow(window); SDL_Quit();
    return exit_code;
}
