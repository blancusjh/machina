#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <numbers>

#include <backend/PixelBufferDescriptor.h>
#include <filament/Engine.h>
#include <filament/IndexBuffer.h>
#include <filament/Material.h>
#include <filament/MaterialInstance.h>
#include <filament/RenderableManager.h>
#include <filament/Scene.h>
#include <filament/Texture.h>
#include <filament/TextureSampler.h>
#include <filament/TransformManager.h>
#include <filament/VertexBuffer.h>
#include <math/mat4.h>
#include <math/quat.h>
#include <utils/EntityManager.h>

#include <antikythera/assembly_geometry.hpp>
#include <antikythera/astronomy.hpp>
#include <antikythera/render_adapter.hpp>
#include <mechanics/presentation/mesh.hpp>

#include "generated/bronze.h"
#include "generated/crystal.h"
#include "generated/engraving.h"

namespace mechanics::presentation {

namespace {

#include "antikythera_appearance.inc"
using namespace filament;
using filament::math::float3;
using filament::math::mat4f;


backend::BufferDescriptor upload(const void *bytes, std::size_t size) {
    void *copy = std::malloc(size);

    if (!copy)
        throw std::bad_alloc();
    std::memcpy(copy, bytes, size);

    return {copy, size, [](void *p, std::size_t, void *) {
                std::free(p);
            }};
}


}


struct RenderAdapter::Impl {
    Engine &engine;
    Scene &scene;
    Material *material{};
    Material *crystal_material{};
    Material *engraving_material{};
    Finish active_finish{Finish::Bronze};
    std::vector<std::pair<MaterialInstance *, MaterialInstance *>> cover_materials;
    std::vector<MaterialInstance *> finishes;
    std::vector<Texture *> textures;
    std::map<BodyId, ArborMount> mounts;
    std::vector<Dial> dials;
    bool antikythera{};
    Texture *blank{};


    Texture *engraving(const std::string &path) {
        std::ifstream f(path, std::ios::binary);
        std::string magic;
        unsigned w, h, maximum;

        if (!(f >> magic >> w >> h >> maximum) || magic != "P5" || maximum != 255 || w == 0 ||
            h == 0)
            throw std::runtime_error("invalid engraving asset: " + path);
        f.get();
        std::vector<unsigned char> data(std::size_t(w) * h);

        if (!f.read(reinterpret_cast<char *>(data.data()), data.size()))
            throw std::runtime_error("truncated engraving");
        auto *t = Texture::Builder()
                      .width(w)
                      .height(h)
                      .levels(0xff)
                      .sampler(Texture::Sampler::SAMPLER_2D)
                      .format(Texture::InternalFormat::R8)
                      .usage(Texture::Usage::SAMPLEABLE | Texture::Usage::GEN_MIPMAPPABLE |
                             Texture::Usage::UPLOADABLE)
                      .build(engine);
        void *copy = std::malloc(data.size());

        if (!copy)
            throw std::bad_alloc();
        std::memcpy(copy, data.data(), data.size());
        t->setImage(engine, 0,
                    backend::PixelBufferDescriptor(copy, data.size(), backend::PixelDataFormat::R,
                                                   backend::PixelDataType::UBYTE, 1, 0, 0, 0,
                                                   [](void *p, std::size_t, void *) {
                                                       std::free(p);
                                                   }));
        t->generateMipmaps(engine);
        textures.push_back(t);

        return t;
    }


    struct Object {
        utils::Entity entity;
        VertexBuffer *vertices;
        IndexBuffer *indices;
        Vec3 centre;
        std::optional<BodyId> body;
        double phase{};
        bool explode{};
        Vec3 local_offset;
        int group{2};
        bool casing{}, moon_phase{}, visible{true};
        int spiral_turns{};
        int sign{1};
        MaterialInstance *opaque{};
        bool crystal_only{};
        Quaternion frame;
        int motion_sign{1};
        std::optional<ShaftPresentation> shaft;
    };


    std::vector<Object> objects;


    MaterialInstance *finish(float3 color, float roughness, float metallic, float patina) {
        auto *m = material->createInstance();
        m->setParameter("baseColor", color);
        m->setParameter("roughness", roughness);
        m->setParameter("metallic", metallic);
        m->setParameter("patina", patina);
        m->setParameter("engraving", blank,
                        TextureSampler(TextureSampler::MinFilter::LINEAR_MIPMAP_LINEAR,
                                       TextureSampler::MagFilter::LINEAR));
        m->setParameter("engraved", 0.f);
        m->setParameter("surfaceKind", metallic < .5f ? 2.f : 0.f);
        m->setParameter("clean", 0.f);
        finishes.push_back(m);

        return m;
    }


    MaterialInstance *glass(float opacity, Texture *texture = nullptr) {
        auto *m = crystal_material->createInstance();
        m->setParameter("opacity", opacity);
        m->setParameter("engraved", texture ? 1.f : 0.f);
        TextureSampler sampler(TextureSampler::MinFilter::LINEAR_MIPMAP_LINEAR,
                               TextureSampler::MagFilter::LINEAR);
        sampler.setAnisotropy(8);
        m->setParameter("engraving", texture ? texture : blank, sampler);
        finishes.push_back(m);

        return m;
    }


    void add(const Mesh &mesh, MaterialInstance *finish, Vec3 centre,
             std::optional<BodyId> body = {}, double phase = 0, bool explode = false,
             Vec3 offset = {}, int group = 2, bool casing = false, bool moon = false,
             int spiral = 0, int sign = 1, bool crystal_only = false, Quaternion frame = {},
             int motion_sign = 1) {
        auto *vb = VertexBuffer::Builder()
                       .vertexCount(mesh.vertices.size())
                       .bufferCount(1)
                       .attribute(VertexAttribute::POSITION, 0, VertexBuffer::AttributeType::FLOAT3,
                                  offsetof(Vertex, position), sizeof(Vertex))
                       .attribute(VertexAttribute::TANGENTS, 0, VertexBuffer::AttributeType::FLOAT4,
                                  offsetof(Vertex, tangent), sizeof(Vertex))
                       .attribute(VertexAttribute::UV0, 0, VertexBuffer::AttributeType::FLOAT2,
                                  offsetof(Vertex, uv), sizeof(Vertex))
                       .build(engine);
        auto *ib = IndexBuffer::Builder()
                       .indexCount(mesh.indices.size())
                       .bufferType(IndexBuffer::IndexType::UINT)
                       .build(engine);
        vb->setBufferAt(engine, 0,
                        upload(mesh.vertices.data(), mesh.vertices.size() * sizeof(Vertex)));
        ib->setBuffer(engine,
                      upload(mesh.indices.data(), mesh.indices.size() * sizeof(std::uint32_t)));
        auto entity = utils::EntityManager::get().create();
        auto c = (mesh.maximum + mesh.minimum) / 2, h = (mesh.maximum - mesh.minimum) / 2;
        RenderableManager::Builder(1)
            .boundingBox(
                {{float(c.x), float(c.y), float(c.z)}, {float(h.x), float(h.y), float(h.z)}})
            .material(0, finish)
            .geometry(0, RenderableManager::PrimitiveType::TRIANGLES, vb, ib)
            .castShadows(true)
            .receiveShadows(true)
            .build(engine, entity);
        scene.addEntity(entity);
        objects.push_back({entity,
                           vb,
                           ib,
                           centre,
                           body,
                           phase,
                           explode,
                           offset,
                           group,
                           casing,
                           moon,
                           true,
                           spiral,
                           sign,
                           finish,
                           crystal_only,
                           frame,
                           motion_sign,
                           {}});
    }


    Impl(Engine &e, Scene &s, const Antikythera &t) : engine(e), scene(s) {
        material = Material::Builder().package(BRONZE_DATA, BRONZE_SIZE).build(engine);
        crystal_material = Material::Builder().package(CRYSTAL_DATA, CRYSTAL_SIZE).build(engine);
        engraving_material =
            Material::Builder().package(ENGRAVING_DATA, ENGRAVING_SIZE).build(engine);
        blank = Texture::Builder()
                    .width(1)
                    .height(1)
                    .levels(1)
                    .format(Texture::InternalFormat::R8)
                    .build(engine);
        auto *black = new unsigned char[1]{0};
        blank->setImage(engine, 0,
                        backend::PixelBufferDescriptor(black, 1, backend::PixelDataFormat::R,
                                                       backend::PixelDataType::UBYTE,
                                                       [](void *p, std::size_t, void *) {
                                                           delete[] static_cast<unsigned char *>(p);
                                                       }));
        textures.push_back(blank);
        auto *bronze = finish({.57f, .34f, .12f}, .33f, 1, .5f);
        auto *steel = finish({.23f, .25f, .28f}, .26f, 1, 0);
        auto *gold = finish({.72f, .47f, .19f}, .24f, 1, .15f);
        auto *wood = finish({.08f, .038f, .015f}, .62f, 0, 0);
        wood->setParameter("surfaceKind", 1.f);
        cover_materials.push_back({wood, glass(.04f)});
        mounts = t.mounts;
        dials = t.dials;
        antikythera = !dials.empty();

        if (antikythera) {
            build_antikythera(t, bronze, steel, gold, wood);

            return;
        }

        for (std::size_t i = 0; i < t.gears.size(); ++i) {
            const auto &g = t.gears[i];
            double phase = g.tooth_orientation;
            add(gear_mesh(g, {.00035}), bronze, g.centre, g.body, phase, true);
            // Fine front-face scale markings; purely visual geometry.
            double r = g.pitch_radius() - 2.3 * g.module;

            for (unsigned k = 0; k < g.teeth; ++k) {
                double a = 2 * std::numbers::pi * k / g.teeth;
                auto marker = box_mesh({.0007, .00018, .00004});
                add(marker, steel, g.centre, g.body, a + phase, true,
                    {r, 0, g.thickness / 2 + .000025});
            }
        }

        for (std::size_t i = 1; i < t.model.bodies().size(); ++i) {
            const auto &g = *std::find_if(t.gears.begin(), t.gears.end(), [&](const Gear &g) {
                return g.body == i;
            });
            add(cylinder_mesh(.0032, .067), steel, {g.centre.x, g.centre.y, -.008}, i);
            add(cylinder_mesh(.006, .003), gold, {g.centre.x, g.centre.y, .027}, i);
            add(cylinder_mesh(.007, .006), bronze, {g.centre.x, g.centre.y, -.034});
            add(box_mesh({.011, .070, .012}), wood, {g.centre.x, -.015, -.043});
        }
        add(box_mesh({.28, .015, .10}), wood, {-.015, -.054, -.010});
    }


    BodyId dial_body(const std::string &name) const {
        auto i = std::find_if(dials.begin(), dials.end(), [&](const Dial &d) {
            return d.name == name;
        });

        if (i == dials.end())
            throw std::runtime_error("missing dial: " + name);

        return i->body;
    }


    void build_antikythera(const Antikythera &t, MaterialInstance *bronze, MaterialInstance *steel,
                           MaterialInstance *gold, MaterialInstance *wood) {
        const auto lateral_frame = Quaternion::axis_angle({0, 1, 0}, std::numbers::pi / 2);
        const auto drive_mount = mounts.at(t.drive).centre;
        const Vec3 crank_centre{drive_mount.x + .0052, drive_mount.y, .0212};
        const auto shafts = shaft_geometry(t);
        const auto front_bores = cover_bores(t, shafts, true),
                   back_bores = cover_bores(t, shafts, false);
        auto *silver = finish({.65f, .68f, .71f}, .23f, 1, 0);
        auto *dark = finish({.016f, .021f, .024f}, .36f, .3f, 0);
        auto *front = finish({.40f, .235f, .085f}, .48f, 1, 0);
        front->setParameter("clean", 1.f);
        auto *back = finish({.40f, .235f, .085f}, .48f, 1, .30f);

        for (auto item : {std::pair{front, "front"}, std::pair{back, "back"}}) {
            auto *tex = engraving(std::string(MECHANICS_SCENE_ASSETS) + "/engravings/" +
                                  item.second + ".pgm");
            TextureSampler sampler(TextureSampler::MinFilter::LINEAR_MIPMAP_LINEAR,
                                   TextureSampler::MagFilter::LINEAR);
            sampler.setAnisotropy(8);
            item.first->setParameter("engraving", tex, sampler);
            item.first->setParameter("engraved", 1.f);
            cover_materials.push_back({item.first, glass(.06f)});
            auto *ink = engraving_material->createInstance();
            ink->setParameter("engraving", tex, sampler);
            finishes.push_back(ink);
            bool front_face = std::strcmp(item.second, "front") == 0;
            add(face_mesh(.184, .314, front_face), ink, {0, 0, front_face ? .0471 : -.0451}, {}, 0,
                true, {}, front_face ? 0 : 4, true, false, 0, 1, true);
            auto renderable = engine.getRenderableManager().getInstance(objects.back().entity);
            engine.getRenderableManager().setCastShadows(renderable, false);
            engine.getRenderableManager().setReceiveShadows(renderable, false);
        }
        add(perforated_plate_mesh(.184, .314, .002, front_bores), front, {0, 0, .044}, {}, 0, true,
            {}, 0, true);
        add(perforated_plate_mesh(.184, .314, .002, back_bores), back, {0, 0, -.044}, {}, 0, true,
            {}, 4, true);
        auto calendar = ring_mesh(.0713, .084, .0018);

        for (auto &v : calendar.vertices) {
            v.uv[0] = .5f + v.position[0] / .184f;
            v.uv[1] = .5f + v.position[1] / .314f;
        }
        add(calendar, front, {0, 0, .046}, {}, 0, true, {}, 0, true);
        // Wooden casing, bronze edge strips and corner fixings.
        for (int side : {-1, 1}) {
            if (side > 0)
                add(bored_plate_mesh(.10, .330, .008, {-crank_centre.z, crank_centre.y, 0}, .0021),
                    wood, {.096, 0, 0}, {}, 0, false, {}, 2, true, false, 0, 1, false,
                    lateral_frame);
            else
                add(box_mesh({.008, .330, .10}), wood, {side * .096, 0, 0}, {}, 0, false, {}, 2,
                    true);
            add(box_mesh({.184, .008, .10}), wood, {0, side * .161, 0}, {}, 0, false, {}, 2, true);

            for (int face : {-1, 1}) {
                int group = face > 0 ? 0 : 4;
                add(box_mesh({.204, .007, .008}), wood, {0, side * .165, face * .050}, {}, 0, true,
                    {}, group, true);
                add(box_mesh({.007, .337, .008}), wood, {side * .100, 0, face * .050}, {}, 0, true,
                    {}, group, true);

                for (int sy : {-1, 1}) {
                    add(cylinder_mesh(.0022, .0018), gold, {side * .086, sy * .151, face * .046},
                        {}, 0, true, {}, group, true);
                    add(box_mesh({.0022, .00025, .00015}), dark,
                        {side * .086, sy * .151, face * .047 * 1.015}, {}, .5, true, {}, group,
                        true);
                }
            }
        }

        for (int x : {-1, 1})
            for (int z : {-1, 1}) {
                add(box_mesh({.006, .328, .006}), dark, {x * .097, 0, z * .047}, {}, 0, false, {},
                    2, true, false, 0, 1, true);

                for (int y : {-1, 1})
                    add(box_mesh({.006, .006, .094}), dark, {x * .097, y * .161, 0}, {}, 0, false,
                        {}, 2, true, false, 0, 1, true);
            }

        for (std::size_t i = 0; i < t.gears.size(); ++i) {
            const auto &g = t.gears[i];
            auto appearance =
                std::find_if(std::begin(reference_appearance), std::end(reference_appearance),
                             [&](const ReferenceAppearance &a) {
                                 return g.name == a.name;
                             });

            if (appearance == std::end(reference_appearance))
                throw std::runtime_error("unknown visual wheel: " + g.name);
            const auto &d = *appearance;
            int group = d.layer <= 8 ? 1 : 3;
            add(gear_mesh(g, {.00016}), bronze, g.centre, g.body, g.tooth_orientation, true, {},
                group);
            double hub_radius = gear_hub_radius(t, shafts, g);
            double hub_bore = gear_hub_bore(t, shafts, g);
            auto hub = hub_bore ? ring_mesh(hub_bore, hub_radius, .0007)
                                : cylinder_mesh(hub_radius, .0007);
            add(hub, gold, {g.centre.x, g.centre.y, g.centre.z + g.thickness / 2 + .0005}, g.body,
                0, true, {}, group);
            // Hairline witness rings expose the tooth faces without changing mass.
            if (g.pitch_radius() > .006) {
                auto tick = box_mesh({g.module * .75, .00009, .00005});

                for (unsigned k = 0; k < g.teeth; ++k)
                    add(tick, steel, g.centre, g.body,
                        g.tooth_orientation + 2 * std::numbers::pi * k / g.teeth, true,
                        {g.pitch_radius() - 1.9 * g.module, 0, g.thickness / 2 + .000035}, group);
            }
        }

        for (const auto &[shaft_id, shaft] : shafts) {
            const auto &mount = mounts.at(shaft.body);
            auto c = mount.centre;
            c.z = (shaft.lower + shaft.upper) / 2;
            double length = shaft.upper - shaft.lower;
            auto mesh = shaft.inner_radius ? ring_mesh(shaft.inner_radius, shaft.radius, length)
                                           : cylinder_mesh(shaft.radius, length);
            add(mesh, steel, c, shaft.body);
            objects.back().shaft = present_shaft(t, shaft);
        }
        // Cover bearings occur only at the actual pointer outlets. The other
        // arbors terminate inside the case instead of meeting both covers.
        for (bool front_face : {true, false})
            for (const auto &bore : front_face ? front_bores : back_bores) {
                auto c = bore.centre;
                c.z = front_face ? .0453 : -.0453;
                add(ring_mesh(bore.radius, bore.radius + .00055, .0004), bronze, c, {}, 0, true, {},
                    front_face ? 0 : 4, true);
            }
        // The visible eccentric pin and slot sit on the same bodies as the law.
        const auto &coupling = t.model.pin_and_slots().front();
        auto pin = mounts.at(coupling.pin()).centre;
        pin.z = .0097;
        add(cylinder_mesh(.0008, .0014), silver, pin, coupling.pin(), 0, true,
            {coupling.pin_radius(), 0, 0}, 1);
        auto slot = mounts.at(coupling.slot()).centre;
        slot.z = .0095;

        for (int side : {-1, 1})
            add(box_mesh({.0105, .00045, .0006}), steel, slot, coupling.slot(), 0, true,
                {.00775, side * .0011, 0}, 1);
        const auto sun = dial_body("sun"), moon = dial_body("moon");
        const double sun_pointer_plane = pointer_plane(t, sun);
        const double moon_pointer_plane = pointer_plane(t, moon);
        // Match the reference's recognizable pointers, solar emblem and phase
        // ball on the Moon hand. Their transforms consume the same body states.
        add(pointer_mesh(.0825, .014, .0016, .00055, shafts.at(sun).inner_radius), gold,
            {0, 0, sun_pointer_plane}, sun, 0, true, {}, 0, true);
        auto *red = finish({.42f, .015f, .009f}, .12f, 0, 0);

        for (bool front_half : {false, true}) {
            add(hemisphere_mesh(.0032, front_half), gold, {0, 0, sun_pointer_plane}, sun, 0, true,
                {0, .050, .001}, 0, true);
            add(hemisphere_mesh(.0015, front_half), red, {0, 0, sun_pointer_plane}, sun, 0, true,
                {0, .076, .0015}, 0, true);
        }

        for (int k = 0; k < 12; ++k) {
            double ray = 2 * std::numbers::pi * k / 12;
            // Local offset is expressed before the ray's own rotation.
            add(pointer_mesh(.0024, 0, .0007, 0), gold, {0, 0, sun_pointer_plane}, sun,
                ray - std::numbers::pi / 2, true,
                {-.050 * std::cos(ray), .050 * std::sin(ray) + .0034, .001}, 0, true);
        }
        add(pointer_mesh(.068, .010, .0013, .00045, shafts.at(moon).inner_radius), silver,
            {0, 0, moon_pointer_plane}, moon, 0, true, {}, 0, true);
        add(cylinder_mesh(.0042, .0024), gold, {0, 0, sun_pointer_plane + .001}, sun, 0, true, {},
            0, true);
        add(hemisphere_mesh(.0043, true), silver, {0, 0, .047}, moon, 0, true, {0, .036, .0032}, 0,
            true, true);
        add(hemisphere_mesh(.0043, false), dark, {0, 0, .047}, moon, 0, true, {0, .036, .0032}, 0,
            true, true);

        for (const auto &d : dials) {
            if (d.name == "sun" || d.name == "moon" || d.name == "carrier")
                continue;
            int turns = d.name == "metonic" ? 5 : d.name == "saros" ? 4 : 0;
            double length = turns ? .071 : .0108;
            auto c = mounts.at(d.body).centre;
            c.z = back_pointer_plane(t, d);
            add(box_mesh({turns ? .0012 : .0008, length, .001}), gold, c, d.body, 0, true,
                {0, length / 2, 0}, 4, true);
            add(cylinder_mesh(.0026, .002), gold, {c.x, c.y, c.z - .002}, d.body, 0, true, {}, 4,
                true);

            if (turns)
                add(cylinder_mesh(.0018, .0015), silver, {c.x, c.y, -.050}, d.body, 0, true,
                    {0, .044, 0}, 4, true, false, turns, d.sign);
        }
        // The reference's side crank turns about +X, opposite the +Z angle
        // of arbor A. This is the reference's ideal right-angle display map.
        // Its shaft crosses the wall through the bore; the wheel and grip are
        // entirely outside the case throughout a revolution.
        auto side_part = [&](const Mesh &mesh, MaterialInstance *material, Vec3 local,
                             double phase = 0) {
            add(mesh, material, crank_centre, t.drive, phase, true, local, 1, false, false, 0, 1,
                false, lateral_frame, -1);
        };
        Vec3 pinion = drive_mount;
        pinion.z = .0264;
        add(gear_mesh({"drive pinion", t.drive, 20, .0005, .0018, 8800, pinion}, {.00008}), bronze,
            pinion, t.drive, 0, true, {}, 1);
        side_part(cylinder_mesh(.0062, .0016), bronze, {0, 0, .0019});

        for (int k = 0; k < 20; ++k) {
            double angle = 2 * std::numbers::pi * k / 20;
            side_part(box_mesh({.0008, .0009, .0011}), bronze, {0, .0052, .00095}, angle);
        }
        side_part(cylinder_mesh(.0016, .038), steel, {0, 0, .021});
        side_part(cylinder_mesh(.017, .007), gold, {0, 0, .042});
        side_part(ring_mesh(.0156, .0184, .0012), gold, {0, 0, .0455});
        side_part(cylinder_mesh(.0023, .013), gold, {0, .011, .051});

        for (bool half : {false, true})
            side_part(hemisphere_mesh(.0034, half), gold, {0, .011, .058});
        // A fixed bearing surrounds the shaft, just outside the bored wall.
        add(ring_mesh(.0018, .0042, .0012), bronze, {.1012, crank_centre.y, crank_centre.z}, {}, 0,
            false, {}, 2, true, false, 0, 1, false, lateral_frame);
    }


    ~Impl() {
        for (auto &o : objects) {
            scene.remove(o.entity);
            engine.destroy(o.entity);
            engine.destroy(o.vertices);
            engine.destroy(o.indices);
            utils::EntityManager::get().destroy(o.entity);
        }

        for (auto *f : finishes)
            engine.destroy(f);
        engine.destroy(material);
        engine.destroy(crystal_material);
        engine.destroy(engraving_material);

        for (auto *t : textures)
            engine.destroy(t);
    }
};


RenderAdapter::RenderAdapter(filament::Engine &e, filament::Scene &s, const Antikythera &t)
    : impl_(std::make_unique<Impl>(e, s, t)) {}


RenderAdapter::~RenderAdapter() = default;


void RenderAdapter::render_state(const PhysicalState &s, float explode, SceneView view) {
    auto &tm = impl_->engine.getTransformManager();

    for (auto &o : impl_->objects) {
        bool cutaway = impl_->antikythera && o.casing &&
                       (view == SceneView::Gearing ||
                        (view == SceneView::Theatre && explode > .001f && o.group == 2));
        bool visible = !cutaway && (!o.crystal_only || impl_->active_finish == Finish::Crystal);

        if (visible != o.visible) {
            if (visible)
                impl_->scene.addEntity(o.entity);
            else
                impl_->scene.remove(o.entity);
            o.visible = visible;
        }

        if (!visible)
            continue;
        double a = o.phase + (o.body ? o.motion_sign * s.hinged(*o.body).angle() : 0);
        auto p = o.centre, offset = o.local_offset;
        float axial_scale = 1;

        if (o.body && !impl_->mounts.empty()) {
            const auto &mount = impl_->mounts.at(*o.body);

            if (mount.carrier != 0) {
                auto xy = point_position(impl_->mounts, s, *o.body);
                p.x = xy.x;
                p.y = xy.y;
            }
        }

        if (o.shaft) {
            double lower = o.shaft->geometry.lower + (2 - o.shaft->lower_group) * explode;
            double upper = o.shaft->geometry.upper + (2 - o.shaft->upper_group) * explode;
            p.z = (lower + upper) / 2;
            axial_scale =
                float((upper - lower) / (o.shaft->geometry.upper - o.shaft->geometry.lower));
        } else if (o.explode) {
            if (impl_->antikythera)
                p.z += (2 - o.group) * explode;
            else if (p.z > 0)
                p.z += explode;
        }

        if (o.spiral_turns) {
            double turns = o.sign * s.hinged(*o.body).angle() / (2 * std::numbers::pi);
            double t = std::fmod(turns, double(o.spiral_turns));

            if (t < 0)
                t += o.spiral_turns;
            offset.y = .044 + .028 * t / o.spiral_turns;
        }
        p += o.frame.rotate(Quaternion::axis_angle({0, 0, 1}, a).rotate(offset));
        auto rotation = mat4f(filament::math::quatf{float(o.frame.w), float(o.frame.x),
                                                    float(o.frame.y), float(o.frame.z)}) *
                        mat4f::rotation(float(a), float3{0, 0, 1});

        if (o.moon_phase) {
            double phase = s.hinged(impl_->dial_body("moon")).angle() -
                           s.hinged(impl_->dial_body("sun")).angle();
            rotation = rotation * mat4f::rotation(float(std::numbers::pi + phase), float3{0, 1, 0});
        }
        tm.setTransform(tm.getInstance(o.entity),
                        mat4f::translation(float3{float(p.x), float(p.y), float(p.z)}) * rotation *
                            mat4f::scaling(float3{1, 1, axial_scale}));
    }
}


void RenderAdapter::set_roughness(float r) {
    impl_->finishes[0]->setParameter("roughness", r);
}


}


namespace mechanics::presentation {

void RenderAdapter::set_finish(Finish finish) {
    if (finish == impl_->active_finish)
        return;
    auto &manager = impl_->engine.getRenderableManager();

    for (const auto &o : impl_->objects) {
        auto material = o.opaque;
        auto pair = std::find_if(impl_->cover_materials.begin(), impl_->cover_materials.end(),
                                 [&](const auto &p) {
                                     return p.first == o.opaque;
                                 });

        if (pair == impl_->cover_materials.end())
            continue;

        if (finish == Finish::Crystal)
            material = pair->second;
        auto instance = manager.getInstance(o.entity);
        manager.setMaterialInstanceAt(instance, 0, material);
        manager.setCastShadows(instance, finish == Finish::Bronze);
        manager.setReceiveShadows(instance, finish == Finish::Bronze);
    }
    impl_->active_finish = finish;
}


}
