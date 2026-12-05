# Classical Mechanics

This is the independent acoustics experiment on Git branch
`experiment/elastic-acoustics`. The original project remains in
`../classical-mechanics`; this repository's `main` preserves the copied baseline.
See [the elastic/acoustic experiment](docs/acoustics-experiment.md) for its
physical model, scope, sources and verification.

```sh
cd classical-mechanics-acoustics
./machina view --view gearing --finish crystal
```

The viewer generates live scene audio from a reduced elastic mesh model and a
metal cover's vibration. Pause freezes motion and sound; Reset clears both;
Mute and Sound volume affect playback only. Crank speed, torque and time scale
affect the evolved scene and its sound. Use `--silent` to run without audio.
The independent struck-plate experiment remains available as `./machina acoustic`.
Build the viewer with `cmake --preset desktop`, `cmake --build --preset desktop`,
and verify it with `ctest --preset desktop`. This is an experimental one-way
coupling, with simplified tooth beams and supports, not a calibrated sound
reconstruction or a full tooth contact solver.

A standalone C++20 mechanics library and native Filament/Metal application.
The default model is the complete gear specification from *Machina
Antikytherensis — a theatre of gears*: 35 wheels, 20 arbors, 18 ideal gear
meshes and a carried eccentric pin-and-slot coupling. The four-wheel compound
train remains available as a smaller benchmark. The original HTML is unchanged.

Physical objects and laws, numerical evolution, mechanism definitions and
presentation have separate interfaces. Gear motion and lunar speed variation
come from constrained dynamics. A sampled crank controller applies limited
physical torque; it never assigns the gear positions or velocities.

## Build and run

Run from Terminal with the supplied entry point:

```sh
cd classical-mechanics-acoustics
./machina view                         # Native rendering window
./machina view --view gearing          # Inspect the gears
./machina view --view front --finish crystal  # Transparent covers and case
./machina simulate > motion.csv        # Physics only, no window
./machina --help
```

The launcher also works by absolute path from any working directory. CSV and
screenshot output paths are relative to the calling terminal's directory.
`simulate` uses the desktop executable if built, or the core-only build.

On this Mac, CMake, Ninja, SDL2 and pybind11 are installed. For another Apple
Silicon Mac, install them with `brew install cmake ninja sdl2 pybind11`.
Python 3.12 or newer is required by the dependency bootstrap script.

```sh
cd classical-mechanics-acoustics
python3 scripts/bootstrap.py --eigen --viewer
cmake --preset desktop
cmake --build --preset desktop
ctest --preset desktop
./build/mechanics_viewer
```

You can also double-click `Run Viewer.command`. Dependencies download into
`.deps`. Filament 1.77.2 is prebuilt; its matching `matc` compiles the materials.
The bootstrap verifies the Filament and Eigen archive checksums. The viewer
currently targets macOS arm64 and Metal, and loads assets from this checkout.

Select **Theatre**, **Gearing**, **Front dials** or **Rear dials**. Drag outside
the controls to orbit, **Shift + drag** to translate the camera, and scroll to zoom.
**Recenter camera** restores the selected view. You can orbit above and below
the mechanism; there is no floor or display plinth. Adjust the exploded spacing to inspect
the wheel planes. The exploded theatre hides the central wooden walls as a
cutaway. Pause, step, reset, choose an integrator, change the crank speed or
applied torque, and adjust bronze roughness and camera exposure. Space pauses; Escape
closes. Disabling the crank motor lets the mechanism coast under the selected
loads. Its speed setting is a controller target, not a prescribed motion.
Select **Bronze** or **Crystal** under Finish. Crystal makes the covers and case
transparent while keeping the gears metallic. The front plate and calendar ring
have a clean metal finish with engraved markings. **Sunlight** controls the warm
directional light's intensity, azimuth and altitude.

Evolution runs at a fixed 1/240 second step independently of frame frequency.
The displayed calendar days count revolutions of the solar pointer; they are
not the simulation's elapsed seconds. The solver carries unwrapped angles.
The rear spiral followers reset to the inner track at each complete spiral
cycle, as a display convention.

Native framebuffer captures:

```sh
./build/mechanics_viewer --frames 60 --paused --view front --screenshot output/front.ppm
./build/mechanics_viewer --frames 60 --paused --view back --screenshot output/back.ppm
./build/mechanics_viewer --frames 180 --view gearing --screenshot output/gearing.ppm
./build/mechanics_viewer --frames 60 --paused --view theatre --screenshot output/theatre.ppm
./machina view --frames 60 --paused --advance 1.5 --view front --finish crystal --screenshot output/crystal-front.ppm
sips -s format png output/front.ppm --out output/front.png
```

`--advance` evolves the physical mechanism before drawing the first frame,
using the same limited-torque crank controller as the interactive viewer.

The scene includes bronze gears, beveled teeth, shafts, a wooden or crystal case,
Greek inscriptions, an Egyptian calendar ring, Metonic and Saros spirals,
minor dials, live pointers, a Sun emblem with rays and a Moon phase ball on the
lunar hand. The readings panel shows solar and lunar zodiac positions, the
Egyptian date, lunar phase and illumination, Metonic month, Games year,
Callippic cycle, Saros cell and Exeligmos correction. These observations read
the evolved physical state. Filament supplies image-based
lighting, directional shadows, ambient occlusion, bloom and ACES tone mapping.
The native materials and camera are independently tuned; this is not a claim
of pixel-for-pixel equality with the HTML renderer.

The crank is mounted on the right side, following the HTML's ideal right-angle
display mapping from arbor A. Its shaft passes through a bored side wall and a
fixed bearing; the external wheel and grip clear the case throughout rotation.
The crank assembly is presentation geometry, not a separate simulated body.
Each arbor's visible shaft spans its own wheels and pointer attachments.
Internal shafts end inside the covers; only the pointer shafts pass through
front or rear bearing openings. Coaxial arbors use nested tubes. In exploded
views, shaft spans follow the displaced attachments.

## Run without graphics

```sh
python3 scripts/bootstrap.py --eigen
cmake --preset core
cmake --build --preset core
ctest --preset core
./build-core/mechanics_demo > antikythera-motion.csv
./build-core/mechanics_demo --demo > compound-motion.csv
```

Both experiments apply constant physical torque. The production core has no
external numerical library dependency. Eigen is used only in the oracle test;
disable that test with `-DMECHANICS_EIGEN_ORACLE=OFF` if needed. The native viewer
also accepts `--demo` for the four-wheel scene.

## Python experiments

```sh
PYTHONPATH=build python3 python/antikythera.py > output/antikythera.csv
PYTHONPATH=build python3 python/experiment.py > output/compound.csv
```

`Antikythera()` constructs a mechanism object containing its physical model,
initial state and gear definitions. Python exposes the same C++ aggregates and
`evolve_step` methods. A user-defined oscillator is in `tests/python_smoke.py`.
`read_astronomy(train, state)` exposes the same dial observations in Python;
`python/antikythera.py` includes longitudes and lunar illumination in its CSV.
Assign complete lists to vector properties: editing a retrieved Python list
does not change its C++ owner. Do not mutate objects concurrently during an
evolution call.

## Architecture and physical scope

| CMake target | Responsibility |
|---|---|
| `mechanics_core` | Physical objects, laws, state, validation and observations. |
| `mechanics_numerics` | Hand-written algebra, constraint formulation, integration and impact events. |
| `mechanics_gears` | Gear definitions, compound benchmark and Antikythera model. |
| `mechanics_render_adapter` | Visual geometry, materials and read-only state-to-scene mapping. |
| `mechanics_viewer` | Native application, sampled crank controller, SDL2 and Dear ImGui. |
| `mechanics_tests` | Analytic benchmarks, nonlinear conservation/convergence and astronomical ratios. |
| `mechanics_algebra_oracle` | Eigen comparisons confined to verification. |
| `classical_mechanics` | Optional Python bindings. |

Implemented objects: free spatial rigid bodies, gravity, applied forces and
torques, axial rotating bodies, torsional springs, viscous bearings, ideal
external gear meshes with carriers, radial pin-and-slot interactions and
angular stops with restitution. Axial mechanisms have prescribed supports.
The carried wheels contribute orbital inertia to the carrier.

The small benchmark uses solid disk inertias. Antikythera uses the reference's
explicit inertia approximation: disk moments, reduced mass and moment for
spoked wheels, a small arbor moment, and carried-wheel orbital inertia. These
are physical parameters independent of decorative rendering; changing a
material or visual roughness does not alter them.

Velocity Verlet uses SHAKE/RATTLE constraint enforcement for nonlinear rotary
geometry; symplectic Euler is also available. Free spatial rotation uses
principal-axis Hamiltonian splitting. Angular impacts are resolved within the
rotary drift subflow. The solver requires independent constraint rows and
reports singularity or nonconvergence explicitly.

The case and rendered part surfaces do not participate in collision detection.
The solver handles the declared gear constraints, pin-and-slot interaction and
angular stops; it cannot prevent a rendered part from crossing the case.
General spatial joints, resolved tooth contact, backlash, Coulomb friction
and escapements remain unimplemented. The current event solver rejects models
that combine nonlinear pin-and-slot constraints with angular stops. The
implemented ideal gears are physical rolling constraints, not tooth collision
models. The Saros inscriptions follow the reference's computed example eclipse
cells; they are not an archaeological transcription or a calibrated ephemeris.
The HTML's editable workshop, other mechanism presets, multilingual interface
and breakage controls have not yet been ported to the native viewer.

Read [the architecture](docs/architecture.md) and
[the theoretical references](docs/references.md).

## Reference data and engraved assets

`assets/antikythera-reference.json` records the original specification,
geometry, tooth phases, physical inertia estimates and inscriptions. It is
checked into the source tree. The native program does not execute JavaScript.
To regenerate the static aggregates after intentionally changing the reference:

```sh
node scripts/export_reference.mjs '../Machina Antikytherensis — a theatre of gears.html' assets/antikythera-reference.json
python3 scripts/generate_reference.py
python3 scripts/engrave_plates.py
```

The last step uses Pillow and macOS's Georgia font to rasterize the Greek
engraving masks. It is an offline development operation; the viewer reads
checked PGM assets and has no Python, font-rasterization or browser dependency.
The font file is not redistributed.

## Verification

```sh
cmake --preset sanitizers
cmake --build --preset sanitizers
ctest --preset sanitizers
```

The physics suite includes constant torque, ballistic motion, oscillator
convergence and bounded energy, spatial rigid-body momentum, reflected gear
inertia, carrier momentum, viscous decay, repeated impacts, transmitted
impulses, coupled springs and failure contracts. Nonlinear tests check the
Cartesian pin-in-slot geometry over many revolutions, bounded energy and
second-order convergence. Full-train tests verify 19-year Metonic, 76-year
Callippic, four-year Games, Saros and Exeligmos ratios, and the circular limit
of 254 sidereal lunar turns in 19 years.
Astronomical observations are checked at new, full, quarter and crescent phases,
including negative-angle calendar wrapping and observation immutability.
The oracle compares 400 seeded systems
and quaternion/tensor operations against Eigen. Python tests cover both
mechanisms and custom physical objects.
The viewer's geometry test checks that the shaft opening has no cap across it,
that the wall winding encloses the expected volume, and that the shaft fits
through the opening with clearance.
It also checks the complete train's internal shaft clearance, coaxial tube
separation, wheel attachments and all six cover bearing openings.

Third-party notices are in [THIRD_PARTY.md](THIRD_PARTY.md).
