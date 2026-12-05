# Third party components

Dependencies are fetched into `.deps` and excluded from the project source tree.

| Component | Use | License and upstream |
|---|---|---|
| Filament 1.77.2 | Prebuilt rendering runtime and asset tools | Apache 2.0; [repository](https://github.com/google/filament). |
| Filament ImGuiHelper and uiBlit material | Matching native sample GUI adapter | Apache 2.0; original source notices retained. |
| Dear ImGui bundled with Filament 1.77.2 | Desktop controls | MIT; `.deps/imgui/LICENSE.txt`. |
| SDL2 | Window and input | zlib; [repository](https://github.com/libsdl-org/SDL). |
| Eigen 3.4.0 | Test oracle only | MPL 2.0; [repository](https://gitlab.com/libeigen/eigen). |
| pybind11 | Optional Python bindings | BSD style; [repository](https://github.com/pybind/pybind11). |
| Roboto sample font | Viewer text | License retained in Filament's `bin/assets/fonts/Roboto-License.txt`. |

The viewer uses the lightroom environment distributed with Filament's native
sample assets. Keep the upstream distribution and associated notices when
redistributing binaries or assets. No Eigen code is linked into the production
physics core, viewer or Python module.

The offline plate-generation script uses Pillow (HPND) and the local macOS
Georgia font. The font is not copied into this project. Pillow is not a native
runtime or core dependency. The wheel specification and Greek inscriptions
come from the user-supplied HTML reference.
