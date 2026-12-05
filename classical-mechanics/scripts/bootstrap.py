#!/usr/bin/env python3
"""Fetch pinned dependencies locally. Filament runtime and matc share a release."""
import argparse
import concurrent.futures
import hashlib
from pathlib import Path
import platform
import tarfile
import urllib.request

ROOT = Path(__file__).resolve().parents[1]
DEPS = ROOT / ".deps"
TAG = "v1.77.2"
SOURCE = f"https://raw.githubusercontent.com/google/filament/{TAG}"


def fetch(url, destination, checksum=None):
    destination.parent.mkdir(parents=True, exist_ok=True)
    if not destination.exists():
        request = urllib.request.Request(url, headers={"User-Agent": "ClassicalMechanics/0.1"})
        with urllib.request.urlopen(request, timeout=120) as response:
            data = response.read()
        destination.write_bytes(data)
    if checksum and hashlib.sha256(destination.read_bytes()).hexdigest() != checksum:
        raise RuntimeError(f"Checksum mismatch: {destination}")
    return destination


def unpack(archive):
    with tarfile.open(archive) as bundle:
        bundle.extractall(DEPS, filter="data")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--eigen", action="store_true")
    parser.add_argument("--viewer", action="store_true")
    args = parser.parse_args()
    if args.eigen:
        archive = fetch("https://gitlab.com/libeigen/eigen/-/archive/3.4.0/eigen-3.4.0.tar.gz",
                        DEPS / "eigen-3.4.0.tar.gz",
                        "8586084f71f9bde545ee7fa6d00288b264a2b7ac3607b974e54d13e7162c1c72")
        if not (DEPS / "eigen-3.4.0/Eigen/Dense").exists():
            unpack(archive)
        print("Eigen 3.4.0 ready (verification only)")
    if args.viewer:
        if platform.system() != "Darwin" or platform.machine() != "arm64":
            raise RuntimeError("This initial viewer build is configured for macOS arm64")
        archive = fetch(f"https://github.com/google/filament/releases/download/{TAG}/filament-{TAG}-mac.tgz",
                        DEPS / f"filament-{TAG}-mac.tgz",
                        "8ed807b398b7a7146a5c3d0800c183b8b7091b0654c405f6a3590e2101a97508")
        if not (DEPS / "filament/bin/matc").exists():
            unpack(archive)
        jobs = [("libs/filagui/include/filagui/ImGuiHelper.h", "filagui/include/filagui/ImGuiHelper.h"),
                ("libs/filagui/src/ImGuiHelper.cpp", "filagui/ImGuiHelper.cpp"),
                ("libs/filagui/src/materials/uiBlit.mat", "filagui/uiBlit.mat"),
                ("LICENSE", "filagui/LICENSE")]
        imgui = ["imgui.h", "imgui.cpp", "imgui_draw.cpp", "imgui_widgets.cpp", "imgui_tables.cpp",
                 "imgui_internal.h", "imconfig.h", "imstb_rectpack.h", "imstb_textedit.h",
                 "imstb_truetype.h", "LICENSE.txt", "backends/imgui_impl_sdl2.cpp", "backends/imgui_impl_sdl2.h"]
        jobs += [(f"third_party/imgui/{p}", f"imgui/{p}") for p in imgui]
        with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:
            futures = [pool.submit(fetch, f"{SOURCE}/{src}", DEPS / dst) for src, dst in jobs]
            for future in futures:
                future.result()
        print(f"Filament {TAG} prebuilt runtime, matching tools, ImGui and sample adapter ready")


if __name__ == "__main__":
    main()
