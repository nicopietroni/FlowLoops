# FlowLoops: Robustly Extracting Descriptive Curve Networks from Standard Triangle Meshes
Edward Su, Nico Pietroni, Nicholas Vining, Alla Sheffer <br/>
*SIGGRAPH ASIA 2026* <br/>

![alt text](teaser.jpg)

## Contents

- [Abstract](#abstract)
- [Data and download](#data)
- [Build](#build)
- [Usage](#usage)
- [Parameters](#parameters-settings-file-and-command-line)
- [Command-line options](#options)
- [Output files](#output-files)
- [Loop files](#loop-files)
- [Examples](#examples)
- [Batch scripts](#batch-scripts)

## Abstract
Sparse, descriptive networks of 3D curves can efficiently represent complex free-form shapes, and serve as both a useful design tool and a powerful compact shape representation. Despite their utility, extracting these descriptive curve networks from shapes described using standard representations such as triangular meshes remains a challenging and open problem. Previous approach for generating such networks required well-behaved, spiral-free, curvature-aligned, quad-dominant meshes as inputs, but these meshes are themselves challenging to generate reliably. We present FlowLoops, an algorithm for extracting descriptive, compact 3D curve networks from general triangular meshes.

We observe that descriptive curves are expected to align with the curvature field in anisotropic surface areas and smoothly extend into isotropic areas following approximately geodesic directions, and that the descriptiveness of a given curve network can be explicitly evaluated by using it to reconstruct a surface and measuring the difference between the reconstructed and input surfaces. We consequently cast the problem of extracting a descriptive curve network as one of tracing a minimal set of field-aligned curves across a smooth, curvature-aligned, branched covering of the surface. When placing the curves we achieve sparsity by maximizing the spacing between them while ensuring accurate reconstruction. We validate our approach by extracting descriptive curve networks from a wide range of challenging inputs, and demonstrate that our method produces curve networks that accurately reproduce the original input surface. We further compare our results against potential alternative demonstrating their generality and superior descriptive power.

**BibTex**
```
To be added
```

## Summary
This repository is the official repository of the paper *FlowLoops: Robustly Extracting Descriptive Curve Networks from Standard Triangle Meshes*. <br>
Currently this page is under development and changes addressing missing areas will be added shortly.

## Data
Complete output for four models is tracked in `data/sample/`, and two input meshes
for a first run are in `test_data/`. The complete dataset — results for all 125
models plus the input meshes that produced them — is published as release
assets; see Download.

See [`data/README.md`](data/README.md) for the per-model file layout.

## Download

| Asset | Size | Contents |
|---|---|---|
| [`flowloops-inputs.tar.gz`](https://github.com/nicopietroni/LoopWeaver/releases/latest/download/flowloops-inputs.tar.gz) | 50 MB | the 125 input triangle meshes |
| [`flowloops-results.tar.gz`](https://github.com/nicopietroni/LoopWeaver/releases/latest/download/flowloops-results.tar.gz) | 598 MB | curve networks, surfaced meshes, cross fields, timings, screenshots |

```bash
curl -LO https://github.com/nicopietroni/LoopWeaver/releases/latest/download/flowloops-inputs.tar.gz
curl -LO https://github.com/nicopietroni/LoopWeaver/releases/latest/download/flowloops-results.tar.gz
```

> **Cloning:** earlier revisions of this repository tracked the full 1.5 GB
> dataset, so those blobs remain in the git history and a plain `git clone`
> still downloads them. To skip them:
>
> ```bash
> git clone --depth 1 --filter=blob:none https://github.com/nicopietroni/LoopWeaver.git
> ```

## Build

**Requirements**

- CMake ≥ 3.16
- A C++20 compiler
- OpenGL, GLEW, GLFW 3
- [TracingFieldLib](https://github.com/nicopietroni/TracingFieldLib) (header
  only), downloaded separately from its library page — see below

All the other third-party dependencies (Eigen, libigl, Dear ImGui, Triangle,
Curve-Surfacing-Core) are vendored under `external/`. See
[`external/README.md`](external/README.md) for their upstream sources, pinned
versions and licenses.

Verified on macOS 26 (Apple Silicon) with Apple clang 21 and CMake 4.3:

```bash
brew install cmake glew glfw
```

The source carries a non-Apple OpenGL path, so Linux should work, but it has
not been tested. The dependencies there would be:

```bash
sudo apt install cmake build-essential libglew-dev libglfw3-dev libglu1-mesa-dev
```

**TracingFieldLib**

TracingFieldLib is not included in this repository. Download it from
[github.com/nicopietroni/TracingFieldLib](https://github.com/nicopietroni/TracingFieldLib)
and place it next to LoopWeaver:

```
<parent folder>/
├── TracingFieldLib/       <- downloaded from the library page
│   └── include/
└── LoopWeaver/            <- this repository
    ├── external/
    └── loopweaver/
```

CMake looks for `../TracingFieldLib` by default; if it is somewhere else, pass
`-DTRACINGFIELDLIB_DIR=<path>` when configuring. Only its `include/` folder is
used (its bundled `external_lib/` is not needed). The lookup table
`include/Lut.txt` is read at run time from its absolute path, so do not move
TracingFieldLib after building.

**Build**

```bash
git clone https://github.com/nicopietroni/TracingFieldLib.git
git clone https://github.com/nicopietroni/LoopWeaver.git
cd LoopWeaver
cmake -S . -B build
cmake --build build -j8
```

This defaults to a Release build. Pass `-DCMAKE_BUILD_TYPE=Debug` for
debugging — expect an order-of-magnitude slowdown in the solver loops.
Other options: `-DENABLE_SANITIZER=ON` for ASan/UBSan, and
`-DENABLE_NATIVE_ARCH=ON` to tune Release for the local CPU (faster, but the
resulting binary is not portable to other machines).

Do **not** substitute a system Eigen. The vendored Eigen 3.4.0 is the version
this code and the vendored libigl were developed against; Eigen 5.x will not
compile.

## Usage

```
./build/loop_weaver mesh.obj [mesh.field] [options]
```

Without `-batch` the GUI opens with the mesh loaded and the options applied.
With `-batch` the whole pipeline runs (symmetry cut, cleaning, cross field,
decomposition, relaxation, final reconstruction), every output is saved in
the folder of the input mesh, and the program quits.

Running `loop_weaver` without arguments prints the list of options.

```bash
./build/loop_weaver test_data/ellipse.obj
./build/loop_weaver test_data/ellipse.obj -batch
```

Batch mode still requires a display (the OpenGL window is hidden).

## Parameters: settings file and command line

The parameters are set in three layers, each overriding the previous one:

1. the compiled defaults;
2. the settings file `loopweaver_settings.txt` next to the executable. If it
   is missing it is written with the compiled defaults; delete it to write it
   again (for example after an update that changed the defaults). Every
   parameter of the GUI is in this file, one per line, `name value  # comment`;
3. the command line options below.

`-settings <file>` reads another settings file instead of
`loopweaver_settings.txt`. The `<name>_settings.txt` saved with every result
has the same format, so a run can be repeated with
`-settings mesh_settings.txt`.

The `-x` / `-no_x` pairs switch an option on or off regardless of the
settings file.

## Options

### Input and run

| Option | Description |
|---|---|
| `mesh.obj` | input triangle mesh (non-manifold elements are split on load) |
| `mesh.field` | optional cross field of the mesh (given after the mesh); without it the field is computed from the curvature |
| `-batch` | process, save everything and quit |
| `-saveminimal` | with `-batch`: save only the loops (`name.path`) and `name_settings.txt` |
| `-saveminimal-batch` | same as `-batch -saveminimal` |
| `-settings <file>` | settings file to use instead of `loopweaver_settings.txt` |

### Decomposition

| Option | Default | Description |
|---|---|---|
| `-symm` / `-no_symm` | off | cut the mesh with the symmetry plane x=0, decompose one half and mirror the result |
| `-angle <deg>` | 50 | sharp features angle (dihedral); 180: no sharp features |
| `-split` / `-no_split` | off | split the paths at the crossings when removing them at the end |
| `-complete_features` / `-no_complete_features` | off | complete all the sharp features with paths |
| `-dynamic` / `-no_dynamic` | on | dynamic update: retrace the candidates after every insertion |
| `-relax` / `-no_relax` | on | relaxation at the end: moves the paths to spread them (graph distances from the other paths, the borders and the sharp features), then tries to remove paths and relaxes again |

### Patch conditions

| Option | Default | Description |
|---|---|---|
| `-error <ratio>` | 0.02 | loop reconstruction condition, max distance of the reconstructed patch (× bounding box diagonal); also switches the condition on |
| `-no_error` | | no loop reconstruction condition |
| `-normal_error <deg>` | 30 | max normal error of the reconstruction (on a fraction of the faces, `normal_angle_error_percent`, 0.5); also switches it on |
| `-no_normal` | | reconstruction checked on the distance only |
| `-error_setup <0..3>` | | preset of the reconstruction errors (as the old version): 0 = 0.02 / 30° / 0.2, 1 = 0.03 / 40° / 0.3, 2 = 0.04 / 50° / 0.5, 3 = 0.05 / 60° / 0.6 (distance ratio / normal angle / percentile); a negative value switches the condition off |
| `-side_angle <deg>` | 120 | max turning of a patch side (sum of the 3D angles along the side); also switches the condition on |
| `-no_side` | | no side curvature condition |
| `-side_smooth <n>` | 10 | Taubin steps on the side polyline before measuring its angle (removes the zig-zag along the mesh edges, keeps the real curvature); 0: none |
| `-bezier <percent>` | 2 | max error of the quadratic Bézier fitted on each side (percent of the bounding box diagonal); also switches the condition on |
| `-no_bezier` | | no Bézier error condition |
| `-gauss <deg>` | off (90) | developability: max total absolute Gaussian curvature of a patch (sum of the angle defects of its interior vertices); also switches the condition on |
| `-no_gauss` | | no Gaussian curvature condition |
| `-gauss_smooth <n>` | 5 | diffusion steps of the signed angle defect before taking the absolute value (removes the tessellation noise) |

### Surfaces

| Option | Default | Description |
|---|---|---|
| `-thinplate` / `-no_thinplate` | off | thin-plate only surfaces, both in the reconstruction condition and in the final reconstruction |
| `-subsampl <n>` | 1 | subsampling of the paths in the reconstruction condition |

Unknown options are reported and ignored.

## Output files

With `-batch` (or *Save All* in the GUI), in the folder of the input mesh
`name.obj` (wherever `loop_weaver` is launched from):

| File | Content |
|---|---|
| `name.path` | the loops independent from the mesh: the points, then the loops as point indices (format below) |
| `name.path_embed` | the same loops as sequences of vertex indices of `name_remeshed.obj` (the old `.path`) |
| `name_remeshed.obj` | the processed mesh the paths refer to (cleaned, refined; with symmetry the mirrored whole mesh) |
| `name_edge.obj` | the loops as an edge mesh |
| `name_solved.obj` | the final reconstructed surface |
| `name.field` | the cross field used |
| `name_timings.txt` | field, tracing and surfacing times, and the total length of the loops |
| `name_settings.txt` | all the parameters of the run (settings file format, can be passed back with `-settings`) |

The exchange files of the surfacing solver (`.curve`, `.cycle`,
`.normalcurve`, `.feat`, `.curve_types`) are deleted at the end. Earlier versions
kept them and also saved `_config.txt` and `_original.png` /
`_boundaries.png` screenshots, which is why `data/` contains those files.

With `-batch -saveminimal` (or *Save Minimal* in the GUI) only `name.path`
and `name_settings.txt` are saved.

### Loop files

Both loop files list the same loops in the same order: first the loops of
the decomposition, then one closed loop for each border of the mesh. Each
loop starts with a header line:

| Header | Loop |
|---|---|
| `P <i>` | a loop of the decomposition |
| `P <i> S` | a loop lying on the sharp features (all its edges are sharp feature edges) |
| `P <i> B` | a border of the mesh (one closed loop for each border) |

`name.path` is independent from the mesh: first all the points used by the
loops (`V <n>`, then `n` lines `x y z`; a point shared by several loops is
written once), then the loops, each one as its header followed by one point
index per line (0-based, in the `V` list):

```
V 5
x0 y0 z0
x1 y1 z1
x2 y2 z2
x3 y3 z3
x4 y4 z4
P 0
0
1
2
P 1 S
3
1
4
3
```

A closed loop repeats its first point at the end (loop 1 above).

`name.path_embed` has the same loops, each header followed by one vertex
index of `name_remeshed.obj` per line (no `V` list); a closed loop repeats
its first vertex at the end.

## Examples

```bash
# all the defaults (settings file)
./build/loop_weaver model.obj -batch

# symmetric model, sharp features at 45 degrees, paths subsampled
./build/loop_weaver model.obj -batch -symm -angle 45 -subsampl 2

# no sharp features, no dynamic update, thin-plate surfaces
./build/loop_weaver model.obj -batch -angle 180 -no_dynamic -thinplate

# looser reconstruction, developable patches
./build/loop_weaver model.obj -batch -error_setup 2 -gauss 60

# repeat a previous run
./build/loop_weaver model.obj -batch -settings model_settings.txt

# only the loops and the settings
./build/loop_weaver model.obj -batch -saveminimal
```

## Batch scripts

The four scripts `run_weaver_{features,no_features}_{symm,no_symm}.sh` run
`loop_weaver -batch` on all the `.obj` of a folder:

```bash
./run_scripts/run_weaver_features_symm.sh <folder> [extra loop_weaver options]
```

| Script | Options |
|---|---|
| `run_weaver_features_symm.sh` | `-symm -angle 45 -subsampl 2` |
| `run_weaver_features_no_symm.sh` | `-no_symm -angle 45 -subsampl 2` |
| `run_weaver_no_features_symm.sh` | `-symm -angle 180 -subsampl 2` |
| `run_weaver_no_features_no_symm.sh` | `-no_symm -angle 180 -subsampl 2` |

The results of each mesh are saved in `<folder>`, next to the mesh (the
processed meshes are then moved to `<folder>/done`, their results stay in
`<folder>`).
The extra options after the folder are passed to every run (for example
`-no_dynamic -thinplate`, or `-saveminimal` to save only the loops). Each mesh has a timeout of 1800 s, and every run (options, success,
error, timeout, time) is logged in `timeouts.txt`.

## Support

In case you have technical issues with the project, please raise an issue on GitHub.
