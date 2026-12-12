# Flowloops

Flowloops (`loop_weaver`) decomposes a triangle mesh into patches bounded by
loops traced on a curvature cross field, and reconstructs the surface from
the loops (Curve-Surfacing-Core).

```
loop_weaver mesh.obj [mesh.field] [options]
```

Without `-batch` the GUI opens; with `-batch` the whole pipeline runs, the
results are saved and the program quits. All the options, the settings file
and the batch scripts are described in
[README_commandline.md](README_commandline.md).

## Output files

Saved in the folder of the input mesh `name.obj`:

| File | Content | `-saveminimal` |
|---|---|---|
| `name.path` | the loops independent from the mesh: the points, then the loops as point indices | yes |
| `name.path_embed` | the same loops as vertex indices of `name_remeshed.obj` | |
| `name_settings.txt` | all the parameters of the run (can be passed back with `-settings`) | yes |
| `name_remeshed.obj` | the processed mesh the `.path_embed` indices refer to | |
| `name_edge.obj` | the loops as an edge mesh | |
| `name_solved.obj` | the final reconstructed surface | |
| `name.field` | the cross field used | |
| `name_timings.txt` | field, tracing and surfacing times, total length of the loops | |

In the GUI, *Save All* saves all the files, *Save Minimal* only `name.path`
and `name_settings.txt`.

## Loop files

Both loop files list the same loops in the same order: first the loops of
the decomposition, then one closed loop for each border of the mesh. Each
loop starts with a header line `P <i>`, followed by a mark:

- no mark: a loop of the decomposition;
- `S`: a loop lying on the sharp features;
- `B`: a border of the mesh.

`name.path` is independent from the mesh: first all the points used by the
loops (`V <n>`, then `n` lines `x y z`; a point shared by several loops is
written once), then the loops, each one as its header followed by one point
index per line (0-based, in the `V` list). A closed loop repeats its first
point at the end.

In `name.path_embed` the header is followed by one vertex index of
`name_remeshed.obj` per line; a closed loop repeats its first vertex at the
end.
