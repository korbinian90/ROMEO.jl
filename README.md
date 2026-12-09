# ROMEO Unwrapping

[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://korbinian90.github.io/ROMEO.jl/dev)
[![Build Status](https://github.com/korbinian90/ROMEO.jl/workflows/CI/badge.svg)](https://github.com/korbinian90/ROMEO.jl/actions/workflows/ci.yml)
[![Codecov](https://codecov.io/gh/korbinian90/ROMEO.jl/branch/master/graph/badge.svg)](https://codecov.io/gh/korbinian90/ROMEO.jl)

Please cite [ROMEO](https://onlinelibrary.wiley.com/doi/10.1002/mrm.28563) if you use it!

## Getting Started

This repository contains ROMEO 3D/4D unwrapping on arrays and a command line interface for MR data in NIfTI format.  
A compiled command line tool is available under [ROMEO](https://github.com/korbinian90/ROMEO) (windows and linux executables; does not require a Julia installation) and otherwise, for opening NIfTI files in Julia [NIfTI.jl](https://github.com/JuliaIO/NIfTI.jl) or [MriResearchTools.jl](https://github.com/korbinian90/MriResearchTools.jl) can be helpful.

### Usage - command line

Install Julia 1.9 or newer (https://julialang.org)  
Copy the file [romeo.jl](https://github.com/korbinian90/ROMEO.jl/blob/master/romeo.jl) from this repository to a convenient location. An alias for `romeo` as `julia <path-to-file>/romeo.jl` might be useful.

```bash
    $ julia <path-to-file>/romeo.jl phase.nii -m mag.nii -t [2.1,4.2,6.3] -o results
```

On the first run, the dependencies will be installed automatically.

For an extended explanation of the command line interface see [ROMEO](https://github.com/korbinian90/ROMEO)  

### Usage - Julia

```julia
using ROMEO
unwrapped = unwrap(phasedata3D; mag=magdata3D)
```

or via MriResearchTools:

```julia
using MriResearchTools
phase4D = readphase("Phase.nii") # 4D phase in NIfTI format
unwrapped = unwrap(phase4D; TEs=[4,8,12])
```

### Function Reference
https://korbinian90.github.io/ROMEO.jl/dev

## Different Use Cases
### Multi-Echo
If multi-echo data is available, supplying ROMEO with multi-echo information should improve the unwrapping accuracy. The same is true for magnitude information.

### Phase Offsets
If the multi-echo data contains **large phase offsets** (phase at echo time zero), default template unwrapping might fail. Setting the `individual-unwrapping` flag is a solution, as it performs spatial unwrapping for each echo instead. The computed B0 map is not corrected for remaining phase offsets.

For proper handling, the phase offsest can be removed using `mcpc3ds` from `MriResearchTools`. This works for monopolar and bipolar data, already combined or uncombined channels. However, if the phase is already "corrupted" by other coil combination algorithms, it might not be possible to estimate and remove the phase offsets.

### Repeated Measurements (EPI)
4D data with an equal echo time for all volumes should be unwrapped as 4D for best accuracy and temporal stability. The echo times can be set to `TEs=ones(size(phase,4))`

### Phase Singularities around Veins (experimental)
In high resolution data (e.g. 7T, 0.3-0.6 mm, TE >= 20 ms) the complex signal can cross zero at a vessel wall, where two compartments with roughly opposite phase cancel each other. At such a point the wrapped phase has a non-zero circulation (a residue), which is a topological obstruction: no congruent unwrapping exists. In 3D the residue field is divergence free, so the residues form closed lines, around a vein typically rings that encircle the vessel. ROMEO stays congruent and therefore has to keep the resulting branch cut, it only moves it to the worst weights.

Detection is parameter free and can be run on the wrapped input or on the unwrapped output:

```julia
using ROMEO
unwrapped = unwrap(phase; mag)
s = detect_singularities(unwrapped)
mask = singularity_mask(s)   # voxels on a vortex line
cuts = branchcuts(unwrapped) # faces with a remaining 2π jump
```

At high resolution the raw residue field is dominated by noise: in 0.35 mm 7T data at TE = 23 ms it covers about 20% of the brain and percolates into a single connected network of 155000 plaquettes. Detecting on the complex signal smoothed with `sigma` removes it, because noise residues annihilate as ± pairs inside the kernel while a vortex line around a vessel survives:

```julia
s = detect_singularities(unwrapped; mag, sigma=1)
```

In the same data this leaves 30500 instead of 399000 vortex lines, the largest one shrinks from 155000 to 604 plaquettes and the mask covers 0.97% of the brain instead of 29%, which makes it usable as a data term weight for a QSM inversion. The price is a low pass on vessel size: on the vein phantom (0.3 mm voxels) `sigma=0.7` already annihilates the singularities of a vessel with 0.25 mm radius, `sigma=1.5` those of a 0.45 mm vessel and `sigma=2` those of a 0.8 mm vessel. Choose `sigma` below the radius in voxels of the smallest vessel that still matters. Filtering on loop length and on the magnitude gate (`singularity_mask(s; min_length=21)`) works in the same direction.

The phase can also be treated locally, which keeps the result bit-identical outside of small patches around the vortex lines:

```julia
info = fix_singularities!(unwrapped; mag, mode=:relocate, voxelsize=(0.5, 0.5, 0.5),
                          dilate_mm=1, pad_mm=1, gate_radius_mm=2)
info.nfixed, info.nskipped, info.nchanged
info.delta   # the applied correction, φ_corrected - φ_ROMEO
info.weights # reliability weights, 0 in the patches and on untreated loops
```

Which mode to use:

- `relocate` (default) stays congruent: inside the patch the phase is grown again from the fixed voxels around it with magnitude weights, so the output only differs from ROMEO by multiples of 2π and the unavoidable branch cut moves from the tissue into the signal void. Use it for SWI and for QSM.
- `mask` only detects. Together with the reliability weights it is the other choice for QSM.
- `cascade`, `lsq` and `smooth` remove the jump by a local least-squares solve. The output is then not congruent inside the patch; these modes are meant for display. A smooth (C1) taper (`taper`, `taper_mm`) joins the correction to the surrounding phase, so Laplacian based background removal does not see a sheet of sources at the patch edge.
- `inpaint` replaces the patch with a harmonic function. Never use it for QSM: a harmonic field means "no source here", but the vein is the source.

For QSM, use the weights (`info.weights`, `singularity_weights.nii`) as a data term weight, and fit a multi-echo field map with zero weight for the unreliable echoes of a voxel, so that it takes its field from the echoes before the ring appears.

For 4D input (echoes or repetitions) the vortex lines of all volumes are detected first, and with `persistence=true` (default) only loops that reappear within `persistence_radius` of a loop in an adjacent volume are treated: a ring around a vein persists over the later echoes or over the repetitions, noise residues do not. A loop is only treated if it touches a signal void, which is defined locally (`gate=:local`): darker than `mag_threshold` times the maximum magnitude within `gate_radius`, so receive coil shading and the T2* decay of late echoes do not move the gate. All margins can be given in voxels (`dilate`, `pad`, `taper`, `persistence_radius`, `gate_radius`) or, with `voxelsize`, in mm (`dilate_mm`, ...), which gives per-dimension margins for anisotropic voxels.

On the command line, `--fix-singularities [off|mask|relocate|cascade|smooth|lsq|inpaint]` (default `off`) takes the voxel size from the NIfTI header and uses 1 mm for dilation, padding, taper and persistence radius and 2 mm for the void gate. The main output stays congruent unless a non-congruent mode is chosen. Side outputs are `singularities.nii`, `branchcuts.nii`, `singularity_weights.nii`, for the correcting modes `phase_correction.nii` and `singularities_corrected.nii`, and with `-B` `B0_unreliable.nii`, which marks the voxels where no echo was reliable and the unweighted field was kept. `--singularity-sigma` sets the detection smoothing described above. Loops that are too long, too large or that are not in a signal void are only marked, never modified, which protects real pathology (microbleeds, implants).

A caveat on the correcting modes: they only work where the vortex line and its branch cut can be enclosed by a small patch. In single-run 0.35 mm 7T data the branch cut surface itself percolates (20 million faces with a jump above π inside the brain mask), so almost every patch is rejected by the size limit and the number of remaining jumps is unchanged. There the honest answer is `mask` - mark the voxels and downweight them in the inversion - or better SNR (averaging, denoising) before unwrapping. The correcting modes are aimed at data where the singularities are isolated.

### Setting the Template Echo
In certain cases, the phase of the first echo/time-point looks differently than the rest of the acquisition, which can occur due to flow compensation of only the first echo or not having reached the steady state in fMRI. This might cause template unwrapping to fail, as the first echo is chosen as the template by default.  
With the optional argument `template=2`, this can be changed to the second (or any other) echo/time-point.

## License
This project is licensed under the MIT License - see the [LICENSE](https://github.com/korbinian90/ROMEO.jl/blob/master/LICENSE) for details
