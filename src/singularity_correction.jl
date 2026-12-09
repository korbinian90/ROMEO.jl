## Correction of phase singularities
#
# ROMEO is congruent (the output differs from the input by n2π in every voxel),
# which is exactly the reason why a residue cannot disappear: the minimum
# spanning tree only moves the branch cut to the worst weights, it cannot
# remove it. Around a vein the vortex line encircles the vessel, so the cut
# surface is bounded by the ring. It is harmless where it lies in the signal
# void and harmful where it crosses tissue.
#
# All modes work on a patch, a box around the vortex line and its branch cut
# surface, and keep everything outside of it bit-identical.
#
#   :relocate  congruent: the patch interior is grown again from the fixed
#              voxels around it with magnitude weights, which moves the
#              unavoidable cut into the signal void
#   :mask      no correction, only detection
#
# The other modes give up congruence inside the patch and solve the local
# weighted least-squares problem
#
#   min_φ Σ_ij W_ij (φ_i - φ_j - D_ij)²    with Dirichlet boundary conditions
#
# with the ROMEO result as boundary values. The least-squares solution keeps
# only the rotation free part of the field, so the branch cut is gone. A residue
# can only survive if the solution itself still changes by more than π between
# two voxels. They only differ in how the edge confidence w and the target
# gradient Δ are computed:
#
#   :lsq     w = mag², Δ from the measured wrapped phase differences
#   :smooth  w and Δ from the complex signal smoothed with `sigma`
#   :inpaint w = 0, Δ = 0 -> harmonic inpainting
#   :cascade small loops with :smooth, larger loops with :lsq
#
# Writing W = w + ε and D = wΔ/(w+ε) turns the objective into
# Σ w(φ_i-φ_j-Δ)² + ε Σ (φ_i-φ_j)², so w -> 0 degenerates to inpainting
# without a second code path, and voxels with good signal (large w) keep their
# measured phase gradients.

const SINGULARITY_MODES = (:off, :mask, :smooth, :lsq, :inpaint, :cascade, :relocate)
const SINGULARITY_GATES = (:local, :global, :none)

"""
    fix_singularities!(phase; mode=:relocate, mag=nothing, mask=nothing, keyargs...)
    fix_singularities(phase; keyargs...) -> (phase, info)

Detect phase singularities in the unwrapped `phase` and remove them locally.
EXPERIMENTAL.

The unwrapped phase is only modified inside small patches around the detected
vortex lines, everywhere else it stays bit-identical (and therefore congruent
to the input phase). Returns a `NamedTuple` with the detection and correction
outputs, `phase` is modified in place.

### Modes

- `:off`: do nothing
- `:mask`: only detect, don't touch the phase. The mask can be used as a data
    term weight for a downstream QSM inversion.
- `:relocate`: congruent. The patch interior is unwrapped again by
    quality-guided region growing from the fixed voxels around it, with the
    edge weight `min(mag_i, mag_j) * (1 - |Δψ_ij|/π)`. The output differs from
    the input only by multiples of 2π, the residues stay, but the branch cut
    moves onto the weakest edges, into the signal void.
- `:cascade`: `:smooth` for small loops, `:lsq` for larger ones
- `:smooth`: complex smoothing with `sigma` annihilates ± pairs inside the
    kernel width. Only suitable for small loops, the winding number of a large
    loop is topologically protected and would only be moved.
- `:lsq`: magnitude weighted least-squares solve in the patch
- `:inpaint`: harmonic inpainting in the patch (discards the intravascular
    phase, use as a control arm)

All modes except `:relocate` and `:mask` change the phase by values that are not
multiples of 2π inside the patches, the output is then no longer congruent to
the input there.

Which mode to use: for SWI `:relocate`. For QSM `:relocate` or `:mask`, together
with the returned `weights` as data term weight. Never `:inpaint` for QSM: a
harmonic field inside the patch means "no source there", but the vein is the
source. `:smooth`, `:lsq` and `:cascade` are only meant for display.

### Optional keyword arguments

- `mag`: magnitude, used for the edge weights and for the gate
- `mask`: only detect and correct inside the mask
- `sigma=1.0`: kernel width in voxels for the complex smoothing of the
    `:smooth` correction mode
- `detection_sigma=0`: if positive, the vortex lines are detected on the
    complex signal smoothed with this kernel width instead of on the phase
    itself (see [`detect_singularities`](@ref)). At high resolution the raw
    residue field percolates into one connected network that no local patch can
    enclose; smoothing separates it into individual lines. `detection_sigma`
    also acts as a low pass on vessel size, so keep it below the radius (in
    voxels) of the smallest vessel that matters.
- `small_loop_length=8`: loops up to this number of residue plaquettes are
    treated as small in the `:cascade` mode
- `min_loop_length=1`: shorter loops are not corrected (4 is the smallest
    possible loop and is usually noise)
- `max_loop_length=1000`: longer loops are only marked, never touched. This is
    the fallback that protects real pathology (microbleeds, implants).
- `max_patch_voxels=20000`: larger patches are only marked
- `dilate=2`: dilation of the vortex line and its branch cut surface in
    voxels, defines the corrected region. An integer or one value per dimension.
- `pad=2`: width of the fixed boundary ring around the patch in voxels
- `taper=2`: width of the smooth join in voxels for the non-congruent modes.
    The Dirichlet solution is continuous at the patch edge but has a kink, which
    Laplacian based steps (background field removal, Laplacian unwrapping) read
    as a sheet of sources. The correction is therefore multiplied with the
    smoothstep `3t² - 2t³`, `t = clamp(d / taper, 0, 1)`, where `d` is the
    distance to the nearest voxel outside of the patch. `taper` is limited to
    `dilate + 1` voxels, so that the taper never reaches the vortex line or the
    branch cut. `0` disables it, `:relocate` and `:mask` never use it.
- `voxelsize=nothing`: voxel size in mm, required by the `*_mm` keywords
- `dilate_mm`, `pad_mm`, `taper_mm`: if given (together with `voxelsize`), these
    margins in mm replace `dilate`, `pad` and `taper`. They are converted per dimension with
    `ceil(mm / voxelsize)`, at least one voxel, so anisotropic voxels get
    anisotropic margins.
- `gate=:local`: how a signal void is defined
    - `:local`: `mag < mag_threshold * localmax`, where `localmax` is the
        maximum of `mag` in a box of half-width `gate_radius` around the voxel.
        A void is dark relative to its surroundings, which keeps the gate
        independent of receive coil shading and of the T2* decay of late echoes.
    - `:global`: `mag < mag_threshold * quantile(mag, 0.95)`
    - `:none`: every voxel counts as void
- `mag_threshold=0.2`: relative magnitude below which a voxel counts as a
    signal void
- `gate_radius=5`, `gate_radius_mm`: half-width of the box for the local
    maximum of the `:local` gate in voxels, or in mm (with `voxelsize`). It has
    to be larger than the radius of the voids of interest.
- `min_void_voxels=1`: number of signal void voxels a vortex line has to touch
    to be corrected at all. A singularity is a zero of the complex signal, a
    line without a void is a different phenomenon (e.g. an aliased field
    gradient in good tissue) and is only marked.
- `require_closed=false`: if `true`, only lines that close inside the volume
    are corrected. Lines that leave the volume or the mask are consistent as
    well, as long as the patch contains everything that stays inside.
- `epsilon=1e-3`: regularization of the least-squares problem
- `cut_threshold=π`: phase jump above which a face counts as a branch cut

### Output fields

- `singularities`: voxel mask of all detected vortex lines
- `cuts`: voxel mask of the remaining branch cuts (jumps > `cut_threshold`)
- `changed`: voxel mask of the actually corrected voxels
- `delta`: the correction `φ_corrected - φ_ROMEO` (empty for `:mask`/`:off`,
    multiples of 2π for `:relocate`)
- `loops`, `nloops`, `nresidues`, `nchanged`
- `nfixed`/`nskipped`: number of vortex lines that were corrected / only marked
- `persistent`: per loop, whether it was considered for correction (always
    `true` for 3D input), `npersistent`, `ntransient`
- `weights`: reliability weights (`Float32`, same size as the phase) for a QSM
    data term or a multi-echo field fit: `0` inside every patch (corrected, or
    correctable for `:mask`) and on the voxels of persistent loops that were
    not handled (too long, too large, no void), `1` elsewhere

### 4D input

The 4th dimension can be echoes or repetitions. The vortex lines of all volumes
are detected first. With `persistence=true` only persistent loops are
corrected: loops with a voxel within `persistence_radius` (voxels, default 1) or
`persistence_radius_mm` (with `voxelsize`) of a loop voxel in an adjacent
volume. A ring around a vein appears from some echo time on and persists in the
later echoes, or in every repetition of a time series, while noise residues are
independent between volumes. Transient loops are reported, they are only
modified where they share a patch with a persistent loop.
`persistence` has no effect for a single volume.

# Examples
```julia-repl
julia> unwrapped = unwrap(phase; mag, TEs);
julia> info = fix_singularities!(unwrapped; mag, mode=:relocate);
julia> info.nfixed, info.nskipped
julia> savenii(info.singularities, "singularities.nii"; header=header(phase));
```

See also [`detect_singularities`](@ref), [`branchcuts`](@ref)
"""
fix_singularities, fix_singularities!

function fix_singularities(phase; keyargs...)
    phase = copy(phase)
    return phase, fix_singularities!(phase; keyargs...)
end

function fix_singularities!(phase::AbstractArray{T,3};
        mode=:relocate, mag=nothing, mask=nothing, voxelsize=nothing,
        sigma=1.0, detection_sigma=0, small_loop_length=8, min_loop_length=1, max_loop_length=1000,
        max_patch_voxels=20_000, dilate=2, pad=2, taper=2, dilate_mm=nothing, pad_mm=nothing, taper_mm=nothing,
        gate=:local, gate_radius=5, gate_radius_mm=nothing, mag_threshold=0.2,
        min_void_voxels=1, require_closed=false, epsilon=1e-3,
        cut_threshold=Float64(π), detection=nothing, correct=nothing, keyargs...) where T
    mode = Symbol(mode)
    mode in SINGULARITY_MODES || throw(ArgumentError("singularity mode '$mode' is undefined! Use one of $(join(SINGULARITY_MODES, ", "))"))
    gate = Symbol(gate)
    gate in SINGULARITY_GATES || throw(ArgumentError("singularity gate '$gate' is undefined! Use one of $(join(SINGULARITY_GATES, ", "))"))
    sz = size(phase)
    for (name, arr) in (("mag", mag), ("mask", mask))
        if !isnothing(arr) && size(arr) != sz
            throw(DimensionMismatch("size of $name is $(size(arr)), but the phase is $sz"))
        end
    end
    correcting = mode ∉ (:off, :mask)
    if mode == :off
        return (; mode, singularities=falses(sz), cuts=falses(sz), changed=falses(sz),
            delta=zeros(T, 0, 0, 0), loops=SingularityLoop[], nloops=0, nfixed=0,
            nskipped=0, nresidues=0, nchanged=0, persistent=Bool[], npersistent=0, ntransient=0,
            weights=ones(Float32, sz))
    end

    mask = tomask(mask)
    voxelsize = voxelsize3(voxelsize)
    dilate = margin(dilate, dilate_mm, voxelsize, "dilate")
    pad = margin(pad, pad_mm, voxelsize, "pad")
    gate_radius = margin(gate_radius, gate_radius_mm, voxelsize, "gate_radius")
    taper, taper_step = taper_units(taper, taper_mm, voxelsize, dilate)
    if isnothing(detection)
        detection = detect_for_correction(phase, mag, mask, detection_sigma, cut_threshold)
    end
    sing = detection.sing
    persistent = isnothing(correct) ? fill(true, length(sing.loops)) : collect(Bool, correct)
    length(persistent) == length(sing.loops) ||
        throw(DimensionMismatch("$(length(persistent)) persistence flags for $(length(sing.loops)) loops"))
    cuts = branchcuts(phase; threshold=cut_threshold, mask) # reported: the real jumps of the output
    changed = falses(sz)
    delta = zeros(T, correcting ? sz : (0, 0, 0))
    handled = falses(length(sing.loops))
    cutmask = facemask_to_voxelmask(cuts)
    growth_mask = something(detection.growth_mask, cutmask)

    patches = falses(sz) # interiors of the patches, also for :mask
    maxmag = magnitude_scale(mag)
    void = singularity_gate(mag, mask, sz; gate, mag_threshold, maxmag, radius=gate_radius)
    allowed = isnothing(mask) ? trues(sz) : mask
    plaq_index = plaquette_index(sing.loops)
    cuts_components = cut_components(growth_mask, allowed, sz)
    on_loop = singularity_mask(sing)
    for (i, loop) in enumerate(sing.loops)
        (handled[i] || !persistent[i]) && continue
        is_correctable(loop, void; min_loop_length, max_loop_length, min_void_voxels, require_closed) || continue
        patch = build_patch(loop, sing, cuts_components, on_loop, plaq_index, sz; dilate, pad, max_patch_voxels)
        isnothing(patch) && continue
        box_lo, box_hi, interior, ids = patch
        # A line that is protected by the length limit must not be modified
        # just because it shares a patch with a correctable one.
        any(id -> loop_length(sing.loops[id]) > max_loop_length, ids) && continue
        for id in ids
            handled[id] = true
        end
        for v in interior
            patches[v] = true
        end
        correcting || continue
        lmode = if mode == :cascade
            loop_length(loop) ≤ small_loop_length ? :smooth : :lsq
        else
            mode
        end
        fix_patch!(phase, delta, changed, box_lo, box_hi, interior, mag, mask, lmode;
            sigma, epsilon, maxmag, taper, taper_step)
    end
    weights = singularity_weights(patches, sing.loops, persistent, handled)

    return (; mode,
        singularities=singularity_mask(sing),
        cuts=cutmask,
        changed, delta,
        loops=sing.loops,
        nloops=length(sing.loops),
        nfixed=correcting ? count(handled) : 0,
        nskipped=length(sing.loops) - (correcting ? count(handled) : 0),
        nresidues=sum(abs, sing.residues),
        nchanged=count(changed),
        persistent,
        npersistent=count(persistent),
        ntransient=count(!, persistent),
        weights)
end

# 0 where the phase is not reliable: inside every patch (corrected or, for
# :mask, correctable) and on persistent loops that could not be handled
function singularity_weights(patches, loops, persistent, handled)
    weights = ones(Float32, size(patches))
    weights[patches] .= 0
    for (i, loop) in enumerate(loops)
        (persistent[i] && !handled[i]) || continue
        weights[loop.voxels] .= 0
    end
    return weights
end

# The vortex lines and the branch cuts that the patches grow along have to
# come from the same field, otherwise the patch is grown along a structure that
# has nothing to do with the detected line.
function detect_for_correction(phase, mag, mask, detection_sigma, cut_threshold)
    detection_sigma > 0 || return (; sing=detect_singularities(phase; mask), growth_mask=nothing)
    detection_phase = smoothed_phase(phase, mag, detection_sigma, mask)
    sing = detect_singularities(detection_phase; mask)
    growth_mask = facemask_to_voxelmask(branchcuts(detection_phase; threshold=cut_threshold, mask))
    return (; sing, growth_mask)
end

fix_singularities!(phase::LowDim{<:Real}; mag=nothing, mask=nothing, keyargs...) =
    fix_singularities!(to3d(phase); mag=to3d(mag), mask=to3d(mask), keyargs...)

function fix_singularities!(phase::AbstractArray{T,4}; mode=:relocate, mag=nothing, mask=nothing,
        persistence=true, persistence_radius=1, persistence_radius_mm=nothing, voxelsize=nothing,
        detection_sigma=0, cut_threshold=Float64(π), keyargs...) where T
    nvol = size(phase, 4)
    magof(i) = isnothing(mag) ? nothing : view(mag, :, :, :, min(i, size(mag, 4)))
    volume(i; keyargs...) = fix_singularities!(view(phase, :, :, :, i); mode, mag=magof(i), mask,
        voxelsize, detection_sigma, cut_threshold, keyargs...)
    infos = if Symbol(mode) == :off
        [volume(i; keyargs...) for i in 1:nvol]
    else
        mask3 = tomask(mask)
        detections = [detect_for_correction(view(phase, :, :, :, i), magof(i), mask3, detection_sigma, cut_threshold)
                      for i in 1:nvol]
        correct = if persistence && nvol ≥ 2
            radius = margin(persistence_radius, persistence_radius_mm, voxelsize3(voxelsize), "persistence_radius")
            classify_persistence([d.sing for d in detections], radius)
        else
            [fill(true, length(d.sing.loops)) for d in detections]
        end
        [volume(i; detection=detections[i], correct=correct[i], keyargs...) for i in 1:nvol]
    end
    stack4(f) = cat((getfield(info, f) for info in infos)...; dims=4)
    return (; mode=infos[1].mode,
        singularities=stack4(:singularities),
        cuts=stack4(:cuts),
        changed=stack4(:changed),
        delta=stack4(:delta),
        loops=[info.loops for info in infos],
        nloops=sum(info -> info.nloops, infos),
        nfixed=sum(info -> info.nfixed, infos),
        nskipped=sum(info -> info.nskipped, infos),
        nresidues=sum(info -> info.nresidues, infos),
        nchanged=sum(info -> info.nchanged, infos),
        persistent=[info.persistent for info in infos],
        npersistent=sum(info -> info.npersistent, infos),
        ntransient=sum(info -> info.ntransient, infos),
        weights=stack4(:weights),
        echoes=infos)
end

# A vortex line around a vein is a property of the anatomy: in an echo train it
# appears from some echo time on and persists (and grows) in the later echoes,
# in a time series it is there in every repetition. Noise residues are
# independent between volumes. A loop is therefore persistent if one of its
# voxels lies within `radius` of a loop voxel of an adjacent volume.
function classify_persistence(sings, radius)
    near = [local_maximum(singularity_mask(s), radius) .> 0 for s in sings]
    n = length(sings)
    return map(1:n) do i
        neighbors = [near[j] for j in (i - 1, i + 1) if 1 ≤ j ≤ n]
        [any(v -> any(m -> m[v], neighbors), loop.voxels) for loop in sings[i].loops]
    end
end

## margins in voxels or mm
voxelsize3(::Nothing) = nothing
function voxelsize3(voxelsize)
    vs = ntuple(d -> d ≤ length(voxelsize) ? Float64(voxelsize[d]) : 1.0, 3)
    return map(x -> (isfinite(x) && x > 0) ? x : 1.0, vs)
end

radius3(r::Integer) = (Int(r), Int(r), Int(r))
radius3(r) = ntuple(d -> d ≤ length(r) ? Int(r[d]) : 0, 3)

# rounded to 6 digits, so that e.g. 0.9 mm / 0.3 mm gives 3 and not 4
mm_to_voxels(mm, voxelsize) =
    ntuple(d -> mm > 0 ? max(1, ceil(Int, round(mm / voxelsize[d]; digits=6))) : 0, 3)

function margin(voxels, mm, voxelsize, name)
    isnothing(mm) && return radius3(voxels)
    isnothing(voxelsize) && throw(ArgumentError("`$(name)_mm` requires `voxelsize`"))
    return mm_to_voxels(mm, voxelsize)
end

## gating: where are we allowed to touch the phase
function magnitude_scale(mag)
    isnothing(mag) && return 1.0
    values = filter(isfinite, mag)
    isempty(values) && return 1.0
    return max(eps(), Float64(quantile(values, 0.95)))
end

# The physical requirement is "don't change the phase where there is signal".
# A singularity sits where the complex signal vanishes, so a vortex line has to
# touch a signal void to be the case we are after. The magnitude weighting of
# the least-squares solve enforces the same requirement a second time inside
# the patch.
function singularity_gate(mag, mask, sz; gate=:local, mag_threshold=0.2,
        maxmag=magnitude_scale(mag), radius=(5, 5, 5))
    void = if isnothing(mag) || gate == :none
        trues(sz)
    elseif gate == :global
        BitArray(.!isfinite.(mag) .| (mag .< mag_threshold * maxmag))
    else
        localmax = local_maximum(mag, radius3(radius))
        BitArray(.!isfinite.(mag) .| (mag .< mag_threshold .* localmax))
    end
    if !isnothing(mask)
        void .&= mask
    end
    return void
end

# Maximum over a box of half-width `r[d]`, separable and O(N) per dimension
# (van Herk / Gil-Werman). Non-finite values are ignored.
function local_maximum(A, r)
    M = Float64[isfinite(a) ? Float64(a) : -Inf for a in A]
    for d in 1:ndims(M)
        n = size(M, d)
        (r[d] > 0 && n > 1) || continue
        w = 2r[d] + 1
        line = zeros(n)
        out = zeros(n)
        g = zeros(n + 2r[d])
        h = zeros(n + 2r[d])
        for I in CartesianIndices(ntuple(t -> t == d ? (1:1) : axes(M, t), ndims(M)))
            at(j) = CartesianIndex(Base.setindex(Tuple(I), j, d))
            for j in 1:n
                line[j] = M[at(j)]
            end
            running_max!(out, line, r[d], w, g, h)
            for j in 1:n
                M[at(j)] = out[j]
            end
        end
    end
    return M
end

# out[i] = maximum(x[i-r:i+r]), with the window clipped at the ends
function running_max!(out, x, r, w, g, h)
    n = length(x)
    m = n + 2r
    padded(p) = r < p ≤ n + r ? x[p-r] : -Inf
    for p in 1:m
        g[p] = (p - 1) % w == 0 ? padded(p) : max(g[p-1], padded(p))
    end
    for p in m:-1:1
        h[p] = (p % w == 0 || p == m) ? padded(p) : max(h[p+1], padded(p))
    end
    for i in 1:n
        out[i] = max(h[i], g[i+w-1])
    end
    return out
end

# A vortex line that leaves the volume or the mask is not closed, but it can
# still be corrected: nothing crosses the patch boundary there. Only the part
# of a line that stays inside must be enclosed by the patch, which is checked
# in `build_patch`.
function is_correctable(loop, gate; min_loop_length, max_loop_length, min_void_voxels, require_closed)
    require_closed && !loop.closed && return false
    min_loop_length ≤ loop_length(loop) ≤ max_loop_length || return false
    return count(v -> gate[v], loop.voxels) ≥ min_void_voxels
end

## patch construction
# plaquette linear index -> loop number, as a sorted vector pair
function plaquette_index(loops)
    keys = Int[]
    ids = Int[]
    for (i, l) in enumerate(loops), p in l.plaquettes
        push!(keys, p)
        push!(ids, i)
    end
    perm = sortperm(keys)
    return keys[perm], ids[perm]
end

function build_patch(loop, sing, cuts_components, on_loop, plaq_index, sz; dilate, pad, max_patch_voxels)
    seed = cut_seed(loop, cuts_components, sz, max_patch_voxels)
    isnothing(seed) && return nothing
    interior = dilate_voxels(seed, dilate, sz, max_patch_voxels)
    isnothing(interior) && return nothing

    lo, hi = voxel_bounds(interior, sz)
    box_lo = CartesianIndex(ntuple(d -> max(1, lo[d] - pad[d]), 3))
    box_hi = CartesianIndex(ntuple(d -> min(sz[d], hi[d] + pad[d]), 3))

    # The net charge crossing the patch boundary has to be zero, otherwise the
    # boundary condition is inconsistent and the error is smeared over the
    # patch. Every vortex line touching the patch must therefore be enclosed.
    ids = touching_loops(interior, sing, on_loop, plaq_index, sz)
    for id in ids
        all(v -> v in interior, sing.loops[id].voxels) || return nothing
    end
    return box_lo, box_hi, interior, ids
end

# The branch cut surface is bounded by the vortex line, but the minimum
# spanning tree places it wherever the weights are worst, not necessarily next
# to the line. The patch has to cover the whole surface, otherwise the 2π jump
# survives outside of it. The connected components of the cut voxels are
# labeled once for the whole volume, a patch then consists of the vortex line
# plus the components it touches.
function cut_components(cutmask, allowed, sz)
    labels = zeros(Int32, sz)
    voxels = Vector{Vector{Int}}()
    car = CartesianIndices(sz)
    lin = LinearIndices(sz)
    queue = Int[]
    for v in eachindex(labels)
        (cutmask[v] && allowed[v] && iszero(labels[v])) || continue
        push!(voxels, Int[])
        label = Int32(length(voxels))
        labels[v] = label
        empty!(queue)
        push!(queue, v)
        while !isempty(queue)
            w = pop!(queue)
            push!(voxels[label], w)
            I = car[w]
            for d in 1:3, s in (-1, 1)
                J = I + s * unitindex(d)
                checkbounds(Bool, labels, J) || continue
                (cutmask[J] && allowed[J] && iszero(labels[J])) || continue
                labels[J] = label
                push!(queue, lin[J])
            end
        end
    end
    return labels, voxels
end

function cut_seed(loop, (labels, comp_voxels), sz, limit)
    car = CartesianIndices(sz)
    components = Set{Int32}()
    for v in loop.voxels
        iszero(labels[v]) || push!(components, labels[v])
        I = car[v]
        for d in 1:3, s in (-1, 1)
            J = I + s * unitindex(d)
            checkbounds(Bool, labels, J) || continue
            iszero(labels[J]) || push!(components, labels[J])
        end
    end
    total = length(loop.voxels) + sum(c -> length(comp_voxels[c]), components; init=0)
    total > limit && return nothing
    seed = Set{Int}(loop.voxels)
    for c in components, v in comp_voxels[c]
        push!(seed, v)
    end
    return seed
end

function dilate_voxels(seed, r, sz, limit)
    out = Set{Int}()
    car = CartesianIndices(sz)
    lin = LinearIndices(sz)
    for v in seed
        I = car[v]
        for J in CartesianIndices(ntuple(d -> max(1, I[d] - r[d]):min(sz[d], I[d] + r[d]), 3))
            push!(out, lin[J])
        end
        length(out) > limit && return nothing
    end
    return out
end

function voxel_bounds(voxels, sz)
    car = CartesianIndices(sz)
    lo = [typemax(Int), typemax(Int), typemax(Int)]
    hi = [0, 0, 0]
    for v in voxels
        I = car[v]
        for d in 1:3
            lo[d] = min(lo[d], I[d])
            hi[d] = max(hi[d], I[d])
        end
    end
    return CartesianIndex(lo...), CartesianIndex(hi...)
end

function touching_loops(interior, sing, on_loop, (plaq_keys, plaq_ids), sz)
    ids = Set{Int}()
    car = CartesianIndices(sz)
    lin = LinearIndices(sing.residues)
    for v in interior
        on_loop[v] || continue # only these can be a corner of a residue plaquette
        I = car[v]
        for c in 1:3
            a, b = PLAQUETTE_DIMS[c]
            ea, eb = unitindex(a), unitindex(b)
            for P in (I, I - ea, I - eb, I - ea - eb)
                all(>(0), Tuple(P)) || continue
                (P[a] < sz[a] && P[b] < sz[b]) || continue
                sing.residues[c, P] == 0 && continue
                j = sorted_lookup(plaq_keys, lin[c, P])
                j != 0 && push!(ids, plaq_ids[j])
            end
        end
    end
    return ids
end

## congruent cut relocation
# The interior of the patch is unwrapped again by quality-guided region growing
# (a maximum spanning tree), starting from the fixed voxels around it. Every
# voxel only receives the wrapped difference to its parent, so the result stays
# congruent and the residues stay where they are. What changes is the branch
# cut: it ends up on the edges that are never taken by the tree, the ones with
# the lowest magnitude and phase coherence, i.e. inside the signal void.
function relocate_patch!(φ, free, valid, mag, box_lo)
    bsz = size(φ)
    car = CartesianIndices(bsz)
    lin = LinearIndices(bsz)
    φ0 = copy(φ)
    ψ = rem2pi.(φ0, RoundNearest)
    # An edge is trusted if both voxels have signal and the wrapped difference
    # is far from the ambiguous ±π.
    function edge_weight(u, v)
        coherence = 1 - abs(rem2pi(ψ[v] - ψ[u], RoundNearest)) / π
        isnothing(mag) && return coherence
        a = Float64(mag[box_lo+car[u]-oneunit(box_lo)])
        b = Float64(mag[box_lo+car[v]-oneunit(box_lo)])
        w = min(a, b) * coherence
        return isfinite(w) ? w : 0.0
    end
    done = .!free
    heap = Tuple{Float64,Int,Int}[]
    push_neighbors!(u) = for d in 1:3, s in (-1, 1)
        J = car[u] + s * unitindex(d)
        checkbounds(Bool, free, J) || continue
        v = lin[J]
        (free[v] && !done[v]) && heap_push!(heap, (edge_weight(u, v), u, v))
    end
    function grow!()
        while !isempty(heap)
            _, u, v = heap_pop!(heap)
            done[v] && continue
            target = φ[u] + rem2pi(ψ[v] - ψ[u], RoundNearest)
            φ[v] = φ0[v] + 2π * round((target - φ0[v]) / 2π)
            done[v] = true
            push_neighbors!(v)
        end
    end
    for u in eachindex(φ)
        (valid[u] && !free[u]) && push_neighbors!(u)
    end
    grow!()
    # A free component without a fixed neighbour keeps the phase of its
    # brightest voxel and grows from there.
    magat(u) = isnothing(mag) ? 1.0 : (m = Float64(mag[box_lo+car[u]-oneunit(box_lo)]); isfinite(m) ? m : 0.0)
    rest = sort!([u for u in eachindex(φ) if free[u] && !done[u]]; by=magat, rev=true)
    for s in rest
        done[s] && continue
        done[s] = true
        push_neighbors!(s)
        grow!()
    end
    return φ
end

# binary max-heap on the first tuple element
function heap_push!(h, x)
    push!(h, x)
    i = length(h)
    while i > 1
        p = i ÷ 2
        h[p][1] ≥ h[i][1] && break
        h[p], h[i] = h[i], h[p]
        i = p
    end
    return h
end

function heap_pop!(h)
    top = h[1]
    last = pop!(h)
    isempty(h) && return top
    h[1] = last
    i, n = 1, length(h)
    while true
        l, r, m = 2i, 2i + 1, i
        (l ≤ n && h[l][1] > h[m][1]) && (m = l)
        (r ≤ n && h[r][1] > h[m][1]) && (m = r)
        m == i && break
        h[m], h[i] = h[i], h[m]
        i = m
    end
    return top
end

"""
    weighted_cut_area(unwrapped, mag; mask=nothing, threshold=π)

Sum of `min(mag[i], mag[j])` over all pairs of neighboring voxels `i`, `j` at
which `unwrapped` jumps by more than `threshold`. A branch cut in the signal
void costs (almost) nothing, a branch cut through tissue costs its magnitude.
With `mask`, only pairs with both voxels inside the mask are counted.
"""
function weighted_cut_area(unwrapped::AbstractArray{<:Real,3}, mag; mask=nothing, threshold=Float64(π))
    sz = size(unwrapped)
    size(mag) == sz || throw(DimensionMismatch("size of mag is $(size(mag)), but the phase is $sz"))
    mask = tomask(mask)
    area = 0.0
    for d in 1:3
        e = unitindex(d)
        for I in CartesianIndices(ntuple(t -> 1:(sz[t] - (t == d)), 3))
            J = I + e
            isnothing(mask) || (mask[I] && mask[J]) || continue
            jump = unwrapped[J] - unwrapped[I]
            (isfinite(jump) && abs(jump) > threshold) || continue
            w = min(Float64(mag[I]), Float64(mag[J]))
            isfinite(w) && (area += w)
        end
    end
    return area
end

weighted_cut_area(unwrapped::LowDim{<:Real}, mag; mask=nothing, keyargs...) =
    weighted_cut_area(to3d(unwrapped), to3d(mag); mask=to3d(mask), keyargs...)

## smooth join at the patch edge
function taper_units(taper, taper_mm, voxelsize, dilate)
    len, step = if isnothing(taper_mm)
        Float64(taper), (1.0, 1.0, 1.0)
    else
        isnothing(voxelsize) && throw(ArgumentError("`taper_mm` requires `voxelsize`"))
        Float64(taper_mm), voxelsize
    end
    # The vortex line and the cut are at least dilate + 1 voxels away from the
    # patch edge, there the full correction is needed.
    len = min(len, minimum(d -> (dilate[d] + 1) * step[d], 1:3))
    return max(len, 0.0), step
end

function taper_correction!(φ, φ0, inner, taper, step)
    dist = distance_to_outside(inner, step)
    for L in eachindex(φ)
        inner[L] || continue
        t = clamp(dist[L] / taper, 0.0, 1.0)
        φ[L] = φ0[L] + t^2 * (3 - 2t) * (φ[L] - φ0[L])
    end
    return φ
end

# city block distance to the nearest voxel with `inner == false`, separable
function distance_to_outside(inner, step)
    dist = [v ? Inf : 0.0 for v in inner]
    for d in 1:3
        n = size(dist, d)
        n > 1 || continue
        for I in CartesianIndices(ntuple(t -> t == d ? (1:1) : axes(dist, t), 3))
            at(j) = CartesianIndex(Base.setindex(Tuple(I), j, d))
            for j in 2:n
                dist[at(j)] = min(dist[at(j)], dist[at(j - 1)] + step[d])
            end
            for j in n-1:-1:1
                dist[at(j)] = min(dist[at(j)], dist[at(j + 1)] + step[d])
            end
        end
    end
    return dist
end

## local weighted least-squares solve
function fix_patch!(phase, delta, changed, box_lo, box_hi, interior, mag, mask, lmode;
        sigma, epsilon, maxmag, taper=0, taper_step=(1.0, 1.0, 1.0))
    bsz = Tuple(box_hi - box_lo) .+ 1
    lin = LinearIndices(size(phase))
    φ = zeros(Float64, bsz)
    inner = falses(bsz)
    free = falses(bsz)
    valid = falses(bsz)
    for L in CartesianIndices(bsz)
        I = box_lo + L - oneunit(L)
        p = Float64(phase[I])
        φ[L] = isfinite(p) ? p : 0.0
        valid[L] = isfinite(p) && (isnothing(mask) || mask[I])
        inner[L] = lin[I] in interior
        free[L] = valid[L] && inner[L]
    end
    any(free) || return

    if lmode == :relocate
        relocate_patch!(φ, free, valid, mag, box_lo)
    else
        φ0 = copy(φ)
        W = zeros(Float64, 3, bsz...)
        D = zeros(Float64, 3, bsz...)
        edge_terms!(W, D, phase, mag, box_lo, valid, lmode, sigma, maxmag, epsilon)
        solve_lsq!(φ, free, W, D)
        taper > 0 && taper_correction!(φ, φ0, inner, taper, taper_step)
    end

    for L in CartesianIndices(bsz)
        (free[L] && isfinite(φ[L])) || continue
        I = box_lo + L - oneunit(L)
        value = eltype(phase)(φ[L])
        value == phase[I] && continue
        delta[I] = value - phase[I]
        phase[I] = value
        changed[I] = true
    end
    return
end

function edge_terms!(W, D, phase, mag, box_lo, valid, lmode, sigma, maxmag, epsilon)
    bsz = size(valid)
    box_hi = box_lo + CartesianIndex(bsz) - oneunit(box_lo)
    S, offset = if lmode == :smooth
        s, slo = smoothed_signal(phase, mag, box_lo, box_hi, sigma)
        s, box_lo - slo
    else
        nothing, CartesianIndex(0, 0, 0)
    end
    for d in 1:3
        e = unitindex(d)
        for L in CartesianIndices(ntuple(t -> 1:(bsz[t] - (t == d)), 3))
            M = L + e
            (valid[L] && valid[M]) || continue
            I = box_lo + L - oneunit(L)
            J = I + e
            w, Δ = if lmode == :inpaint
                0.0, 0.0
            elseif lmode == :smooth
                sI, sJ = S[L+offset], S[M+offset]
                z = sJ * conj(sI)
                abs(sI) * abs(sJ) / maxmag^2, iszero(z) ? 0.0 : angle(z)
            else
                m = isnothing(mag) ? 1.0 : Float64(mag[I]) * Float64(mag[J]) / maxmag^2
                m, rem2pi(Float64(phase[J]) - Float64(phase[I]), RoundNearest)
            end
            isfinite(w) || (w = 0.0)
            isfinite(Δ) || (Δ = 0.0)
            w = clamp(w, 0.0, 1.0)
            W[d, L] = w + epsilon
            D[d, L] = w * Δ / (w + epsilon)
        end
    end
    return
end

# Conjugate gradient on the weighted graph Laplacian with Dirichlet boundary
# conditions. `free` marks the unknowns, all other voxels keep their value.
function solve_lsq!(φ, free, W, D; maxiter=2000, tol=1e-8)
    bsz = size(φ)
    Wsum = zeros(Float64, bsz)
    for d in 1:3
        e = unitindex(d)
        for I in CartesianIndices(ntuple(t -> 1:(bsz[t] - (t == d)), 3))
            w = W[d, I]
            Wsum[I] += w
            Wsum[I+e] += w
        end
    end
    free = free .& (Wsum .> 0)
    r = zeros(Float64, bsz)
    q = zeros(Float64, bsz)
    lsq_residual!(r, φ, free, W, D, Wsum)
    p = copy(r)
    rs = dotp(r, r)
    rs0 = rs
    iszero(rs0) && return 0.0
    for _ in 1:maxiter
        lsq_apply!(q, p, free, W, Wsum)
        pq = dotp(p, q)
        pq ≤ 0 && break
        α = rs / pq
        @. φ += α * p # p is zero outside of the free voxels
        @. r -= α * q
        rsnew = dotp(r, r)
        if rsnew ≤ tol^2 * rs0
            rs = rsnew
            break
        end
        @. p = r + (rsnew / rs) * p
        rs = rsnew
    end
    return sqrt(rs / rs0)
end

function lsq_residual!(r, φ, free, W, D, Wsum)
    bsz = size(φ)
    fill!(r, 0)
    for d in 1:3
        e = unitindex(d)
        for I in CartesianIndices(ntuple(t -> 1:(bsz[t] - (t == d)), 3))
            w = W[d, I]
            iszero(w) && continue
            J = I + e
            r[I] += w * (φ[J] - D[d, I])
            r[J] += w * (φ[I] + D[d, I])
        end
    end
    @. r = (r - φ * Wsum) * free
    return r
end

function lsq_apply!(q, p, free, W, Wsum)
    bsz = size(p)
    fill!(q, 0)
    for d in 1:3
        e = unitindex(d)
        for I in CartesianIndices(ntuple(t -> 1:(bsz[t] - (t == d)), 3))
            w = W[d, I]
            iszero(w) && continue
            J = I + e
            q[I] -= w * p[J]
            q[J] -= w * p[I]
        end
    end
    @. q = (q + p * Wsum) * free
    return q
end

function dotp(a, b)
    s = 0.0
    @inbounds @simd for i in eachindex(a, b)
        s += a[i] * b[i]
    end
    return s
end

## complex smoothing
function smoothed_signal(phase, mag, lo, hi, sigma)
    sz = size(phase)
    ext = max(1, ceil(Int, 3sigma))
    elo = CartesianIndex(ntuple(d -> max(1, lo[d] - ext), 3))
    ehi = CartesianIndex(ntuple(d -> min(sz[d], hi[d] + ext), 3))
    esz = Tuple(ehi - elo) .+ 1
    S = zeros(ComplexF64, esz)
    for L in CartesianIndices(esz)
        I = elo + L - oneunit(L)
        m = isnothing(mag) ? 1.0 : Float64(mag[I])
        p = Float64(phase[I])
        if isfinite(m) && isfinite(p)
            S[L] = m * cis(p)
        end
    end
    smooth_complex!(S, sigma)
    return S, elo
end

function gaussiankernel(sigma; truncate=3)
    r = max(1, ceil(Int, truncate * sigma))
    k = [exp(-0.5(i / sigma)^2) for i in -r:r]
    return k ./ sum(k)
end

function smooth_complex!(S, sigma)
    k = gaussiankernel(sigma)
    r = (length(k) - 1) ÷ 2
    tmp = similar(S)
    for d in 1:3
        size(S, d) == 1 && continue
        convolve_dim!(tmp, S, k, r, d)
        copyto!(S, tmp)
    end
    return S
end

function convolve_dim!(out, A, k, r, d)
    sz = size(A)
    for I in CartesianIndices(A)
        acc = zero(eltype(A))
        for (n, w) in enumerate(k)
            j = clamp(I[d] + n - r - 1, 1, sz[d])
            acc += w * A[CartesianIndex(ntuple(t -> t == d ? j : I[t], 3))]
        end
        out[I] = acc
    end
    return out
end
