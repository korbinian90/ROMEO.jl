using Statistics
using Random
include("vein_phantom.jl")

@testset "Singularities" begin

# S = (ρ - R) + iz has its zero line on the ring ρ=R, z=0, so the phase of S
# contains exactly one closed vortex line of a known size.
function vortex_ring(sz=(31, 31, 15); R=8.0)
    c = (sz .+ 1) ./ 2
    return [atan(I[3] - c[3], sqrt((I[1] - c[1])^2 + (I[2] - c[2])^2) - R) for I in CartesianIndices(sz)]
end

ring = vortex_ring()
sz = size(ring)
s = detect_singularities(ring)
ph = vein_phantom()

## detection
@test length(s.loops) == 1
@test s.loops[1].closed
@test ROMEO.loop_length(s.loops[1]) == 60
@test sum(abs, s.residues) == 60
@test count(singularity_mask(s)) == length(s.loops[1].voxels)
@test !any(singularity_mask(s; min_length=100))

## the residue field is divergence free, therefore the lines are closed
@test all(ROMEO.cube_divergence(s.residues, J) == 0 for J in CartesianIndices(ntuple(d -> 1:sz[d]-1, 3)))

## residues only depend on the wrapped differences (congruence invariance)
unwrapped = unwrap(ring)
@test residues(unwrapped) == residues(ring)
# the ring has phase differences of exactly π (the ambiguous case of rem2pi),
# the phantom phase is generic
congruent = ph.phase .+ 2π .* [iseven(sum(Tuple(I))) ? 1 : -2 for I in CartesianIndices(size(ph.phase))]
@test residues(congruent) == residues(ph.phase)
@test residues(unwrap(ph.phase; mag=ph.mag)) == residues(ph.phase)

## masked detection
mask = falses(sz)
mask[10:20, 10:20, :] .= true
@test sum(abs, residues(ring; mask)) < sum(abs, residues(ring))

## smooth phase: no residues, no branch cuts, correction is a no-op
ramp = [0.3I[1] + 0.2I[2] - 0.1I[3] for I in CartesianIndices((20, 20, 20))]
smooth_uw = unwrap(rem2pi.(ramp, RoundNearest))
@test sum(abs, residues(smooth_uw)) == 0
@test count(branchcuts(smooth_uw)) == 0
before = copy(smooth_uw)
info = fix_singularities!(smooth_uw; mode=:cascade)
@test smooth_uw == before # bit identical
@test info.nchanged == 0
@test !any(info.singularities)

## a residue leaves a branch cut in the congruent ROMEO result
@test count(branchcuts(unwrapped)) > 0

## correction
for mode in (:lsq, :inpaint, :smooth, :cascade)
    uw = unwrap(ring)
    orig = copy(uw)
    info = fix_singularities!(uw; mode)
    @test info.nfixed == 1
    @test info.nskipped == 0
    @test count(branchcuts(uw)) == 0 # the branch cut is gone
    @test uw[.!info.changed] == orig[.!info.changed] # bit identical outside
    @test all(info.delta[.!info.changed] .== 0)
    @test 0 < info.nchanged < length(uw) / 3
end

## :relocate stays congruent, the residues stay as well
uw = unwrap(ring)
orig = copy(uw)
info = fix_singularities!(uw; mode=:relocate)
@test info.nfixed == 1
@test maximum(congruence_error(uw, orig)) < 1e-4
@test uw[.!info.changed] == orig[.!info.changed] # bit identical outside
@test all(d -> abs(rem2pi(d, RoundNearest)) < 1e-4, info.delta)
@test residues(uw) == residues(orig)

## :mask only detects, :off does nothing at all
uw = unwrap(ring)
orig = copy(uw)
info = fix_singularities!(uw; mode=:mask)
@test uw == orig
@test any(info.singularities)
@test any(info.cuts)
@test isempty(info.delta)
@test info.nchanged == 0

info = fix_singularities!(uw; mode=:off)
@test uw == orig
@test info.nloops == 0
@test !any(info.singularities)

@test_throws ArgumentError fix_singularities!(copy(uw); mode=:nonsense)

## fallback rules: too long, too large or not dark enough is only marked
info = fix_singularities!(copy(uw); mode=:lsq, max_loop_length=10)
@test info.nfixed == 0 && info.nskipped == 1
info = fix_singularities!(copy(uw); mode=:lsq, max_patch_voxels=10)
@test info.nfixed == 0 && info.nskipped == 1
info = fix_singularities!(copy(uw); mode=:lsq, mag=ones(sz)) # no signal void -> don't touch
@test info.nfixed == 0 && info.nskipped == 1
info = fix_singularities!(copy(uw); mode=:lsq, mag=ones(sz), min_void_voxels=0)
@test info.nfixed == 1

## taper: smooth (C1) join of the non-congruent correction at the patch edge
# largest second difference of the correction across the patch edge
function edge_kink(info)
    δ, inner, k = info.delta, info.changed, 0.0
    for d in 1:3, I in CartesianIndices(δ)
        e = ROMEO.unitindex(d)
        (checkbounds(Bool, δ, I - e) && checkbounds(Bool, δ, I + e)) || continue
        stencil = (inner[I-e], inner[I], inner[I+e])
        (any(stencil) && !all(stencil)) || continue
        k = max(k, abs(δ[I-e] - 2δ[I] + δ[I+e]))
    end
    return k
end
uw = unwrap(ring)
kinks = map((0, 2)) do taper
    u = copy(uw)
    info = fix_singularities!(u; mode=:inpaint, taper)
    @test info.nfixed == 1
    @test count(branchcuts(u)) == 0 # the taper does not reach the cut
    edge_kink(info)
end
@info "kink at the patch edge (:inpaint)" no_taper=kinks[1] taper_2=kinks[2]
@test kinks[2] < 0.75 * kinks[1]
@test ROMEO.taper_units(10, nothing, nothing, (2, 2, 1))[1] == 2 # limited to dilate + 1
@test ROMEO.taper_units(2, 1.0, (0.25, 0.25, 0.25), (4, 4, 4)) == (1.0, (0.25, 0.25, 0.25))

## local gate: a void is dark relative to its surroundings, not to the volume
gsz = (40, 20, 10)
gmag = [0.1^((I[1] - 1) / (gsz[1] - 1)) for I in CartesianIndices(gsz)] # coil shading 1 -> 0.1
void_truth = falses(gsz)
void_truth[30:31, 10:11, 5:6] .= true
gmag[void_truth] .*= 0.02
g_global = ROMEO.singularity_gate(gmag, nothing, gsz; gate=:global)
g_local = ROMEO.singularity_gate(gmag, nothing, gsz; gate=:local, radius=(5, 5, 5))
@info "void gate on shaded magnitude" true_void=count(void_truth) global_gate=count(g_global) global_false=count(g_global .& .!void_truth) local_gate=count(g_local)
@test count(g_global .& .!void_truth) > 100 # shaded tissue counts as void
@test all(g_global[void_truth])
@test g_local == void_truth
@test all(ROMEO.singularity_gate(gmag, nothing, gsz; gate=:none))
@test_throws ArgumentError fix_singularities!(copy(uw); gate=:nonsense)
# the separable running maximum equals the brute force one, also with NaN
A = [sin(3I[1] + 5I[2]) * cos(7I[3]) for I in CartesianIndices((9, 7, 8))]
A[2, 3, 4] = NaN
r = (2, 1, 3)
brute = [maximum(filter(isfinite, A[max(1, I[1] - r[1]):min(9, I[1] + r[1]),
                                    max(1, I[2] - r[2]):min(7, I[2] + r[2]),
                                    max(1, I[3] - r[3]):min(8, I[3] + r[3])])) for I in CartesianIndices(A)]
@test ROMEO.local_maximum(A, r) == brute

## reliability weights: 0 in the patch interiors and on unhandled loops
uw = unwrap(ring)
for mode in (:relocate, :mask, :inpaint)
    info = fix_singularities!(copy(uw); mode)
    @test info.weights isa Array{Float32,3} && size(info.weights) == sz
    @test all(info.weights[singularity_mask(s)] .== 0)
    @test all(info.weights[info.cuts] .== 0) # the ROMEO cut lies inside the patch
    @test all(info.weights[info.changed] .== 0)
    @test info.weights[1, 1, 1] == 1 && info.weights[end, end, end] == 1
    @test 0 < count(iszero, info.weights) < length(uw) / 3
end
info = fix_singularities!(copy(uw); mode=:relocate, max_loop_length=10) # only marked
@test findall(iszero, info.weights) == findall(singularity_mask(s))
@test all(fix_singularities!(copy(uw); mode=:off).weights .== 1)

## margins in mm: anisotropic voxels give per-dimension radii
@test ROMEO.mm_to_voxels(1.0, (0.5, 0.5, 1.0)) == (2, 2, 1)
@test ROMEO.mm_to_voxels(0.9, (0.3, 0.3, 0.3)) == (3, 3, 3)
@test ROMEO.mm_to_voxels(0.2, (0.5, 0.5, 1.0)) == (1, 1, 1)
@test ROMEO.mm_to_voxels(0, (0.5, 0.5, 1.0)) == (0, 0, 0)
@test length(ROMEO.dilate_voxels(Set([LinearIndices(sz)[16, 16, 8]]), (2, 2, 1), sz, 10^6)) == 5 * 5 * 3
@test_throws ArgumentError fix_singularities!(copy(uw); dilate_mm=1)
extent(m) = ntuple(d -> (r = [I[d] for I in findall(m)]; maximum(r) - minimum(r)), 3)
iso = fix_singularities!(copy(uw); mode=:inpaint, voxelsize=(1, 1, 1), dilate_mm=1, pad_mm=1)
aniso = fix_singularities!(copy(uw); mode=:inpaint, voxelsize=(0.5, 0.5, 1), dilate_mm=1, pad_mm=1)
@test iso.nfixed == aniso.nfixed == 1
@test extent(aniso.changed)[1] > extent(iso.changed)[1]
@test extent(aniso.changed)[2] > extent(iso.changed)[2]
@test extent(aniso.changed)[3] == extent(iso.changed)[3]

## non-mutating version
fixed, info = fix_singularities(uw; mode=:cascade)
@test uw == orig
@test fixed != uw
@test count(branchcuts(fixed)) == 0

## NaN input must not crash
nanring = copy(uw)
nanring[1, :, :] .= NaN
info = fix_singularities!(nanring; mode=:cascade)
@test isfinite(sum(filter(isfinite, nanring)))

## vein phantom: the singularities appear on their own, not put in by hand
TE = 25e-3
truth = 2π .* ph.field .* TE
@test sum(abs, residues(ph.phase)) > 0

uw = unwrap(ph.phase; mag=ph.mag)
orig = copy(uw)
info = fix_singularities!(uw; mag=ph.mag, mode=:cascade)
@test info.nfixed > 0
@test sum(abs, residues(uw)) < 0.1 * sum(abs, residues(orig))
@test count(branchcuts(uw)) < 0.1 * count(branchcuts(orig))

# protection metrics
@test uw[.!info.changed] == orig[.!info.changed]
@test info.nchanged == count(info.changed)
mag_median = median(ph.mag)
@test count(info.changed[ph.mag.≥mag_median]) == 0 # only low signal voxels are touched
top_decile = ph.mag .≥ quantile(vec(ph.mag), 0.9)
@test maximum(congruence_error(uw, orig)[top_decile]) == 0

# the correction has to move the phase towards the true field
align(x) = x .- 2π * round(median(x .- truth) / 2π)
rmse(x) = sqrt(sum(abs2, align(x) .- truth) / length(x))
@test rmse(uw) < 0.7 * rmse(orig)

## :relocate moves the cut out of the tissue without leaving congruence
bright = ph.mag .> mag_median
for noise in (0.0, 0.03)
    phn = noise == 0 ? ph : vein_phantom(; noise)
    uw_romeo = unwrap(phn.phase; mag=phn.mag)
    uw_rl = copy(uw_romeo)
    info_rl = fix_singularities!(uw_rl; mag=phn.mag, mode=:relocate)
    @test info_rl.nfixed > 0
    @test maximum(congruence_error(uw_rl, uw_romeo)) < 1e-4
    @test uw_rl[.!info_rl.changed] == uw_romeo[.!info_rl.changed]
    @test residues(uw_rl) == residues(uw_romeo)
    area_romeo = weighted_cut_area(uw_romeo, phn.mag; mask=bright)
    area_rl = weighted_cut_area(uw_rl, phn.mag; mask=bright)
    total_romeo = weighted_cut_area(uw_romeo, phn.mag)
    total_rl = weighted_cut_area(uw_rl, phn.mag)
    @info "weighted cut area, noise=$noise" above_median_romeo=area_romeo above_median_relocate=area_rl total_romeo total_relocate=total_rl
    @test area_rl ≤ area_romeo
    @test total_rl < total_romeo
end

## detection on the complex-smoothed signal (`sigma`)
# noise residues annihilate as ± pairs inside the kernel
noisy = let ramp = [0.3I[1] + 0.2I[2] - 0.1I[3] for I in CartesianIndices((30, 30, 30))]
    seed = [sin(13I[1]) + cos(7I[2] + 2I[3]) for I in CartesianIndices((30, 30, 30))] # deterministic
    seed2 = [cos(11I[1] + 3I[3]) - sin(5I[2]) for I in CartesianIndices((30, 30, 30))]
    S = cis.(ramp) .+ 0.9 .* complex.(seed, seed2)
    (phase=angle.(S), mag=abs.(S))
end
@test sum(abs, residues(noisy.phase)) > 100
@test sum(abs, detect_singularities(noisy.phase; mag=noisy.mag, sigma=1).residues) <
      0.2 * sum(abs, residues(noisy.phase))

# the vessel singularities of the phantom survive a kernel smaller than the vessel
s_smooth = detect_singularities(ph.phase; mag=ph.mag, sigma=0.7)
inside(a, b) = all(v -> any(w -> maximum(abs.(Tuple(CartesianIndices(size(ph.phase))[v] -
                                               CartesianIndices(size(ph.phase))[w]))) <= 2, b), a)
@test count(singularity_mask(s_smooth)) > 0
@test inside(findall(singularity_mask(s_smooth)), findall(singularity_mask(detect_singularities(ph.phase))))

# and the correction can be driven from the smoothed detection
uw_ds = unwrap(ph.phase; mag=ph.mag)
orig_ds = copy(uw_ds)
info_ds = fix_singularities!(uw_ds; mag=ph.mag, mode=:cascade, detection_sigma=0.7)
@test uw_ds[.!info_ds.changed] == orig_ds[.!info_ds.changed]
@test info_ds.nloops < info.nloops # fewer, cleaner lines than without smoothing

## negative control: 1mm, 3T, short TE should not produce singularities at all
lowres = vein_phantom(; sz=(24, 24, 12), voxelsize=1.0, radius=0.5, B0=3.0, TE=8e-3)
@test sum(abs, residues(lowres.phase)) == 0

## persistence: a ring that appears and grows over the echoes is physical,
## noise residues are independent between echoes
function echo_train(; sz=(40, 32, 16), radii=(0.0, 3.5, 4.5, 5.5), noise=0.08, seed=1)
    rng = MersenneTwister(seed)
    c = (14.0, (sz[2] + 1) / 2, (sz[3] + 1) / 2)
    S = zeros(ComplexF64, sz..., length(radii))
    for (i, R) in enumerate(radii), I in CartesianIndices(sz)
        ρ = hypot(I[1] - c[1], I[2] - c[2])
        dz = I[3] - c[3]
        ring = R > 0 ? complex(ρ - R, dz) / sqrt((ρ - R)^2 + dz^2 + 1) : 1.0 + 0im
        lowsnr = I[1] ≥ 28
        S[I, i] = cis(0.2I[1] + 0.1I[2]) * ring * (lowsnr ? 0.2 : 1.0) +
                  (lowsnr ? noise * complex(randn(rng), randn(rng)) : 0)
    end
    return (; phase=angle.(S), mag=abs.(S))
end
et = echo_train()
info_p = fix_singularities!(copy(et.phase); mag=et.mag, mode=:mask)
counts = Dict((:ring, true) => 0, (:ring, false) => 0, (:noise, true) => 0, (:noise, false) => 0)
for e in info_p.echoes, (l, loop) in enumerate(e.loops)
    kind = any(v -> CartesianIndices(size(et.phase)[1:3])[v][1] ≥ 26, loop.voxels) ? :noise : :ring
    counts[(kind, e.persistent[l])] += 1
end
@info "persistence classification" ring_persistent=counts[(:ring, true)] ring_transient=counts[(:ring, false)] noise_persistent=counts[(:noise, true)] noise_transient=counts[(:noise, false)]
@test counts[(:ring, true)] == 3 && counts[(:ring, false)] == 0 # echoes 2 to 4
@test counts[(:noise, false)] > 10
@test counts[(:noise, true)] < 0.3 * (counts[(:noise, true)] + counts[(:noise, false)])
@test info_p.npersistent + info_p.ntransient == info_p.nloops
# only persistent loops are corrected
uw_p = copy(et.phase)
info_p = fix_singularities!(uw_p; mag=et.mag, mode=:relocate, gate=:none)
@test info_p.nfixed ≥ 3
@test maximum(congruence_error(uw_p, et.phase)) < 1e-4
info_np = fix_singularities!(copy(et.phase); mag=et.mag, mode=:relocate, gate=:none, persistence=false)
@test info_np.ntransient == 0
@test info_np.nfixed > info_p.nfixed

## 4D
ph4 = cat(ph.phase, ph.phase; dims=4)
mag4 = cat(ph.mag, ph.mag; dims=4)
uw4 = unwrap(ph4; mag=mag4, TEs=[1, 2])
orig4 = copy(uw4)
info4 = fix_singularities!(uw4; mag=mag4, mode=:mask)
@test size(info4.singularities) == size(ph4)
@test info4.nchanged == 0 && uw4 == orig4
info4 = fix_singularities!(uw4; mag=mag4, mode=:cascade)
@test size(info4.delta) == size(ph4)
@test size(info4.weights) == size(ph4)
@test info4.weights[info4.changed] == zeros(Float32, count(info4.changed))
@test uw4[.!info4.changed] == orig4[.!info4.changed]
@test info4.nfixed > 0

## :relocate also regrows a patch component without a fixed neighbour
ring = [atan(z - 3, hypot(x - 4, y - 4) - 1.5) for x in 1:7, y in 1:7, z in 1:5]
ring[4, 4, 3] += 20π
uw_ring = copy(ring)
fix_singularities!(uw_ring; mode=:relocate)
@test all(abs.(rem2pi.(uw_ring .- ring, RoundNearest)) .< 1e-6)
@test abs(uw_ring[4, 4, 3] - ring[4, 4, 3]) > 10π

## detection only needs no magnitude scale
@test fix_singularities!(zeros(4, 4, 4); mode=:mask, mag=fill(NaN, 4, 4, 4), gate=:none) isa NamedTuple

end
