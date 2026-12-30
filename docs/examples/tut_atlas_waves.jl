# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ContinuationManifolds
using LinearAlgebra: norm, det

# Predict the area and equator length before halving the radius.
ta_s = sphere_manifold_problem(2)
ta_cover(s, alg) = continue_manifold(s.problem, s.x0, s.p0, alg)
ta_sphere = ta_cover(ta_s, Atlas2D(radius=0.25))
ta_fine = ta_cover(ta_s, Atlas2D(radius=0.125))
function ta_measure(a)
    m = atlas_mesh(a)
    @assert a.status == :exhausted && isempty(m.metadata[:boundary_facets])
    @assert euler_characteristic(m) == 2
    line = only(extract_levelset(a, last, 0).polylines)
    @assert first(line) == last(line) && maximum(abs ∘ last, line) < 1e-11
    return [mesh_area(m), sum(norm, diff(line))]
end
ta_coarse = ta_measure(ta_sphere)
ta_refined = ta_measure(ta_fine)
ta_exact = [4π, 2π]
@assert all(abs.(ta_refined - ta_exact) .< abs.(ta_coarse - ta_exact))
@assert maximum(abs.(ta_refined ./ ta_exact .- 1)) < 0.002
println("Area and equator length are ",
        round.(ta_coarse; digits=5), " and ", round.(ta_refined; digits=5))
##
# Slice the cubic at p₁ = −1 and bracket the zeros of p₂ along the slice.
ta_cubic = folded_cubic_problem()
ta_sheet = ta_cover(ta_cubic, Atlas2D())
ta_folds = extract_fold_curves(ta_sheet)
ta_curve = only(ta_folds.curves)
ta_cusp = norm(only(ta_folds.cusps))
@assert ta_sheet.status == :domain_boundary && ta_cusp < 1e-7
@assert maximum(u -> norm(u - ta_cubic.fold(u[1])), ta_curve) < 1e-7
ta_slice = only(extract_levelset(ta_sheet, u -> u[2], -1).polylines)
function ta_root(l, r)
    for j in 1:48
        mid = (l + r) / 2
        if signbit(l - l^3) == signbit(mid - mid^3)
            l = mid
        else
            r = mid
        end
    end
    return (l + r) / 2
end
ta_w = sort(first.(ta_slice))
ta_brackets = zip(ta_w, ta_w[2:end])
ta_roots = [ta_root(l, r) for (l, r) in ta_brackets
            if signbit(l - l^3) != signbit(r - r^3)]
@assert norm(ta_roots - [-1, 0, 1]) < 1e-11
@assert all(w -> locate_chart(ta_sheet, [w, -1., 0.]) !== nothing, ta_roots)
println("The cusp is within 1e-7 of zero. The states are ",
        round.(Int, ta_roots))
##
# An inscribed square offers no outward step. Proximity can also mislead.
ta_R = 1.0
ta_in = [ta_R * [i, j] / sqrt(2) for i in (-1, 1), j in (-1, 1)]
ta_out = init_enclosing_polygon(ta_R)
@assert all(v -> norm(v) ≈ ta_R, ta_in)
@assert count(v -> norm(v) > ta_R + 8eps(ta_R), ta_in) == 0
@assert length(ta_out.active_vertices) == 4 && ta_out.half_width == 5ta_R/4
ta_gap = 0.001
ta_box = DomainBox(1 => (-1, 1), 2 => (-1, 1))
ta_pair = ManifoldProblem((x, z) -> [z^2 - ta_gap^2], 2; domain=ta_box)
function ta_plane(z)
    a = continue_manifold(ta_pair, [0., 0., z], Atlas2D(radius=0.4))
    @assert a.status == :domain_boundary && 2abs(z) < a.charts[1].radius
    @assert isnothing(locate_chart(a, [0., 0., -z]))
    m = atlas_mesh(a)
    @assert maximum(abs.(m.points[3, :] .- z)) < 1e-11
    @assert mesh_area(m) ≈ 4
    return m
end
ta_low, ta_high = ta_plane(-ta_gap), ta_plane(ta_gap)
@assert maximum(ta_low.points[3, :]) < minimum(ta_high.points[3, :])
println(
    "The squares offer zero and four starts. Both sheets have area four.")
##
# Check Crapper's invariant along a curve of constant height
# to length ratio.
ta_cap = crapper_sheet_problem()
ta_cap_a = ta_cover(ta_cap, Atlas2D())
ta_ratio(u) = u[2] / u[4]
ta_h = ta_ratio([ta_cap.x0; ta_cap.p0])
ta_level = only(extract_levelset(ta_cap_a, ta_ratio, ta_h).polylines)
@assert ta_cap_a.status == :domain_boundary && length(ta_level) > 2
@assert all(isapprox.(extrema(last, ta_level), (1., 2.)))
ta_product = 2π * (1 - 0.2^2) / (1 + 0.2^2)
for (c, h, A, λ) in ta_level
    @assert abs(c^2 * λ - ta_product) < 1e-10 && abs(h/λ - ta_h) < 1e-10
    @assert crapper_profile(A, λ, 0).y - crapper_profile(A, λ, 0.5).y ≈ h
end
println("The capillary product c²λ stays at ", round(ta_product; digits=7))

# Match the fundamental amplitude and dispersion on both resonant branches.
function ta_ripples(σ)
    a = 0.01
    b = σ * a / sqrt(2)
    two = kawahara_two_mode_seed(a, b)
    eight = kawahara_wilton_problem(8; amplitude=a, sign=σ)
    sheet = ta_cover(eight, Atlas2D(radius=0.004, max_charts=100))
    @assert sheet.status == :domain_boundary && length(sheet.charts) > 2
    @assert all(v -> sign(v.center[3]) == σ, sheet.charts)
    @assert two.beta ≈ 1/5 && eight.p0 ≈ two.beta && eight.x0[2] ≈ a
    @assert abs(eight.x0[3] / a - σ / sqrt(2)) < 0.001
    @assert abs(eight.x0[end] - 4/5) < a
    tail = norm(eight.tail([eight.x0; eight.p0]))
    @assert tail < 1e-12 < hypot(a*b, b^2/2)
    @assert 0 < abs(two.c - eight.x0[end]) < 1e-5
    println("Branch ", σ, " has speeds ",
            round.([two.c, eight.x0[end]]; digits=8),
            " at two and eight modes.")
end
ta_ripples(-1)
ta_ripples(1)
##
# Cut the unit half-width cube.
# Compare both planar cells before moving to S³.
ta_cube = init_enclosing_cube(3, 0.8)
ta_cut = clip_polytope(ta_cube, ones(3), 1., 7)
@assert length(ta_cut.vertices) == 7 && length(ta_cut.edges) == 12
@assert size(ta_cut.A, 1) == 7 && polytope_volume(ta_cut) ≈ 20/3
@assert all(i -> count(rows -> i in rows, ta_cut.incidences) >= 3, 1:7)
ta_k2 = ta_cover(ta_s, AtlasKD(2))
@assert ta_k2.status == :exhausted && ta_sphere.edges == ta_k2.edges
@assert length(ta_sphere.cells) == length(ta_k2.cells)
for (p, d) in zip(ta_sphere.cells, ta_k2.cells)
    @assert length(p.vertices) == length(d.vertices)
    @assert all(v -> any(w -> norm(v-w) < 1e-10, d.vertices), p.vertices)
end
ta_k3 = AtlasKD(3; radius=0.4, adapt_radius=false)
ta_three = ta_cover(sphere_manifold_problem(3), ta_k3)
ta_tet = atlas_mesh(ta_three)
@assert ta_three.status == :exhausted && all(==(:tetra), ta_tet.kinds)
@assert isempty(ta_tet.metadata[:boundary_facets])
@assert ta_tet.metadata[:skipped] ==
        ta_tet.metadata[:nonmanifold_facets] == 0
function ta_volume(m, j)
    v = m.metadata[:full_points][:, cell_vertices(m, j)]
    E = v[:, 2:4] .- v[:, 1]
    return sqrt(det(transpose(E) * E)) / 6
end
ta_vol = sum(j -> ta_volume(ta_tet, j), 1:n_cells(ta_tet))
@assert abs(ta_vol / (2π^2) - 1) < 0.06
println("Cube volume is 20/3. Sphere volume is ",
        round(ta_vol; digits=5), " from ", n_cells(ta_tet), " tetrahedra.")
