# ext/RiemannBasinsMakieExt.jl
#
# Makie extension of RiemannBasins.jl: loaded when Makie is loaded, which
# happens with any Makie backend (`using CairoMakie` for static files,
# `using GLMakie` for interactive windows).  Backend-independent pictures only.

module RiemannBasinsMakieExt

using RiemannBasins
using Makie
using Colors

const RB = RiemannBasins

_darken(c::RGB, t) = RGB(t * red(c), t * green(c), t * blue(c))
_lighten(c::RGB, t) = RGB(t + (1 - t) * red(c), t + (1 - t) * green(c), t + (1 - t) * blue(c))

function RB.tower_sphere_portrait(T::RB.CubicalTower;
        levels = [last(T.levels)],
        components::Bool = false,
        edges::Bool = true,
        azimuth::Real = 0.3π,
        elevation::Real = 0.12π,
        refine_to::Int = 6,
        show_plot::Bool = true,
        savepath::AbstractString = "",
        px_per_unit::Real = 2,
        panel_size::Int = 420,
        titles::Bool = true,
        jcolor = RGB(0.13, 0.13, 0.16),
        fov::Real = 24,
        dist::Real = 5.2)

    levels = collect(levels)
    okabe  = RB.okabe_ito_colors()
    pal    = [c for c in okabe if !(red(c) < 0.05 && green(c) < 0.05 && blue(c) < 0.05)]  # no black
    basin  = [_lighten(pal[mod1(k, length(pal))], 0.55) for k in 1:length(T.attractors)]
    compc  = [_darken(pal[mod1(k + length(T.attractors), length(pal))], 0.7) for k in 1:length(pal)]
    # unit vector from the centre of the sphere towards the viewer
    vdir = (cos(elevation) * cos(azimuth), cos(elevation) * sin(azimuth), sin(elevation))
    front(p) = p[1] * vdir[1] + p[2] * vdir[2] + p[3] * vdir[3]
    up = abs(sin(elevation)) > 0.99 ? Vec3f(0, 1, 0) : Vec3f(0, 0, 1)

    fig = Figure(; size = (panel_size * length(levels), panel_size + (titles ? 30 : 0)),
                 figure_padding = 4)
    for (i, s) in enumerate(levels)
        quads, kind, label, cellid = RB._tower_quads(T, s; refine_to = refine_to)
        titles && Label(fig[1, i], "s = $s"; fontsize = 20, tellwidth = false)
        ax = LScene(fig[2, i]; show_axis = false,
                    scenekw = (camera = cam3d!, center = false))

        # faces of the visible hemisphere, flat colour per cell
        V = Point3f[]; F = Vector{Int}[]; C = RGB{Float32}[]
        for (q, Q) in enumerate(quads)
            ctr = ((Q[1] .+ Q[2] .+ Q[3] .+ Q[4]) ./ 4)
            front(ctr) > -0.02 || continue
            col = kind[q] == 1 ? basin[label[q]] :
                  (components ? compc[mod1(label[q], length(compc))] : jcolor)
            b = length(V)
            for p in Q
                push!(V, Point3f(p...)); push!(C, RGB{Float32}(col))
            end
            push!(F, [b + 1, b + 2, b + 3]); push!(F, [b + 1, b + 3, b + 4])
        end
        mesh!(ax, V, permutedims(reduce(hcat, F)); color = C, shading = NoShading)

        # boundary of each cell: sides of its sub-squares not shared with
        # another sub-square of the same cell
        if edges
            count = Dict{Tuple{NTuple{3,Float64},NTuple{3,Float64},Int},Int}()
            key(a, b, id) = a < b ? (a, b, id) : (b, a, id)
            for (q, Q) in enumerate(quads)
                ctr = ((Q[1] .+ Q[2] .+ Q[3] .+ Q[4]) ./ 4)
                front(ctr) > 0.0 || continue
                for j in 1:4
                    k = key(Q[j], Q[mod1(j + 1, 4)], cellid[q])
                    count[k] = get(count, k, 0) + 1
                end
            end
            segs = Point3f[]
            for ((a, b, _), m) in count
                m == 1 || continue
                push!(segs, Point3f((1.002 .* a)...)); push!(segs, Point3f((1.002 .* b)...))
            end
            isempty(segs) || linesegments!(ax, segs; color = (:black, 0.35), linewidth = 0.4)
        end

        cam = cameracontrols(ax.scene)
        cam.fov[] = fov
        update_cam!(ax.scene, cam, Vec3f((dist .* vdir)...), Vec3f(0, 0, 0), up)
    end
    colgap!(fig.layout, 0)
    titles && rowgap!(fig.layout, 0)
    show_plot && display(fig)
    isempty(savepath) || save(savepath, fig; px_per_unit = px_per_unit)
    return fig
end

end # module
