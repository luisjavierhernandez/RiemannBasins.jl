
# Holes of the tower (components of S² ∖ K_s) and the width of K_s between them.
# Uses the internal cell model of RiemannBasins (src/tower.jl).
using RiemannBasins
const RB = RiemannBasins

@inline _idx(f, i, j, n) = (Int(f) - 1) * n * n + Int(i) * n + Int(j) + 1
@inline function _key(q, n)
    q -= 1; f = q ÷ (n * n); r = q % (n * n)
    return (Int32(f + 1), Int32(r ÷ n), Int32(r % n))
end

"""
    tower_holes(T, s) -> (hole, nholes, size, inK)

`hole[q]` = label (1..nholes) of the component of S² ∖ K_s containing the
level-s cell q, or 0 for cells of K_s.  Adjacency: shared edges.
"""
function tower_holes(T, s::Int)
    n = 2^s; N = 6n * n
    ℓ = findfirst(==(s), T.levels)
    inK = falses(N)
    for c in T.cells[ℓ]
        inK[_idx(c..., n)] = true
    end
    hole = zeros(Int32, N); nh = 0; sizes = Int[]
    stack = Int[]
    for q0 in 1:N
        (inK[q0] || hole[q0] != 0) && continue
        nh += 1; hole[q0] = nh; push!(stack, q0); cnt = 0
        while !isempty(stack)
            q = pop!(stack); cnt += 1
            for nb in RB._cell_neighbours(_key(q, n), Int64(n))
                r = _idx(nb..., n)
                if !inK[r] && hole[r] == 0
                    hole[r] = nh; push!(stack, r)
                end
            end
        end
        push!(sizes, cnt)
    end
    return hole, nh, sizes, inK
end

"""
    hole_gaps(hole, inK, s) -> Dict((a,b) => gap)

Multi-source BFS from all hole cells through the cells of K_s; for every pair
of holes a < b whose BFS regions meet, `gap` = least number of cells of K_s
crossed by an edge path from hole a to hole b (a Voronoi-boundary bound,
exact for neighbouring holes).
"""
function hole_gaps(hole, inK, s::Int)
    n = 2^s; N = length(hole)
    lab = copy(hole); dist = fill(typemax(Int32), N)
    queue = Int[]
    for q in 1:N
        if hole[q] != 0
            dist[q] = 0
            # seed only boundary cells of holes
            for nb in RB._cell_neighbours(_key(q, n), Int64(n))
                if inK[_idx(nb..., n)]
                    push!(queue, q); break
                end
            end
        end
    end
    head = 1
    while head <= length(queue)
        q = queue[head]; head += 1
        for nb in RB._cell_neighbours(_key(q, n), Int64(n))
            r = _idx(nb..., n)
            if inK[r] && dist[r] == typemax(Int32)
                dist[r] = dist[q] + 1; lab[r] = lab[q]; push!(queue, r)
            end
        end
    end
    gaps = Dict{Tuple{Int32,Int32},Int}()
    for q in 1:N
        inK[q] || continue
        a = lab[q]; a == 0 && continue
        for nb in RB._cell_neighbours(_key(q, n), Int64(n))
            r = _idx(nb..., n); b = lab[r]
            (b == 0 || b == a) && continue
            g = Int(dist[q]) + Int(dist[r])
            k = a < b ? (a, b) : (b, a)
            gaps[k] = min(get(gaps, k, typemax(Int)), g)
        end
    end
    return gaps
end

# A cell of hole h at level s, and the label of its descendant at a finer level.
function hole_reps(hole, nh, s)
    rep = zeros(Int, nh)
    for q in eachindex(hole)
        h = hole[q]; h != 0 && rep[h] == 0 && (rep[h] = q)
    end
    return rep
end
function descendant_label(q, s, s2, hole2)
    n = 2^s; f, i, j = _key(q, n); k = s2 - s
    return hole2[_idx(f, i << k, j << k, 2^s2)]
end

"""
    contact_persistence(T; s1, smax, minsize = 4, maxgap = 2)

Pairs of holes of K_{s1} (both of at least `minsize` cells) with gap ≤ `maxgap`
cells at level s1, followed through the levels s1..smax: returns the vector of
levels and a matrix gap[pair, level] (gap in cells of that level).
"""
function contact_persistence(T; s1::Int, smax::Int = last(T.levels), minsize::Int = 4, maxgap::Int = 2)
    h1, nh1, sz1, inK1 = tower_holes(T, s1)
    g1 = hole_gaps(h1, inK1, s1)
    rep = hole_reps(h1, nh1, s1)
    pairs = [k for (k, g) in g1 if g <= maxgap && sz1[k[1]] >= minsize && sz1[k[2]] >= minsize]
    levels = s1:smax
    G = fill(-1, length(pairs), length(levels))
    for (m, s) in enumerate(levels)
        if s == s1
            for (p, k) in enumerate(pairs); G[p, m] = g1[k]; end
            continue
        end
        h, nh, sz, inK = tower_holes(T, s)
        g = hole_gaps(h, inK, s)
        for (p, (a, b)) in enumerate(pairs)
            A = descendant_label(rep[a], s1, s, h); B = descendant_label(rep[b], s1, s, h)
            k = A < B ? (A, B) : (B, A)
            G[p, m] = A == B ? 0 : get(g, k, -1)      # -1: no longer neighbours
        end
    end
    return collect(levels), pairs, G
end
