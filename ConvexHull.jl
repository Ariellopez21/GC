# =========================
# Graham Scan - Convex Hull
# =========================

include("./basicUtils/matrixRandomPoints.jl")
include("./plotting/plotPoints.jl")
include("./plotting/plotPolygon.jl")

"""
    orientation(p, q, r) -> Int

Signo del producto cruz (orientación) de los puntos `p`, `q`, `r`.

Retorna:
- `1`  si p→q→r es giro a la izquierda (CCW)
- `-1` si p→q→r es giro a la derecha (CW)
- `0`  si son colineales
"""
@inline function orientation(p, q, r)
    det = (q[1] - p[1]) * (r[2] - p[2]) - (q[2] - p[2]) * (r[1] - p[1])
    return sign(det) |> Int
end

"""
    dist2(a, b) -> T

Distancia euclidiana al cuadrado entre `a` y `b`. Útil para comparar sin usar raíces.
"""
@inline dist2(a, b) = (a[1]-b[1])^2 + (a[2]-b[2])^2

"""
    convex_hull(P::AbstractMatrix{<:Real};
                collinear::Symbol = :drop,
                return_indices::Bool = false,
                ccw::Bool = true)

Calcula la **envolvente convexa** de una nube de puntos (nx2) usando el **Algoritmo de Graham**.

Parámetros (keywords):
- `collinear`: `:drop` (default) colapsa puntos colineales a los extremos;
               `:keep` conserva colineales sobre el borde (más vértices).
- `return_indices`: si `true`, retorna también los índices originales de P.
- `ccw`: si `true` el casco sale antihorario (CCW); si `false` horario (CW).

Retorno:
- Si `return_indices=false`: `CH::Matrix{T}` (mx2) con los vértices de la envolvente ordenados y sin cerrar (primer y último NO se repiten).
- Si `return_indices=true`: `CH, idxs` donde `idxs::Vector{Int}` mapea filas de `CH` a filas originales de `P`.

Notas:
- Si `length(P) < 3`, retorna los puntos únicos.
- Complejidad: O(n log n).
"""
function convex_hull(P::AbstractMatrix{<:Real};
                     collinear::Symbol = :drop,
                     return_indices::Bool = false,
                     ccw::Bool = true)

    @assert size(P,2) == 2 "convex_hull: se espera una matriz nx2."
    n = size(P,1)
    n == 0 && return return_indices ? (similar(P,0,2), Int[]) : similar(P,0,2)

    # --- Copia a un vector de (punto, índice) para ordenar y rastrear ---
    points = [(P[i, :], i) for i in 1:n]

    # --- Pivot: y mínimo, luego x mínimo ---
    # índice del punto con y mínimo; en empate, x mínimo (lexicográficamente)
    pivot_i = argmin([(row[2], row[1]) for row in eachrow(P)])
    p0 = P[pivot_i, :]

    # --- Ángulo polar y distancia al pivot ---
    # Orden primario: ángulo (atan2(dy, dx)), secundario: distancia descendente (para :drop)
    with_angles = map(points) do (pt, i)
        dx, dy = pt[1]-p0[1], pt[2]-p0[2]
        ang = atan(dy, dx)
        d2  = dx*dx + dy*dy
        (pt, i, ang, d2)
    end

    sort!(with_angles, by = x -> (x[3], -x[4]))  # por ángulo asc, y más lejos primero

    # Elimina el pivot en la lista ordenada (si apareció como primero por distancia 0)
    with_angles = filter(x -> !(x[1][1]==p0[1] && x[1][2]==p0[2]), with_angles)

    # --- Deduplicar colineales por ángulo si se pide :drop (conservar solo el más lejano) ---
    if collinear == :drop
        compact = Vector{typeof(with_angles[1])}()
        i = 1
        while i <= length(with_angles)
            j = i + 1
            # agrupar mismos ángulos
            while j <= length(with_angles) && with_angles[j][3] == with_angles[i][3]
                j += 1
            end
            # del grupo [i, j-1], ya están por distancia descendente → tomar el primero (más lejano)
            push!(compact, with_angles[i])
            i = j
        end
        with_angles = compact
    end

    # Si tras deduplicar quedan < 1, no hay casco útil
    if isempty(with_angles)
        CH = reshape(p0, 1, 2)
        return return_indices ? (CH, [pivot_i]) : CH
    end

    # --- Stack para construir el casco ---
    stack_pts = Vector{eltype(P)}()
    stack_idx = Int[]
    # push pivot
    push!(stack_pts, p0); push!(stack_idx, pivot_i)

    # agregar el primero del orden angular
    push!(stack_pts, with_angles[1][1]); push!(stack_idx, with_angles[1][2])

    # regla de giro:
    # - si collinear = :drop → usar <= 0 para mantener giro estrictamente a la izquierda
    # - si collinear = :keep → usar < 0 (permitir colineales)
    function turn_test(p, q, r)
        s = orientation(p, q, r)
        return (collinear == :drop) ? (s <= 0) : (s < 0)
    end

    for k in 2:length(with_angles)
        r, r_i = with_angles[k][1], with_angles[k][2]
        while length(stack_pts) >= 2 && turn_test(stack_pts[end-1], stack_pts[end], r)
            pop!(stack_pts); pop!(stack_idx)
        end
        push!(stack_pts, r); push!(stack_idx, r_i)
    end

    # Asegurar sentido CCW según flag
    if !ccw
        # invertir excepto que podríamos querer comenzar en el más bajo;
        # para graficar normalmente te da igual el inicio, importa el orden relativo
        reverse!(stack_pts); reverse!(stack_idx)
    end

    # Empaquetar como matriz mx2
    CH = reduce(vcat, (reshape(p,1,2) for p in stack_pts))
    return return_indices ? (CH, stack_idx) : CH
end

# -------------------------
# Variante para vectores
# -------------------------
"""
    convex_hull(points::AbstractVector{<:AbstractVector{<:Real}}; kwargs...)

Versión *azúcar sintáctico* para un vector de puntos tipo `[ [x1,y1], [x2,y2], ... ]`.
Convierte internamente a matriz y llama al método principal.
"""
function convex_hull(points::AbstractVector{<:AbstractVector{<:Real}}; kwargs...)
    @assert all(length(p)==2 for p in points) "Cada punto debe tener longitud 2."
    T = promote_type(map(eltype, points)...)
    P = Array{T}(undef, length(points), 2)
    @inbounds for (i, p) in enumerate(points)
        P[i,1] = p[1]; P[i,2] = p[2]
    end
    return convex_hull(P; kwargs...)
end

P = matrixRandomPoints(50; range=(-10,10))     # nx2 (Int)
CH = convex_hull(P; collinear=:drop, ccw=true)  # mx2 listo para graficar

# Si alguna vez necesitas rastrear índices originales:
#CH, idxs = convex_hull(P; collinear=:drop, ccw=true, return_indices=true)
