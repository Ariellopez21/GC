# =========================
# Graham Scan - Convex Hull
# =========================
using BenchmarkTools
using Plots
include("../basicUtils/matrixRandomPoints.jl")
include("../plotting/plotPoints.jl")
include("../plotting/plotPolygon.jl")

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

    # Representamos puntos como tuplas (x,y) + índice original
    T = promote_type(eltype(P), Float64)  # por seguridad en atan2
    pts = [((T(P[i,1]), T(P[i,2])), i) for i in 1:n]

    # --- pivot: y mínima y luego x mínima ---
    pivot_i = argmin([(P[i,2], P[i,1]) for i in 1:n])
    p0 = (T(P[pivot_i,1]), T(P[pivot_i,2]))

    # --- ordenar por ángulo respecto al pivot (y por distancia desc como tie-breaker) ---
    others = filter(t -> t[2] != pivot_i, pts)
    with_angles = map(others) do (p,i)
        dx, dy = p[1]-p0[1], p[2]-p0[2]
        (p, i, atan(dy, dx), dist2(p, p0))
    end
    sort!(with_angles, by = x -> (x[3], -x[4]))  # ángulo asc, distancia desc

    # --- si collinear=:drop, quedarse con el más lejano por cada ángulo ---
    if collinear == :drop && !isempty(with_angles)
        compact = Vector{typeof(with_angles[1])}()
        i = 1
        while i <= length(with_angles)
            j = i + 1
            while j <= length(with_angles) && with_angles[j][3] == with_angles[i][3]
                j += 1
            end
            push!(compact, with_angles[i])  # ya es el más lejano por el sort
            i = j
        end
        with_angles = compact
    end

    # Casos degenerados
    if isempty(with_angles)
        CH = reshape(collect(p0), 1, 2)
        return return_indices ? (CH, [pivot_i]) : CH
    elseif length(with_angles) == 1
        p1 = with_angles[1][1]
        CH = vcat(reshape(collect(p0),1,2), reshape(collect(p1),1,2))
        idxs = [pivot_i, with_angles[1][2]]
        return return_indices ? (CH, idxs) : CH
    end

    # --- stack de puntos (tuplas) e índices ---
    stack_pts = Vector{NTuple{2,T}}()
    stack_idx = Int[]

    push!(stack_pts, p0);                     push!(stack_idx, pivot_i)
    push!(stack_pts, with_angles[1][1]);      push!(stack_idx, with_angles[1][2])

    # regla de giro (estricta si :drop)
    turn_bad(p,q,r) = (collinear == :drop) ? (orientation(p,q,r) <= 0) : (orientation(p,q,r) < 0)

    for k in 2:length(with_angles)
        r, r_i = with_angles[k][1], with_angles[k][2]
        while length(stack_pts) >= 2 && turn_bad(stack_pts[end-1], stack_pts[end], r)
            pop!(stack_pts); pop!(stack_idx)
        end
        push!(stack_pts, r); push!(stack_idx, r_i)
    end

    if !ccw
        reverse!(stack_pts); reverse!(stack_idx)
    end

    # empaquetar como matriz m×2 (sin repetir el primero al final)
    CH = Array{T}(undef, length(stack_pts), 2)
    @inbounds for i in 1:length(stack_pts)
        CH[i,1] = stack_pts[i][1]
        CH[i,2] = stack_pts[i][2]
    end
    return return_indices ? (CH, stack_idx) : CH
end

function main(nro::Int)
    # Archivo donde se guardarán los resultados
    open("project/tiempo_ejecucion.txt", "w") do file
        # Cabecera del archivo
        println(file, "Cantidad de puntos (cant), Tiempo de ejecución (s)")

        # Repetir nro veces
        for i in 1:nro
            cant = 50 * i  # Aumentar la cantidad de puntos con cada iteración

            # Generar puntos aleatorios
            P = matrixRandomPoints(cant; range=(-10, 10))
            
            # Medir tiempo de ejecución
            time_taken = @belapsed convex_hull($P; collinear=:drop, ccw=true)  # Usa $P para evitar problemas con variables globales
            
            # Guardar el tiempo en el archivo
            println(file, "$cant, $time_taken")
        end
    end
    
    println("Tiempo de ejecución guardado en tiempo_ejecucion.txt")
end

# Ejecuta main() solo cuando se corre este archivo directamente
if !isinteractive()
    main(10)
end
