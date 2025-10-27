using Plots
include("matrixRandomPoints.jl")

"""
    linePointOrientation(P::AbstractMatrix{<:Real})

Determina la orientación de un punto r (`P[3,:]`) respecto a un segmento pq (`P[1,:]P[2,:]`) definido.

Se espera una matriz 3x2 donde:
- Fila 1 = p
- Fila 2 = q
- Fila 3 = r

Retorna:
- `1`  → el punto está a la izquierda del segmento.
- `-1` → el punto está a la derecha del segmento.
- `0`  → el punto está sobre la misma línea (colineal).
"""
function linePointOrientation(P::AbstractMatrix{<:Real})::Int64
    @assert size(P) == (3, 2) "Se espera una matriz 3x2 (filas=p,q,r; columnas=x,y)"
    dx_qp = P[2,1] - P[1,1]
    dy_qp = P[2,2] - P[1,2]
    dx_rp = P[3,1] - P[1,1]
    dy_rp = P[3,2] - P[1,2]
    det = dx_qp * dy_rp - dy_qp * dx_rp
    return Int64(sign(det))
end

# --- Graficar resultado ---
function plot_line_point(P::AbstractMatrix{<:Real})
    @assert size(P) == (3, 2) "Se espera una matriz 3x2 (filas=p,q,r; columnas=x,y)"

    p, q, r = eachrow(P)  # separa las filas

    # ---- límites simétricos (todos los cuadrantes) ----
    maxabsx = maximum(abs, P[:, 1])
    maxabsy = maximum(abs, P[:, 2])
    m = max(maxabsx, maxabsy)
    m == 0 && (m = 1)                 # evita rango nulo
    pad = 0.2m                        # pequeño margen
    lims = (-m - pad, m + pad)

    # Graficamos el segmento pq
    plt = plot([p[1], q[1]], [p[2], q[2]],
               label="Segmento pq",
               lw=2, linecolor=:blue,
               legend=:topright,
               xlims=lims, ylims=lims,
               aspect_ratio=:equal,
               title="Orientación punto respecto al segmento")

    # ejes en 0 para ver cuadrantes
    hline!([0], label="", lc=:black, lw=1, ls=:dash)
    vline!([0], label="", lc=:black, lw=1, ls=:dash)

    # Punto p y q
    scatter!([p[1], q[1]], [p[2], q[2]],
             label="P y Q", color=:blue, markersize=6)

    # Punto r
    scatter!([r[1]], [r[2]],
             label="Punto R", color=:red, markersize=8)

    return plt
end

# --- helpers para impresión en el main ---
fmt_point(v) = "($(v[1]), $(v[2]))"

# --- Para imprimir orientación en el main ---
function orientation_label(o::Int)
    o == 1  && return "la IZQUIERDA"
    o == -1 && return "la DERECHA"
    o == 0  && return "COLINEAL"
    return "DESCONOCIDA"  # por si acaso
end

# --- Programa principal ---
function main()
    X::Matrix{Int} = matrixRandomPoints(3;range=(-10,10))

    # p, q, r son las filas de X
    p, q, r = eachrow(X)

    ori = linePointOrientation(X)
    println("Resultado numérico: ", ori)
    println("El punto $(fmt_point(r)) se encuentra a $(orientation_label(ori)) ",
            "del segmento $(fmt_point(p))$(fmt_point(q)).")

    # --- Ploting ---
    plt = plot_line_point(X)
    savefig(plt, "output/line_point.png")
    println("Gráfico guardado!")
end
"""
# --- Ejecutar solo si se corre directamente ---
if !isinteractive()
    main()
end
"""