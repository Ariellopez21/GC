using Plots
#include(joinpath(@__DIR__, "..", "basicUtils", "matrixRandomPoints.jl")) esto es flexear xD
include("../basicUtils/matrixRandomPoints.jl")

"""
    plot_points(P; ms=6, mcolor=:red, show_axes=true, title="Puntos")

Dibuja únicamente los puntos de `P` (matriz nx2 con filas = (x,y)).

Parámetros:
- `P::AbstractMatrix{<:Real}`: matriz nx2.
- `ms`: tamaño de marcador.
- `mcolor`: color de los puntos.
- `show_axes`: muestra ejes X=0 e Y=0.
- `title`: título del gráfico.
"""
function plot_points(P::AbstractMatrix{<:Real};
                     ms::Real=6, mcolor=:red, show_axes::Bool=true,
                     title::AbstractString="Puntos")

    @assert size(P,2) == 2 "Se espera una matriz nx2 (columnas x e y)."
    n = size(P,1)
    @assert n ≥ 1 "Se requiere al menos un punto."

    x, y = P[:,1], P[:,2]

    # límites simétricos para ver los 4 cuadrantes
    m = max(maximum(abs, x), maximum(abs, y))
    m = m == 0 ? 1 : m
    pad = 0.2m
    lims = (-m - pad, m + pad)

    plt = plot(xlims=lims, ylims=lims, aspect_ratio=:equal,
               legend=false, title=title)
    scatter!(x, y; ms=ms, mc=mcolor)

    if show_axes
        hline!([0], lc=:gray, ls=:dash)
        vline!([0], lc=:gray, ls=:dash)
    end

    return plt
end

# ------------------- Programa principal ---------------------
function main()
    P::Matrix{Int} = matrixRandomPoints(20;range=(-10,10))

    plt = plot_points(P; ms=7, mcolor=:blue, title="Nube de puntos")
    savefig(plt, "output/points.png")
    println("Gráfico guardado!")

end
"""
# Ejecuta main() solo cuando se corre este archivo directamente
if !isinteractive()
    main()
end
"""