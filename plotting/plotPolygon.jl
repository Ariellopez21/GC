using Plots
include("../basicUtils/matrixRandomPoints.jl")

"""
    plot_polygon(P; close=true, fill=false, color=:black, mcolor=:red,
                 lw=2, ms=5, fillalpha=0.15, show_axes=true, label=true)

Grafica un polígono simple a partir de una matriz `P` de tamaño n×2, donde
cada fila representa un vértice (x, y) en orden.

# Argumentos
- `P::AbstractMatrix{<:Real}`: matriz n×2 de coordenadas.
- `close::Bool=true`: cierra el polígono uniendo el último con el primero.
- `fill::Bool=false`: rellena el interior del polígono.
- `color`: color de borde.
- `mcolor`: color de los vértices (markers).
- `lw`: grosor de línea.
- `ms`: tamaño de marcador.
- `fillalpha`: transparencia del relleno.
- `show_axes`: muestra ejes X e Y en 0.
- `label`: muestra etiquetas en la leyenda.

"""
function plot_polygon(P::AbstractMatrix{<:Real};
                      close::Bool=true, fill::Bool=false,
                      color=:black, mcolor=:red, lw::Real=2, ms::Real=5,
                      fillalpha::Real=0.15, show_axes::Bool=true, label::Bool=true)

    @assert size(P,2) == 2 "Se espera P con dos columnas (x,y)."
    n = size(P,1)
    @assert n ≥ 2 "Se requieren ≥2 puntos."

    x, y = P[:,1], P[:,2]

    # límites simétricos para ver los 4 cuadrantes
    m = max(maximum(abs, x), maximum(abs, y))
    m = m == 0 ? 1 : m
    pad = 0.2m
    lims = (-m - pad, m + pad)

    plt = plot(xlims=lims, ylims=lims, aspect_ratio=:equal,
               legend=:bottomright, title="Polígono simple")

    # líneas del contorno (polilínea o polígono)
    if close && n ≥ 3
        plot!([x; x[1]], [y; y[1]], lw=lw, color=color, label=label ? "Contorno" : "")
        if fill
            plot!([x; x[1]], [y; y[1]], seriestype=:shape, lw=0,
                  c=color, fillalpha=fillalpha, label=false)
        end
    else
        plot!(x, y, lw=lw, color=color, label=label ? "Polilínea" : "")
    end

    # vértices
    scatter!(x, y, ms=ms, mc=mcolor, label=label ? "Vértices" : "")

    # ejes
    if show_axes
        hline!([0], lc=:gray, ls=:dash, label="")
        vline!([0], lc=:gray, ls=:dash, label="")
    end

    return plt
end

"""
    plot_polygon_segments(P)

Versión simplificada para graficar cualquier serie de puntos (x, y),
sin asumir orden ni cierre.

Ideal para conjuntos no ordenados o dispersos.
"""
function plot_polygon_segments(P::AbstractMatrix{<:Real})
    @assert size(P,2) == 2
    n = size(P,1)
    plt = plot(aspect_ratio=:equal, legend=false)
    for i in 1:n-1
        plot!([P[i,1], P[i+1,1]], [P[i,2], P[i+1,2]], lw=2, color=:black)
    end
    if n ≥ 3
        plot!([P[n,1], P[1,1]], [P[n,2], P[1,2]], lw=2, color=:black) # cierre
    end
    scatter!(P[:,1], P[:,2], mc=:red, ms=5)

    hline!([0], lc=:gray, ls=:dash, label="")
    vline!([0], lc=:gray, ls=:dash, label="")
    
    return plt
end

# --- Programa principal ---
function main()

    P::Matrix{Int} = matrixRandomPoints(20;range=(-10,10))
    
    # --- Ploting ---
    #plt = plot_polygon(P; close=true, fill=false)
    #savefig(plt, "output/polygon_method_1.png")
    #println("Gráfico guardado!")
    plt = plot_polygon_segments(P)
    savefig(plt, "output/polygon_method_2.png")
    println("Gráfico guardado!")
end
"""
# --- Ejecutar solo si se corre directamente ---
if !isinteractive()
    main()
end
"""