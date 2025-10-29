using Plots

# Función para leer los datos del archivo y graficar
function plotComplexity(file_path::String)
    # Leer los datos del archivo
    puntos = Int[]  # Para almacenar las cantidades de puntos
    tiempos = Float64[]  # Para almacenar los tiempos de ejecución

    # Abrir el archivo y leer línea por línea
    open(file_path, "r") do file
        # Saltar la cabecera
        readline(file)
        
        # Leer cada línea de datos
        for line in eachline(file)
            # Dividir la línea por el separador '|'
            parts = split(line, ", ")
            cant_puntos = parse(Int, parts[1])  # Convertir la cantidad de puntos
            tiempo = parse(Float64, parts[2])  # Convertir el tiempo

            # Agregar a las listas
            push!(puntos, cant_puntos)
            push!(tiempos, tiempo)
        end
    end

    # Generar la línea de tiempo de ejecución
    plot(puntos, tiempos, seriestype = :line, label="Tiempo de ejecución", xlabel="Cantidad de puntos", ylabel="Tiempo (segundos)", title="Complejidad del Algoritmo de Graham", linewidth=2)

    # Agregar la línea teórica n*log(n)
    nlogn = [x * log(x) / 1800000 for x in puntos]  # Calcular n*log(n) para cada valor de 'puntos'
    plot!(puntos, nlogn, label="Orden nlog(n)", linewidth=2, linestyle=:dash)

    # Ajustar el gráfico para ver la relación de complejidad
    plot!(xscale=:log10, yscale=:log10, legend=:topleft)

    # Guardar el gráfico
    savefig("output/complejidad_algoritmo.png")
    println("Gráfico de complejidad guardado!")
end
