using BenchmarkTools

# Importar funciones necesarias
include("../basicUtils/matrixRandomPoints.jl")
include("../project/convexHull.jl")
include("../plotting/plotComplexity.jl")

function executionTime(nro::Int)
    # Archivo donde se guardarán los resultados
    open("time/time_execution.txt", "w") do file
        # Cabecera del archivo
        println(file, "Cantidad de puntos, Tiempo de ejecución (segundos)")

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

function main()
    #executionTime(150)
    plotComplexity("time/time_execution.txt")
end

# Ejecuta main() solo cuando se corre este archivo directamente
if !isinteractive()
    main()
end
