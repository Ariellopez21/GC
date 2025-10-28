using Random

"""
    matrixRandomPoints(n; range=(-10,10))

Genera y retorna una matriz aleatoria de tamaño `nx2`, donde cada fila
representa un punto (x, y).

# Parámetros
- `n::Int`: número de puntos.
- `range::{Int}=100`: intervalo de generación de [0,range).

# Retorna
- `Matrix{Float64}`
"""
function matrixRand(n::Int; range::Int=1000)
    @assert n > 0 "El número de puntos debe ser mayor que cero."
    @assert range > 1 "El rango debe ser positivo > 1."
    return rand(n, 2) * range
end

"""
function main()
    println("Ejemplo de uso de matrixRandomPoints")
    println("\n🔹 Matriz de enteros:")
    M_int = matrixRandomPoints(5; range=(-5,5))
    println(M_int)
end

if !isinteractive()
    main()
end
"""