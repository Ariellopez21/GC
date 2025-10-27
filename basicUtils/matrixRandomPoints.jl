using Random

"""
    matrixRandomPoints(n; range=(-10,10))

Genera y retorna una matriz aleatoria de tamaño `nx2`, donde cada fila
representa un punto (x, y).

# Parámetros
- `n::Int`: número de puntos.
- `range::Tuple{<:Real,<:Real}=(-10,10)`: intervalo de generación.

# Retorna
- `Matrix{Int}`
"""
function matrixRandomPoints(n::Int;
                            range::Tuple{<:Real,<:Real}=(-10, 10))
    @assert n > 0 "El número de puntos debe ser mayor que cero."
    @assert length(range) == 2 && range[1] < range[2] "El rango debe ser (mínimo, máximo)."
    a, b = range
    return rand(a:b, n, 2)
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