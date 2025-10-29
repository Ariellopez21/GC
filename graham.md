# grahamScan

## Bloque 3

```python
    others = filter(t -> t[2] != pivot_i, pts)
    with_angles = map(others) do (p,i)
        dx, dy = p[1]-p0[1], p[2]-p0[2]
        (p, i, atan(dy, dx), dist2(p, p0))
    end
    sort!(with_angles, by = x -> (x[3], -x[4]))
```

### Explicación

- `others`: Filtra al pivote usando el índice `pivot_i` obtenido de `argmin`. Es decir, todos los puntos pertenecen a `others` excepto `p0`.
- `with_angles`: Mapea `others` para dividirlo su contenido en dos variables `p` y `i`.
  - `p`: El primer argumento de `others`, o sea, una tupla `(x, y)` de las coordenadas del punto.
  - `i`: El segundo argumento de `others`, o sea, el índice con el que está categorizado inicialmente cada punto de la matriz `P`.
  - `dx, dy`: Distancia entre cada elemento $p_{i}$ y el pivote $p_{0}$.
  - `(p, i, atan(dy, dx), dist2(p, p0))`: `with_angles` se guarda como una **tupla-4** con los dos argumentos antes explicados y con el resultado de aplicar `tan2` entre las distancias obtenidas y el resultado de aplicar `dist2` entre los puntos $p_{i}$ y el pivote $p_{0}$.
  - `sort!`: Ordena `with_angles` primero por ángulo ascendente (polar) y si hay empate, por distancia euclidiana, tomando a los más lejanos primero.

## Bloque 4

```python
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
```

### Explicación

El argumento de la función convexHull `collinear` ya está definido por defecto como `:drop`, de ser así, o sea, de especificar que se quiere eliminar los puntos colineales (y quedarnos solo con los puntos extremos), entramos a la función.
En la función tenemos un doble ciclo que puede dictaminar que la función aumente a un orden $\mathcal{O}(n^{2})$ sin embargo este no es el caso porque el primer ciclo recorre toda la lista ordenada de puntos y el segundo ciclo solo entra sí encuentra colineales, lo que, en el caso promedio de las situaciones, termina resultando en un orden $\mathcal{O}(n)$.

## Bloque 5

```python
    if isempty(with_angles)
        CH = reshape(collect(p0), 1, 2)
        return return_indices ? (CH, [pivot_i]) : CH
    elseif length(with_angles) == 1
        p1 = with_angles[1][1]
        CH = vcat(reshape(collect(p0),1,2), reshape(collect(p1),1,2))
        idxs = [pivot_i, with_angles[1][2]]
        return return_indices ? (CH, idxs) : CH
    end
```

Casos degenerados puede analizarse un poco más a ver si entra  o no, o si se puede mejorar...

## Bloque 6

```python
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
```

### Explicación

- `stack_pts`: Es una tupla que toma commo referencia la variable `T` con anterioridad, para copiarla en su completitud.
- `stack_idx`: Es una lista de los índices, inicialmente vacía.
- `push!`: Es una función que su finalidad es: darle una estructura de datos, e ingresarle un dato que corresponde al tipo de datos que hay dentro. En este caso estamos insertando en `stack_pts` los puntos `(x,y)` del punto $p_{i}$, con $i = 1$ y el pivote $p_{0}$; Adicionalmente, en `stack_idx` se ingresan los índices de $p_{i}$ y $p_{0}$.
- `turn_bad` es una función que obtiene su valor a través de una serie de condicionales lógicas.

#### `turn_bad`

`turn_bad` comienza con la condición de puntos colineales, nos pondremos en el caso de que queremos que los puntos colineales colapsen, lo que termina implicando que sí tenemos una serie de puntos colineales, vamos a dropear todos excepto los extremos.

La gran diferencia entre `? (orientation(p,q,r) <= 0) : (orientation(p,q,r) < 0)` es que sí estamos en la condición mencionada entraremos a la operación lógica `(orientation(p,q,r) <= 0)` pero  sí no queremos descartar colineales entramos en `(orientation(p,q,r) < 0)`.

Nótese que ahora debemos ingresar a `orientation`:

```python
@inline function orientation(p, q, r)
    det = (q[1] - p[1]) * (r[2] - p[2]) - (q[2] - p[2]) * (r[1] - p[1])
    return sign(det) |> Int
end
```

Donde a partir de la obtención del determinante entre un segmento $\vec{pq}$ y un punto $\vec{r}$ obtendremos el signo de dicha evaluación.

Esto nos entrega una valiosa información:

- Sí el resultado es `-1` la orientación entre el segmento y el punto es hacia la derecha.
- Sí el resultado es `1` la orientación entre el segmento y el punto es hacia la izquierda.
- Sí el resultado es `0` el punto es colineal al segmento.

Bajo la premisa de `(orientation(p,q,r) <= 0)`, entendemos que:

- Sí el signo de la evaluación es `-1` o `0`, la sentencia lógica indica: `-1 <= 0` o `0 <= 0`, lo que es verdadero, retornando un valor `true` a `turn_bad`.
- Por el contrario, sí el signo de la evaluación es `1`, la sentencia lógica es `1 <= 0`, lo cual es falso, entregando el valor `false` a `turn_bad`.

¿Qué significa esto? `turn_bad` solo será verdad cuando el giro sea erróneo, debido a que necesitamos esta condición para **eliminar los puntos que no sean pertenecientes a la envolvente convexa**.
