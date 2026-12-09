# =============================================================================
# fdtd_1d.jl — Motor de la simulación FDTD acústica en 1D
#
# Modelo: un tubo de longitud L a lo largo del eje y.
#   y = 0 : Frontera. Entra el ruido (onda plana hacia +y) y absorbe lo que le llegue.
#   y = L : pared de la bocina. Absorbente o rígida, más la velocidad que emite la bocina.
#
# Ecuaciones (capítulo 12 de los apuntes, solo la componente y):
#     dP/dt = -ρ c² dv/dy          dv/dt = -(1/ρ) dP/dy
#
# Convención de signos: la velocidad v y la intensidad Iy son positivas hacia +y
# (de la Frontera hacia la bocina). El ruido viaja hacia +y; el antirruido, hacia -y.
#
# Contenido:
#   1. Constantes físicas
#   2. Malla
#   3. Señales de excitación
#   4. Estado de la simulación y avance de un paso
#   5. Simulación (lazo cerrado y lazo abierto)
#   6. Utilidades de medida
#   7. Gráficas (aparte de la simulación: solo leen el resultado de `simular`)
#
# Requiere Plots.jl (instalación única:  julia> using Pkg; Pkg.add("Plots")).
# =============================================================================
using Plots

# -----------------------------------------------------------------------------
# 1. Constantes físicas (aire)
# -----------------------------------------------------------------------------
const VELOCIDAD_DEL_SONIDO      = 343.0                                       # m/s
const DENSIDAD_DEL_AIRE         = 1.21                                        # kg/m³
const IMPEDANCIA_CARACTERISTICA = DENSIDAD_DEL_AIRE * VELOCIDAD_DEL_SONIDO    # Z = ρc, Pa·s/m
const PRESION_DE_REFERENCIA     = 20e-6                                       # Pa
const INTENSIDAD_DE_REFERENCIA  = 1e-12                                       # W/m²

# -----------------------------------------------------------------------------
# 2. Malla
#
# La presión P vive en los centros de celda y la velocidad V en las caras.
# Los bordes del tubo caen exactamente sobre caras:
#
#   cara 0     celda 1     cara 1     celda 2   ...   celda N     cara N
#    y=0       y=δ/2        y=δ       y=3δ/2          y=L-δ/2     y=L
#   V[1]       P[1]        V[2]       P[2]            P[N]        V[N+1]
# -----------------------------------------------------------------------------
struct Malla1D
    longitud::Float64
    numero_de_celdas::Int
    delta::Float64               # tamaño de celda δ (m)
    paso_de_tiempo::Float64      # Δt (s)
    numero_de_courant::Float64   # Sc = c·Δt/δ
end

"""
    crear_malla(; longitud, frecuencia_maxima, celdas_por_longitud_de_onda, numero_de_courant)

El tamaño de celda sale de δ = c / (frecuencia_maxima · celdas_por_longitud_de_onda),
ajustado para que la longitud del tubo sea un número entero de celdas.
En 1D la estabilidad exige Sc ≤ 1; con Sc = 1 la propagación es exacta.
"""
function crear_malla(; longitud = 3.0, frecuencia_maxima = 10_000.0,
                       celdas_por_longitud_de_onda = 10.0, numero_de_courant = 1.0)
    @assert 0 < numero_de_courant <= 1 "En 1D se necesita 0 < Sc ≤ 1"
    delta_objetivo   = VELOCIDAD_DEL_SONIDO / (frecuencia_maxima * celdas_por_longitud_de_onda)
    numero_de_celdas = ceil(Int, longitud / delta_objetivo)
    delta            = longitud / numero_de_celdas
    paso_de_tiempo   = numero_de_courant * delta / VELOCIDAD_DEL_SONIDO
    return Malla1D(longitud, numero_de_celdas, delta, paso_de_tiempo, numero_de_courant)
end

"Posición y (m) del centro de la celda j."
posicion_de_celda(malla::Malla1D, j::Int) = (j - 0.5) * malla.delta

"Índice de la celda cuyo centro está más cerca de la posición y (m)."
celda_mas_cercana(malla::Malla1D, y::Real) =
    clamp(round(Int, y / malla.delta + 0.5), 1, malla.numero_de_celdas)

# -----------------------------------------------------------------------------
# 3. Señales de excitación (funciones del tiempo en segundos)
# -----------------------------------------------------------------------------
"Rampa de coseno elevado: vale 0 para t ≤ 0 y 1 para t ≥ duracion_rampa."
function rampa_suave(t, duracion_rampa)
    t <= 0 && return 0.0
    t >= duracion_rampa && return 1.0
    return 0.5 * (1 - cos(pi * t / duracion_rampa))
end

"Suma de tonos con la presión eficaz total indicada (Pa) y entrada suave."
function ruido_de_tonos(frecuencias; presion_eficaz = 0.2, duracion_rampa = 0.02)
    amplitud_por_tono = presion_eficaz * sqrt(2 / length(frecuencias))
    return t -> rampa_suave(t, duracion_rampa) * amplitud_por_tono *
                sum(sin(2pi * f * t) for f in frecuencias)
end

"Pulso gaussiano de amplitud `amplitud`, centrado en t0, con desviación `ancho` (s)."
pulso_gaussiano(; t0, ancho, amplitud = 1.0) =
    t -> t < 0 ? 0.0 : amplitud * exp(-0.5 * ((t - t0) / ancho)^2)

# -----------------------------------------------------------------------------
# 4. Estado de la simulación y avance de un paso
# -----------------------------------------------------------------------------
"""
Todo lo que cambia con el tiempo.
- `P`, `V`           : presión en los centros de celda y velocidad en las caras
- `paso`             : pasos ya avanzados; `P` corresponde al instante `paso·Δt`
- `historial_bocina` : velocidades que la bocina ya emitió, en los instantes (k+½)Δt
- `suma_intensidad`  : acumulador de P·v para promediar la intensidad
"""
mutable struct EstadoFDTD1D
    malla::Malla1D
    ruido::Function
    frontera_superior::Symbol
    P::Vector{Float64}
    V::Vector{Float64}
    paso::Int
    historial_bocina::Vector{Float64}
    suma_intensidad::Vector{Float64}
    pasos_en_ventana::Int
end

function crear_estado(malla::Malla1D; ruido, frontera_superior = :absorbente)
    @assert frontera_superior in (:absorbente, :rigida) "frontera_superior debe ser :absorbente o :rigida"
    N = malla.numero_de_celdas
    return EstadoFDTD1D(malla, ruido, frontera_superior, zeros(N), zeros(N + 1), 0,
                        Float64[], zeros(N), 0)
end

"Velocidad que la bocina emitió en el instante `t` (interpolada del historial; 0 para t ≤ 0)."
function velocidad_bocina_en(estado::EstadoFDTD1D, t)
    t <= 0 && return 0.0
    historial = estado.historial_bocina
    isempty(historial) && return 0.0
    x = t / estado.malla.paso_de_tiempo - 0.5          # la muestra k está en x = k
    x < 0 && return historial[1] * (x + 0.5) / 0.5     # entre t = 0 y la primera muestra
    k = floor(Int, x)
    fraccion = x - k
    a = historial[min(k + 1, length(historial))]
    b = historial[min(k + 2, length(historial))]
    return a + fraccion * (b - a)
end

"""
    avanzar!(estado, velocidad_bocina; acumular_intensidad = false)

Avanza la física **un paso de tiempo**. `velocidad_bocina` (m/s) es la que la bocina
emite durante este paso; una velocidad u produce una onda de presión P = ρ c u hacia -y.

- Frontera (cara 0): absorbe con v = -P/Z. El ruido entra por la técnica de campo total /
  campo disperso en la cara 1, por eso la celda 1 guarda solo el campo disperso y
  no debe usarse para medir.
- Pared superior (cara N): absorbente (v = P/Z) o rígida (v = 0), más la bocina.
"""
function avanzar!(estado::EstadoFDTD1D, velocidad_bocina::Real; acumular_intensidad = false)
    malla = estado.malla
    N, δ, Δt = malla.numero_de_celdas, malla.delta, malla.paso_de_tiempo
    c, ρ, Z = VELOCIDAD_DEL_SONIDO, DENSIDAD_DEL_AIRE, IMPEDANCIA_CARACTERISTICA
    coeficiente_velocidad = Δt / (ρ * δ)
    coeficiente_presion   = ρ * c^2 * Δt / δ
    P, V = estado.P, estado.V

    t_presion   = estado.paso * Δt
    t_velocidad = (estado.paso + 0.5) * Δt
    ruido_causal(t) = t <= 0 ? 0.0 : estado.ruido(t)

    # Intensidad, mitad 1: P(q)·v(q-½), con v promediada a los centros de celda
    if acumular_intensidad
        for j in 1:N
            estado.suma_intensidad[j] += 0.25 * P[j] * (V[j] + V[j+1])
        end
    end

    # Velocidades
    V[1] = -P[1] / Z                                                  # Frontera absorbente
    for j in 1:N-1
        V[j+1] -= coeficiente_velocidad * (P[j+1] - P[j])
    end
    V[2] += coeficiente_velocidad * ruido_causal(t_presion - (δ / 2) / c)   # entrada del ruido

    if estado.frontera_superior == :absorbente
        # La presión de la celda N ya contiene lo que la bocina emitió hace δ/(2c);
        # se resta antes de imponer la condición de impedancia para que salga P = ρ c u.
        V[N+1] = P[N] / Z - velocidad_bocina_en(estado, t_presion - (δ / 2) / c) - velocidad_bocina
    else
        V[N+1] = -velocidad_bocina                                    # pared rígida con bocina
    end

    # Intensidad, mitad 2: P(q)·v(q+½)
    if acumular_intensidad
        for j in 1:N
            estado.suma_intensidad[j] += 0.25 * P[j] * (V[j] + V[j+1])
        end
        estado.pasos_en_ventana += 1
    end

    # Presiones
    for j in 1:N
        P[j] -= coeficiente_presion * (V[j+1] - V[j])
    end
    P[1] += coeficiente_presion * ruido_causal(t_velocidad - δ / c) / Z      # entrada del ruido

    push!(estado.historial_bocina, Float64(velocidad_bocina))
    estado.paso += 1
    return estado
end

# -----------------------------------------------------------------------------
# 5. Simulación
# -----------------------------------------------------------------------------
"""
    simular_con_controlador(malla; ruido, controlador, posiciones_microfonos, duracion,
                            frontera_superior, ventana_intensidad, guardar_cada)

Lazo cerrado. En cada paso: (1) lee la presión de los micrófonos en el instante qΔt,
(2) llama `controlador(t, lecturas)`, que devuelve la velocidad de la bocina (m/s),
(3) avanza la física un paso con esa velocidad.

Entradas
- `ruido(t)`              : presión (Pa) de la onda plana incidente medida en y = 0.
- `posiciones_microfonos` : posiciones y (m); se usa la celda más cercana.
- `duracion`              : tiempo simulado (s).
- `frontera_superior`     : `:absorbente` (por defecto) o `:rigida`.
- `ventana_intensidad`    : (t_inicial, t_final) sobre la que se promedia I = P·v.
- `guardar_cada`          : si es > 0, guarda una instantánea de P cada tantos pasos.
- `ventana_instantaneas`  : (t_inicial, t_final) en la que se guardan las instantáneas; fuera de ella
                            no se guarda nada. `nothing` (por defecto) = durante toda la simulación.
                            Cada instantánea ocupa 8·N bytes, así que guardar toda una simulación larga
                            agota la memoria: use la ventana que realmente se va a graficar.

Salidas (NamedTuple): tiempo, señales (una columna por micrófono), celdas_microfonos,
posiciones_reales_microfonos, y_celdas, intensidad_media, instantaneas,
tiempo_instantaneas, velocidad_bocina.
"""
function simular_con_controlador(malla::Malla1D; ruido, controlador,
                                 posiciones_microfonos = [0.2, 1.5], duracion,
                                 frontera_superior = :absorbente,
                                 ventana_intensidad = (0.0, duracion), guardar_cada = 0,
                                 ventana_instantaneas = nothing)
    N, Δt = malla.numero_de_celdas, malla.paso_de_tiempo
    numero_de_pasos = round(Int, duracion / Δt)

    estado = crear_estado(malla; ruido = ruido, frontera_superior = frontera_superior)
    celdas_mic = [celda_mas_cercana(malla, y) for y in posiciones_microfonos]
    señales    = zeros(numero_de_pasos, length(celdas_mic))
    tiempo     = (0:numero_de_pasos-1) .* Δt
    instantaneas        = Vector{Vector{Float64}}()
    tiempo_instantaneas = Float64[]

    for q in 0:numero_de_pasos-1
        t_presion = q * Δt

        for (k, j) in enumerate(celdas_mic)                 # 1. lectura de micrófonos
            señales[q+1, k] = estado.P[j]
        end
        en_ventana_de_instantaneas = ventana_instantaneas === nothing ||
            ventana_instantaneas[1] <= t_presion <= ventana_instantaneas[2]
        if guardar_cada > 0 && en_ventana_de_instantaneas && q % guardar_cada == 0
            push!(instantaneas, copy(estado.P)); push!(tiempo_instantaneas, t_presion)
        end

        velocidad_bocina = controlador(t_presion, view(señales, q + 1, :))     # 2. decisión

        en_ventana = ventana_intensidad[1] <= t_presion <= ventana_intensidad[2]
        avanzar!(estado, velocidad_bocina; acumular_intensidad = en_ventana)    # 3. avance
    end

    intensidad_media = estado.pasos_en_ventana > 0 ?
        estado.suma_intensidad ./ estado.pasos_en_ventana : estado.suma_intensidad
    return (; malla, tiempo, señales, celdas_microfonos = celdas_mic,
              posiciones_reales_microfonos = [posicion_de_celda(malla, j) for j in celdas_mic],
              y_celdas = [posicion_de_celda(malla, j) for j in 1:N],
              intensidad_media, instantaneas, tiempo_instantaneas,
              velocidad_bocina = copy(estado.historial_bocina))
end

"""
    simular(malla; ruido, parlante, posiciones_microfonos, duracion,
            frontera_superior, ventana_intensidad, guardar_cada)

Lazo abierto: la bocina sigue una función conocida del tiempo, `parlante(t)` (m/s).
Es `simular_con_controlador` con un controlador que ignora las lecturas.
Las demás entradas y las salidas son las mismas.
"""
function simular(malla::Malla1D; ruido, parlante = t -> 0.0,
                 posiciones_microfonos = [0.2, 1.5], duracion,
                 frontera_superior = :absorbente,
                 ventana_intensidad = (0.0, duracion), guardar_cada = 0,
                 ventana_instantaneas = nothing)
    Δt = malla.paso_de_tiempo
    parlante_causal(t) = t <= 0 ? 0.0 : parlante(t)
    controlador = (t, lecturas) -> parlante_causal(t + 0.5 * Δt)
    return simular_con_controlador(malla; ruido = ruido, controlador = controlador,
                                   posiciones_microfonos = posiciones_microfonos,
                                   duracion = duracion, frontera_superior = frontera_superior,
                                   ventana_intensidad = ventana_intensidad,
                                   guardar_cada = guardar_cada,
                                   ventana_instantaneas = ventana_instantaneas)
end

# -----------------------------------------------------------------------------
# 6. Utilidades de medida
# -----------------------------------------------------------------------------
"Nivel de intensidad en dB (referencia 1e-12 W/m²) con un piso para I ≈ 0."
nivel_de_intensidad(I; piso_db = -20.0) =
    max(10 * log10(max(abs(I), 1e-30) / INTENSIDAD_DE_REFERENCIA), piso_db)

"Nivel de presión sonora en dB (referencia 20 µPa). `piso_db` evita -∞ cuando p ≈ 0."
nivel_de_presion(p; piso_db = -Inf) =
    max(20 * log10(max(p, 1e-30) / PRESION_DE_REFERENCIA), piso_db)

"Valor eficaz de una señal muestreada."
valor_eficaz(x) = sqrt(sum(abs2, x) / length(x))

# -----------------------------------------------------------------------------
# 7. Gráficas
#
# Esta sección no participa en la simulación: solo lee el resultado de `simular`
# (o de `simular_con_controlador`) y lo dibuja.
# -----------------------------------------------------------------------------
"Número con dos decimales y coma decimal, para los rótulos."
coma(x) = replace(string(round(x, digits = 2)), "." => ",")

"Presión eficaz (Pa) en cada celda con las instantáneas guardadas dentro de `ventana_medida`."
function perfil_de_presion_eficaz(resultado, ventana_medida)
    indices = findall(t -> ventana_medida[1] <= t <= ventana_medida[2], resultado.tiempo_instantaneas)
    matriz = reduce(hcat, resultado.instantaneas[indices])        # celdas × instantes
    return sqrt.(vec(sum(abs2, matriz, dims = 2)) ./ length(indices))
end

"""
    graficar_caso(titulo, resultado; ventana_medida, ventana_visible, limite_de_color, ruta, mostrar)

Dibuja un caso en una figura de cinco paneles (se omite la celda 1, que guarda el campo disperso):
1. presión en el espacio y el tiempo (las líneas punteadas son los micrófonos),
2. señales de presión de los dos micrófonos,
3. intensidad media con signo a lo largo del tubo (positiva = hacia la bocina),
4. nivel de intensidad a lo largo del tubo,
5. nivel de presión sonora a lo largo del tubo.

`resultado` debe venir de una simulación con `guardar_cada = 1` y con dos micrófonos:
el primero es el Mic (referencia) y el segundo el Err Mic (error).

- `ventana_medida`  : (t_inicial, t_final) del perfil de presión; usa la de la simulación.
- `ventana_visible` : tramo que se dibuja en los paneles 1 y 2 (por defecto, los últimos 20 ms).
- `limite_de_color` : escala (Pa) del mapa de presión; usa el mismo valor en varios casos para
                      compararlos (por defecto, el máximo del propio caso).
- `ruta`            : si se da, guarda la figura en ese archivo PNG.
- `mostrar`         : si es verdadero, abre la figura en pantalla.

Devuelve la figura.
"""
function graficar_caso(titulo, resultado; ventana_medida,
                       ventana_visible = (resultado.tiempo[end] - 0.02, resultado.tiempo[end]),
                       limite_de_color = nothing, ruta = nothing, mostrar = false)
    isempty(resultado.instantaneas) &&
        error("graficar_caso necesita una simulación hecha con guardar_cada = 1")
    y_mic, y_err = resultado.posiciones_reales_microfonos
    longitud = resultado.malla.longitud
    y = resultado.y_celdas[2:end]                         # sin la celda 1 (campo disperso)
    nivel_con_piso(p) = nivel_de_presion(p; piso_db = -20.0)

    # Panel 1: presión en el espacio y el tiempo
    indices = findall(t -> ventana_visible[1] <= t <= ventana_visible[2], resultado.tiempo_instantaneas)
    matriz = reduce(hcat, resultado.instantaneas[indices])[2:end, :]
    limite = limite_de_color === nothing ? maximum(abs, matriz) : limite_de_color
    panel_presion = heatmap(1e3 .* resultado.tiempo_instantaneas[indices], y, matriz;
                            c = :balance, clims = (-limite, limite),
                            title = titulo, xlabel = "tiempo (ms)", ylabel = "posición y (m)",
                            colorbar = true, colorbar_title = "presión (Pa)", legend = false,
                            yticks = ([y_mic, y_err, longitud],
                                      ["Mic ($(coma(y_mic)))", "Err Mic ($(coma(y_err)))", coma(longitud)]))
    hline!(panel_presion, [y_mic, y_err]; color = :black, linestyle = :dash, label = "")

    # Panel 2: señales de presión de los dos micrófonos
    indices_t = findall(t -> ventana_visible[1] <= t <= ventana_visible[2], resultado.tiempo)
    panel_senales = plot(1e3 .* resultado.tiempo[indices_t], resultado.señales[indices_t, :];
                         label = ["Mic (y = $(coma(y_mic)) m)" "Err Mic (y = $(coma(y_err)) m)"],
                         xlabel = "tiempo (ms)", ylabel = "presión (Pa)",
                         title = "Señales de los micrófonos", legend = :outerright, linewidth = 1.5)

    # Paneles 3 a 5: perfiles a lo largo del tubo
    panel_intensidad = plot(y, 1e6 .* resultado.intensidad_media[2:end]; label = "", linewidth = 2,
                            ylabel = "Iy (µW/m²)", legend = :outerright,
                            title = "Intensidad media con signo (positiva = hacia la bocina)")
    panel_nivel_intensidad = plot(y, nivel_de_intensidad.(resultado.intensidad_media[2:end]);
                                  label = "", linewidth = 2, ylabel = "dB (ref. 1e-12 W/m²)",
                                  legend = :outerright, title = "Nivel de intensidad (piso en −20 dB)")
    panel_nivel_presion = plot(y, nivel_con_piso.(perfil_de_presion_eficaz(resultado, ventana_medida)[2:end]);
                               label = "", linewidth = 2, xlabel = "posición y (m)",
                               ylabel = "dB (ref. 20 µPa)", legend = :outerright,
                               title = "Nivel de presión sonora (piso en −20 dB)")
    for panel in (panel_intensidad, panel_nivel_intensidad, panel_nivel_presion)
        vline!(panel, [y_mic]; color = :gray, linestyle = :dash, label = "Mic")
        vline!(panel, [y_err]; color = :purple, linestyle = :dash, label = "Err Mic")
    end

    figura = plot(panel_presion, panel_senales, panel_intensidad, panel_nivel_intensidad,
                  panel_nivel_presion; layout = (5, 1), size = (1000, 1700), left_margin = 6Plots.mm)

    if ruta !== nothing
        mkpath(dirname(ruta))
        savefig(figura, ruta)
    end
    mostrar && display(figura)
    return figura
end