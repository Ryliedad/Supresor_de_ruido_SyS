# =============================================================================
# fdtd_1d.jl  —  FDTD acústica en 1D (núcleo de la simulación)
# Proyecto: Simulación en JuliaLang de un supresor de ruido
#
# Modelo: tubo de longitud L a lo largo del eje y (onda plana).
#   y = 0  -> Frontera: inyecta el ruido (onda plana hacia +y) y absorbe lo que le llegue
#   y = L  -> Bocina:   absorbente (o rígida) + velocidad de control emitida hacia el tubo
#
# Ecuaciones (capítulo 12 de los apuntes, solo la componente y):
#     dP/dt = -ρ c² dv/dy          dv/dt = -(1/ρ) dP/dy
#
# Disposición de la malla (los bordes del dominio caen exactamente sobre caras
# de velocidad, así las condiciones de frontera se imponen sin aproximaciones):
#
#     cara 0     celda 1     cara 1     celda 2   ...   celda N     cara N
#      y=0       y=δ/2        y=δ       y=3δ/2           y=L-δ/2     y=L
#     V[1]       P[1]         V[2]       P[2]            P[N]        V[N+1]
#
# Convención de signos: v > 0 y la intensidad Iy > 0 apuntan hacia +y
# (de la Frontera hacia la bocina).
# =============================================================================

const VELOCIDAD_DEL_SONIDO      = 343.0                 # m/s   (aire)
const DENSIDAD_DEL_AIRE         = 1.21                  # kg/m³
const IMPEDANCIA_CARACTERISTICA = DENSIDAD_DEL_AIRE * VELOCIDAD_DEL_SONIDO   # Pa·s/m
const PRESION_DE_REFERENCIA     = 20e-6                 # Pa
const INTENSIDAD_DE_REFERENCIA  = 1e-12                 # W/m²

# ----------------------------------------------------------------------------
# Malla
# ----------------------------------------------------------------------------
struct Malla1D
    longitud::Float64
    numero_de_celdas::Int
    delta::Float64               # tamaño de celda δ (m)
    paso_de_tiempo::Float64      # Δt (s)
    numero_de_courant::Float64   # Sc = c Δt / δ
end

"""
    crear_malla(; longitud, frecuencia_maxima, celdas_por_longitud_de_onda, numero_de_courant)

El tamaño de celda sale de la frecuencia máxima de la señal y de las celdas por
longitud de onda. Luego se ajusta ligeramente para que la longitud del tubo sea
un número entero de celdas. En 1D la condición de estabilidad es Sc ≤ 1
(con Sc = 1 la propagación es exacta, sin dispersión numérica).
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

posicion_de_celda(malla::Malla1D, j::Int) = (j - 0.5) * malla.delta
celda_mas_cercana(malla::Malla1D, y::Real) =
    clamp(round(Int, y / malla.delta + 0.5), 1, malla.numero_de_celdas)

# ----------------------------------------------------------------------------
# Señales de excitación (funciones del tiempo; deben valer 0 para t ≤ 0)
# ----------------------------------------------------------------------------
"Rampa de coseno elevado: 0 para t ≤ 0 y 1 para t ≥ duracion_rampa."
function rampa_suave(t, duracion_rampa)
    t <= 0 && return 0.0
    t >= duracion_rampa && return 1.0
    return 0.5 * (1 - cos(pi * t / duracion_rampa))
end

"Suma de tonos con presión eficaz total `presion_eficaz` (Pa) y entrada suave."
function ruido_de_tonos(frecuencias; presion_eficaz = 0.2, duracion_rampa = 0.02)
    amplitud_por_tono = presion_eficaz * sqrt(2 / length(frecuencias))
    return t -> rampa_suave(t, duracion_rampa) * amplitud_por_tono *
                sum(sin(2pi * f * t) for f in frecuencias)
end

"Pulso gaussiano de amplitud `amplitud`, centrado en t0, con desviación `ancho` (s)."
pulso_gaussiano(; t0, ancho, amplitud = 1.0) =
    t -> t < 0 ? 0.0 : amplitud * exp(-0.5 * ((t - t0) / ancho)^2)

# ----------------------------------------------------------------------------
# Estado de la simulación y avance de un paso (base del lazo cerrado)
# ----------------------------------------------------------------------------
"""
Estado completo de la simulación. Todo lo que cambia con el tiempo vive aquí, así
que se puede avanzar un paso, mirar los micrófonos, decidir y volver a avanzar.

- `P`, `V`            : presión en los centros de celda y velocidad en las caras
- `paso`              : pasos ya avanzados; `P` corresponde al instante `paso·Δt`
- `historial_bocina`  : velocidades que la bocina ya emitió, en los instantes (k+½)Δt
- `suma_intensidad`   : acumulador de P·v para el promedio de la intensidad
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

"Instante al que corresponde la presión guardada en el estado."
tiempo_actual(estado::EstadoFDTD1D) = estado.paso * estado.malla.paso_de_tiempo

"Presión en la celda más cercana a la posición y (m), en el instante actual."
leer_presion(estado::EstadoFDTD1D, y::Real) =
    estado.P[celda_mas_cercana(estado.malla, y)]

"""
Velocidad que la bocina emitió en el instante `t`, interpolando linealmente entre las
muestras del historial (la bocina vale 0 en t ≤ 0). Solo se consultan instantes ya
transcurridos.
"""
function velocidad_bocina_en(estado::EstadoFDTD1D, t)
    t <= 0 && return 0.0
    historial = estado.historial_bocina
    isempty(historial) && return 0.0
    x = t / estado.malla.paso_de_tiempo - 0.5            # la muestra k está en x = k
    if x < 0                                              # entre t = 0 y la primera muestra
        return historial[1] * (x + 0.5) / 0.5
    end
    k = floor(Int, x)
    fraccion = x - k
    a = historial[min(k + 1, length(historial))]
    b = historial[min(k + 2, length(historial))]
    return a + fraccion * (b - a)
end

"""
    avanzar!(estado, velocidad_bocina; acumular_intensidad = false)

Avanza la FDTD **un paso de tiempo**. `velocidad_bocina` es la velocidad (m/s) que la
bocina emite hacia el tubo durante este paso (instante (q+½)Δt). Quien llama decide
ese valor después de haber leído `estado.P`: ahí se conecta el controlador.

El ruido se inyecta con la técnica de campo total / campo disperso en la cara 1 y la
Frontera (cara 0) absorbe con la condición de impedancia v = -P/(ρc). Por eso la
celda 1 guarda solo el campo disperso: no la uses para medir.
"""
function avanzar!(estado::EstadoFDTD1D, velocidad_bocina::Real; acumular_intensidad = false)
    malla = estado.malla
    N  = malla.numero_de_celdas
    δ  = malla.delta
    Δt = malla.paso_de_tiempo
    c  = VELOCIDAD_DEL_SONIDO
    ρ  = DENSIDAD_DEL_AIRE
    Z  = IMPEDANCIA_CARACTERISTICA
    coeficiente_velocidad = Δt / (ρ * δ)          # Cvxp del capítulo 12, caso 1D
    coeficiente_presion   = ρ * c^2 * Δt / δ      # Cprv del capítulo 12, caso 1D
    P, V = estado.P, estado.V

    t_presion   = estado.paso * Δt
    t_velocidad = (estado.paso + 0.5) * Δt
    ruido_causal(t) = t <= 0 ? 0.0 : estado.ruido(t)

    # --- intensidad, mitad 1: P(q) · v(q-½), con v promediada a los centros de celda
    if acumular_intensidad
        for j in 1:N
            estado.suma_intensidad[j] += 0.25 * P[j] * (V[j] + V[j+1])
        end
    end

    # --- actualización de velocidades
    V[1] = -P[1] / Z                                        # Frontera: absorbe lo saliente
    for j in 1:N-1
        V[j+1] -= coeficiente_velocidad * (P[j+1] - P[j])
    end
    presion_incidente_celda_1 = ruido_causal(t_presion - (δ / 2) / c)
    V[2] += coeficiente_velocidad * presion_incidente_celda_1       # campo total / disperso

    if estado.frontera_superior == :absorbente
        # Condición de impedancia + fuente. En la cara superior la onda total es
        #   P_total = P_entrante + P_emitida,  con  P_emitida = ρ c u.
        # Se quiere v_cara = (P_entrante - P_emitida)/Z. La presión de la celda N
        # (a δ/2 de la cara) ya contiene la parte emitida con el retardo δ/(2c), así
        # que se resta esa parte antes de imponer la condición:
        #   v_cara = P[N]/Z - u(t_p - δ/(2c)) - u(t_v)
        # (Con u constante da el factor 2: la bocina "ve" en serie la impedancia de
        #  la pared absorbente y por eso solo saldría la mitad si se usara v = P/Z - u.)
        V[N+1] = P[N] / Z - velocidad_bocina_en(estado, t_presion - (δ / 2) / c) - velocidad_bocina
    else
        V[N+1] = -velocidad_bocina                          # pared rígida con bocina
    end

    # --- intensidad, mitad 2: P(q) · v(q+½)
    if acumular_intensidad
        for j in 1:N
            estado.suma_intensidad[j] += 0.25 * P[j] * (V[j] + V[j+1])
        end
        estado.pasos_en_ventana += 1
    end

    # --- actualización de presiones
    for j in 1:N
        P[j] -= coeficiente_presion * (V[j+1] - V[j])
    end
    velocidad_incidente_cara_1 = ruido_causal(t_velocidad - δ / c) / Z
    P[1] += coeficiente_presion * velocidad_incidente_cara_1        # campo total / disperso

    push!(estado.historial_bocina, Float64(velocidad_bocina))
    estado.paso += 1
    return estado
end

# ----------------------------------------------------------------------------
# Simulación completa
# ----------------------------------------------------------------------------
"""
    simular_con_controlador(malla; ruido, controlador, posiciones_microfonos, duracion,
                            frontera_superior, ventana_intensidad, guardar_cada)

Simulación de **lazo cerrado**. En cada paso:

1. se leen las presiones de los micrófonos en el instante qΔt,
2. se llama `controlador(t, lecturas)`, que devuelve la velocidad (m/s) de la bocina,
3. se avanza la FDTD un paso con esa velocidad (la bocina actúa en (q+½)Δt).

`lecturas` es un vector con la presión de cada micrófono (en el orden de
`posiciones_microfonos`). El controlador puede guardar estado (retardos, integral...):
puede ser una función, una función con variables capturadas o un objeto invocable.
Todo lo que se pide al controlador (retardo del micrófono, muestreo, saturación) se
implementa dentro de él, no en la física.

Entradas
- `ruido(t)`  : presión (Pa) de la onda plana incidente medida en y = 0.
- `frontera_superior` : `:absorbente` (por defecto) o `:rigida`.
- `ventana_intensidad`: (t_inicial, t_final) sobre la que se promedia I = P·v.
- `guardar_cada`: si es > 0, guarda una instantánea de P cada tantos pasos.

Salidas (NamedTuple): tiempo, señales, celdas_microfonos, posiciones_reales_microfonos,
y_celdas, intensidad_media, instantaneas, tiempo_instantaneas, velocidad_bocina.
"""
function simular_con_controlador(malla::Malla1D; ruido, controlador,
                                 posiciones_microfonos = [0.2, 1.5], duracion,
                                 frontera_superior = :absorbente,
                                 ventana_intensidad = (0.0, duracion), guardar_cada = 0)
    N  = malla.numero_de_celdas
    Δt = malla.paso_de_tiempo
    numero_de_pasos = round(Int, duracion / Δt)

    estado = crear_estado(malla; ruido = ruido, frontera_superior = frontera_superior)
    celdas_mic = [celda_mas_cercana(malla, y) for y in posiciones_microfonos]
    señales    = zeros(numero_de_pasos, length(celdas_mic))
    tiempo     = (0:numero_de_pasos-1) .* Δt
    instantaneas        = Vector{Vector{Float64}}()
    tiempo_instantaneas = Float64[]

    for q in 0:numero_de_pasos-1
        t_presion = q * Δt

        # 1. lectura de los micrófonos (presión en el instante qΔt)
        for (k, j) in enumerate(celdas_mic)
            señales[q+1, k] = estado.P[j]
        end
        if guardar_cada > 0 && q % guardar_cada == 0
            push!(instantaneas, copy(estado.P)); push!(tiempo_instantaneas, t_presion)
        end

        # 2. decisión del controlador
        velocidad_bocina = controlador(t_presion, view(señales, q + 1, :))

        # 3. avance de la física
        en_ventana = ventana_intensidad[1] <= t_presion <= ventana_intensidad[2]
        avanzar!(estado, velocidad_bocina; acumular_intensidad = en_ventana)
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

Simulación de **lazo abierto**: la velocidad de la bocina es una función conocida del
tiempo, `parlante(t)` (m/s). Una velocidad u emite una onda de presión P = ρ c u hacia -y.
Es un caso particular de `simular_con_controlador` que ignora las lecturas.
"""
function simular(malla::Malla1D; ruido, parlante = t -> 0.0,
                 posiciones_microfonos = [0.2, 1.5], duracion,
                 frontera_superior = :absorbente,
                 ventana_intensidad = (0.0, duracion), guardar_cada = 0)
    Δt = malla.paso_de_tiempo
    parlante_causal(t) = t <= 0 ? 0.0 : parlante(t)
    controlador = (t, lecturas) -> parlante_causal(t + 0.5 * Δt)
    return simular_con_controlador(malla; ruido = ruido, controlador = controlador,
                                   posiciones_microfonos = posiciones_microfonos,
                                   duracion = duracion, frontera_superior = frontera_superior,
                                   ventana_intensidad = ventana_intensidad,
                                   guardar_cada = guardar_cada)
end

# ----------------------------------------------------------------------------
# Utilidades de medida
# ----------------------------------------------------------------------------
"Nivel de intensidad en dB (referencia 1e-12 W/m²) con piso numérico para I ≈ 0."
nivel_de_intensidad(I; piso_db = -20.0) =
    max(10 * log10(max(abs(I), 1e-30) / INTENSIDAD_DE_REFERENCIA), piso_db)

"Valor eficaz de una señal muestreada."
valor_eficaz(x) = sqrt(sum(abs2, x) / length(x))