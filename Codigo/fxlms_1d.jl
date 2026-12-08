# =============================================================================
# fxlms_1d.jl — Filtro adaptativo FxLMS (Filtered-x Least Mean Squares) normalizado
#
# Este archivo NO contiene física: solo el algoritmo. Se conecta al motor de
# fdtd_1d.jl como el `controlador` de `simular_con_controlador`.
#
# Convención de signos y de tiempo (la misma del motor):
#   - La bocina SUMA presión: una velocidad u produce una presión Z·u en el tubo.
#   - Todo lo que se lee en el paso q depende de lo que la bocina emitió en los
#     pasos q-1, q-2, ... (nunca del paso q). Por eso las respuestas al impulso
#     de las trayectorias se indexan desde k = 1:
#           salida(q) = Σ_{k=1}^{M} h_k · entrada(q - k)
#
# Contenido:
#   1. Utilidades de buffers
#   2. Identificación de una trayectoria con LMS normalizado
#   3. Controlador FxLMS
# =============================================================================

# -----------------------------------------------------------------------------
# 1. Utilidades de buffers
# -----------------------------------------------------------------------------
"Desplaza la historia una posición y pone `nuevo` en el primer lugar (el más reciente)."
function desplazar!(historia::Vector{Float64}, nuevo::Real)
    @inbounds for k in length(historia):-1:2
        historia[k] = historia[k-1]
    end
    historia[1] = nuevo
    return historia
end

"Salida de la trayectoria h para toda una entrada: salida[n] = Σ_{k=1}^{M} h[k]·entrada[n-k]."
function aplicar_trayectoria(h::Vector{Float64}, entrada::AbstractVector{<:Real})
    salida = zeros(length(entrada))
    for n in eachindex(entrada), k in 1:min(length(h), n - 1)
        salida[n] += h[k] * entrada[n-k]
    end
    return salida
end

# -----------------------------------------------------------------------------
# 2. Identificación de una trayectoria con LMS normalizado
# -----------------------------------------------------------------------------
"""
    identificar_trayectoria(entrada, salida, numero_de_coeficientes; paso_normalizado, pasadas)

Estima la respuesta al impulso h_1..h_M tal que  salida[n] ≈ Σ_{k=1}^{M} h_k · entrada[n-k].

Es el LMS normalizado más simple, SIN trayectoria secundaria:
    error[n] = salida[n] - Σ h_k · entrada[n-k]
    h_k     ← h_k + paso_normalizado · error[n] · entrada[n-k] / (Σ entrada[n-k]²)

`pasadas` recorre los mismos datos varias veces para acercarse más a la solución.
"""
function identificar_trayectoria(entrada, salida, numero_de_coeficientes;
                                 paso_normalizado = 0.5, pasadas = 3,
                                 regularizacion = 1e-18)
    M = numero_de_coeficientes
    h = zeros(M)
    for _ in 1:pasadas, n in 2:length(entrada)
        kmax = min(M, n - 1)
        estimada, potencia = 0.0, regularizacion
        @inbounds for k in 1:kmax
            u = entrada[n-k]
            estimada += h[k] * u
            potencia += u * u
        end
        factor = paso_normalizado * (salida[n] - estimada) / potencia
        @inbounds for k in 1:kmax
            h[k] += factor * entrada[n-k]
        end
    end
    return h
end

# -----------------------------------------------------------------------------
# 3. Controlador FxLMS
# -----------------------------------------------------------------------------
"""
    crear_fxlms(; s_estimada, h_estimada, numero_de_pesos, paso_normalizado, regularizacion)

Devuelve `(controlador, pesos)`.
- `controlador(t, lecturas)` es la función que recibe `simular_con_controlador`:
  `lecturas[1]` es el Mic (referencia) y `lecturas[2]` el Err Mic (error);
  devuelve la velocidad de la bocina (m/s).
- `pesos` es el vector de pesos w del filtro; se modifica en el sitio, así que al
  terminar la simulación contiene la solución final.

Entradas
- `s_estimada`     : ŝ, respuesta al impulso estimada de bocina → Err Mic (desde k = 1).
- `h_estimada`     : ĥ, respuesta al impulso estimada de bocina → Mic (desde k = 1).
                     Si se pasa un vector vacío, no se neutraliza la realimentación.
- `numero_de_pesos`: L, número de coeficientes del filtro w.
- `paso_normalizado`: μ_n. El paso efectivo es μ_n / Σ x'², por eso no depende de las unidades.

Lo que hace en cada paso de tiempo q (en este orden):
  1. Neutralización:    x(q)  = lectura_Mic − Σ_k ĥ_k · y(q−k)
                        (quita del Mic lo que la propia bocina le hizo llegar)
  2. Referencia filtrada: x'(q) = Σ_k ŝ_k · x(q−k)
  3. Adaptación:        w_i   ← w_i − μ_n · e(q) · x'(q−i) / Σ x'²
  4. Salida:            y(q)  = Σ_i w_i · x(q−i)

El signo menos del paso 3 viene de que, en este motor, e = d + ŝ∗y (la bocina suma).
"""
function crear_fxlms(; s_estimada::Vector{Float64}, h_estimada::Vector{Float64},
                       numero_de_pesos::Int, paso_normalizado::Float64,
                       regularizacion::Float64 = 1e-12)
    L = numero_de_pesos
    pesos = zeros(L)
    historia_referencia = zeros(max(L, length(s_estimada)))   # [x(q−1), x(q−2), ...] antes de insertar x(q)
    historia_filtrada   = zeros(L)                            # [x'(q), x'(q−1), ...]
    historia_bocina     = zeros(max(length(h_estimada), 1))   # [y(q−1), y(q−2), ...]

    function controlador(t, lecturas)
        lectura_mic   = lecturas[1]
        error_medido  = lecturas[2]

        # 1. Neutralización de la realimentación bocina → Mic
        contaminacion = 0.0
        @inbounds for k in eachindex(h_estimada)
            contaminacion += h_estimada[k] * historia_bocina[k]
        end
        x = lectura_mic - contaminacion

        # 2. Referencia filtrada con la trayectoria secundaria estimada
        x_filtrada = 0.0
        @inbounds for k in eachindex(s_estimada)
            x_filtrada += s_estimada[k] * historia_referencia[k]
        end
        desplazar!(historia_referencia, x)       # ahora el índice 1 es x(q)
        desplazar!(historia_filtrada, x_filtrada)

        # 3. Adaptación de los pesos (descenso de gradiente normalizado)
        potencia = regularizacion
        @inbounds for j in 1:L
            potencia += historia_filtrada[j]^2
        end
        factor = paso_normalizado * error_medido / potencia
        @inbounds for j in 1:L
            pesos[j] -= factor * historia_filtrada[j]
        end

        # 4. Salida del controlador: velocidad de la bocina
        y = 0.0
        @inbounds for j in 1:L
            y += pesos[j] * historia_referencia[j]
        end
        desplazar!(historia_bocina, y)
        return y
    end

    return (; controlador, pesos)
end
