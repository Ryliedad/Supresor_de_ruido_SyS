# =============================================================================
# caso_fxlms_1d.jl — Caso de prueba: supresor de ruido con filtro adaptativo FxLMS
#
# Mismo tubo y mismo estilo de casos_de_prueba_1d.jl, pero la bocina la maneja un
# controlador adaptativo que solo conoce lo que miden los dos micrófonos.
#
# El ruido puede ser una suma de tonos (por defecto) o un archivo de audio WAV: basta con poner la
# ruta en `archivo_de_ruido`. Si no tiene un WAV a mano, `julia generar_wav_de_ejemplo.jl` crea uno.
#
# El caso tiene tres fases:
#   1. Identificación: con el ruido apagado se excita la bocina con ruido blanco y se
#      estiman, con LMS normalizado, dos trayectorias:
#         ŝ : bocina → Err Mic   (trayectoria secundaria)
#         ĥ : bocina → Mic       (realimentación acústica hacia la referencia)
#   2. Sin control: se simula el ruido con la bocina apagada (línea base).
#   3. Con FxLMS: el controlador adapta sus pesos en lazo cerrado con la simulación.
#
# Ejecutar (en la misma carpeta que fdtd_1d.jl y fxlms_1d.jl):   julia caso_fxlms_1d.jl
# Desde el REPL: include("caso_fxlms_1d.jl") abre las figuras y deja `caso` con los resultados.
# =============================================================================
include(joinpath(@__DIR__, "fdtd_1d.jl"))
include(joinpath(@__DIR__, "fxlms_1d.jl"))
include(joinpath(@__DIR__, "ruido_wav_1d.jl"))
using Random

# -----------------------------------------------------------------------------
# 1. Parámetros del escenario (editables)
# -----------------------------------------------------------------------------
longitud_del_tubo           = 3.0                      # m
frecuencia_maxima           = 10000.0                   # Hz
celdas_por_longitud_de_onda = 20.0
archivo_de_ruido            = "/home/fino-linux/Documentos/UNAL/Materias/Señales2/Proyecto/Git/Supresor_de_ruido_SyS/Codigo/Ruido/Construcciónl.wav"                       # ruta de un .wav; vacío = suma de tonos
                                                       # ej.: joinpath(@__DIR__, "audio", "ruido_de_ejemplo.wav")
inicio_en_el_archivo        = 0.0                      # s, dónde empieza el tramo del WAV que se usa
numero_de_tonos_del_ruido   = 60                       # (solo sin WAV) el ruido es una suma de tonos
banda_del_ruido             = (50.0, 1000.0)           # Hz (solo sin WAV)
presion_eficaz_del_ruido    = 0.2                      # Pa (80 dB de presión sonora)
posicion_mic                = 0.2                      # m, referencia
posicion_err_mic            = 2.0                      # m, error (≥ 1,6 m para que sea causal)

# Identificación
amplitud_identificacion     = 0.002                    # m/s, desviación del ruido blanco de la bocina
duracion_identificacion     = 0.5                      # s
coeficientes_s              = 160                      # longitud de ŝ (debe cubrir el retardo bocina → Err Mic)
coeficientes_h              = 400                      # longitud de ĥ (debe cubrir el retardo bocina → Mic)

# FxLMS
numero_de_pesos             = 256                      # L: debe superar el retardo ideal del controlador
paso_normalizado            = 0.03                     # μ_n: más grande converge más rápido, pero con 0,1 ya diverge
usar_neutralizacion         = true                     # false: no quita la realimentación hacia el Mic (baje μ_n a 0,01)
duracion                    = 0.8                      # s: debe dar tiempo a que el algoritmo converja (tarda ≈ 0,3 s)
ventana                     = (round(duracion - 0.1, digits = 3), duracion)  # s, tramo en que se mide (ya convergido)

# -----------------------------------------------------------------------------
# 2. Construcción común: malla y ruido
# -----------------------------------------------------------------------------
const Z = IMPEDANCIA_CARACTERISTICA
malla = crear_malla(longitud = longitud_del_tubo, frecuencia_maxima = frecuencia_maxima,
                    celdas_por_longitud_de_onda = celdas_por_longitud_de_onda)
Δt = malla.paso_de_tiempo

generador = MersenneTwister(2026)                      # semilla fija: el caso es reproducible
if isempty(archivo_de_ruido)
    frecuencias_del_ruido = banda_del_ruido[1] .+
        (banda_del_ruido[2] - banda_del_ruido[1]) .* rand(generador, numero_de_tonos_del_ruido)
    ruido = ruido_de_tonos(frecuencias_del_ruido; presion_eficaz = presion_eficaz_del_ruido)
else
    ruido = ruido_de_wav(archivo_de_ruido; frecuencia_maxima = frecuencia_maxima, duracion = duracion,
                         presion_eficaz = presion_eficaz_del_ruido, inicio = inicio_en_el_archivo)
end

posiciones = [posicion_mic, posicion_err_mic]

# -----------------------------------------------------------------------------
# 3. Fase 1: identificación de ŝ y ĥ
#    Entrada: velocidad que emitió la bocina (ruido blanco). Salidas: lo que miden
#    el Err Mic y el Mic. Con el ruido apagado, lo medido viene solo de la bocina.
# -----------------------------------------------------------------------------
controlador_blanco = (t, lecturas) -> amplitud_identificacion * randn(generador)
identificacion = simular_con_controlador(malla; ruido = t -> 0.0, controlador = controlador_blanco,
                                         posiciones_microfonos = posiciones,
                                         duracion = duracion_identificacion)
entrada_id = identificacion.velocidad_bocina
s_estimada = identificar_trayectoria(entrada_id, identificacion.señales[:, 2], coeficientes_s)
h_estimada = identificar_trayectoria(entrada_id, identificacion.señales[:, 1], coeficientes_h)

"Error residual de la identificación, en dB respecto a la señal medida."
function residual_db(h, entrada, salida)
    residuo = salida .- aplicar_trayectoria(h, entrada)
    return 10 * log10(sum(abs2, residuo) / sum(abs2, salida))
end
println("Identificación (error residual respecto a lo medido):")
println("  ŝ (bocina → Err Mic): ", round(residual_db(s_estimada, entrada_id, identificacion.señales[:, 2]), digits = 1), " dB")
println("  ĥ (bocina → Mic)    : ", round(residual_db(h_estimada, entrada_id, identificacion.señales[:, 1]), digits = 1), " dB")

# Retardos y pico de cada trayectoria (en muestras de la simulación)
retardo_s, retardo_h = argmax(abs.(s_estimada)), argmax(abs.(h_estimada))
println("  ŝ: pico de ", round(s_estimada[retardo_s], digits = 1), " Pa·s/m en k = ", retardo_s,
        " (", round(retardo_s * Δt * 1e3, digits = 3), " ms); Z = ", round(Z, digits = 1))
println("  ĥ: pico de ", round(h_estimada[retardo_h], digits = 1), " Pa·s/m en k = ", retardo_h,
        " (", round(retardo_h * Δt * 1e3, digits = 3), " ms)")

# -----------------------------------------------------------------------------
# 4. Fases 2 y 3: sin control y con FxLMS
# -----------------------------------------------------------------------------
sin_control = simular(malla; ruido = ruido, posiciones_microfonos = posiciones,
                      duracion = duracion, ventana_intensidad = ventana)

fxlms = crear_fxlms(; s_estimada = s_estimada,
                      h_estimada = usar_neutralizacion ? h_estimada : Float64[],
                      numero_de_pesos = numero_de_pesos, paso_normalizado = paso_normalizado)

# guardar_cada = 1 guarda la presión de todas las celdas en cada paso (la usan las gráficas)
con_fxlms = simular_con_controlador(malla; ruido = ruido, controlador = fxlms.controlador,
                                    posiciones_microfonos = posiciones, duracion = duracion,
                                    ventana_intensidad = ventana, guardar_cada = 1)

# -----------------------------------------------------------------------------
# 5. Resumen de resultados
# -----------------------------------------------------------------------------
"Presión eficaz (Pa) de un micrófono dentro de la ventana de medida."
function presion_eficaz_en(resultado, columna)
    indices = findall(t -> ventana[1] <= t <= ventana[2], resultado.tiempo)
    return valor_eficaz(resultado.señales[indices, columna])
end

println("\nResultados en la ventana ", ventana, " s (", usar_neutralizacion ? "con" : "sin",
        " neutralización de la realimentación)")
for (k, etiqueta) in enumerate(("Mic    ", "Err Mic"))
    p0, p1 = presion_eficaz_en(sin_control, k), presion_eficaz_en(con_fxlms, k)
    println("  ", etiqueta, " (y = ", round(con_fxlms.posiciones_reales_microfonos[k], digits = 2), " m): ",
            round(nivel_de_presion(p0), digits = 1), " dB sin control, ",
            round(nivel_de_presion(p1), digits = 1), " dB con FxLMS (",
            round(20 * log10(max(p1, 1e-30) / p0), digits = 1), " dB)")
end
j_err = con_fxlms.celdas_microfonos[2]
println("  Intensidad en el Err Mic: ", round(1e6 * sin_control.intensidad_media[j_err], digits = 2),
        " µW/m² sin control, ", round(1e6 * con_fxlms.intensidad_media[j_err], digits = 2), " µW/m² con FxLMS")

# Espectro del error en el Err Mic (método de Welch): dice en qué frecuencias hay ruido y cuánto se cancela.
"""
Densidad de potencia por el método de Welch, evaluada en `frecuencias` (Hz): promedia los periodogramas
de segmentos con ventana de Hann y 50 % de traslape. Está en unidades relativas (solo importan los cocientes).
"""
function espectro_de_potencia(señal, Δt, frecuencias; longitud_de_segmento)
    N = longitud_de_segmento
    hann = [0.5 - 0.5 * cos(2π * n / N) for n in 0:N-1]
    inicios = 1:(N ÷ 2):(length(señal) - N + 1)
    P = zeros(length(frecuencias))
    for (m, f) in enumerate(frecuencias), i0 in inicios
        acumulado = 0.0im
        for n in 0:N-1
            acumulado += hann[n+1] * señal[i0 + n] * cis(-2π * f * n * Δt)
        end
        P[m] += abs2(acumulado)
    end
    return P ./ (length(inicios) * sum(abs2, hann))
end

frecuencias_de_prueba = 0.0:20.0:frecuencia_maxima
indices_de_ventana = findall(t -> ventana[1] <= t <= ventana[2], con_fxlms.tiempo)
longitud_de_segmento = round(Int, 0.05 / Δt)           # 50 ms → resolución de 20 Hz
espectro_sin = espectro_de_potencia(sin_control.señales[indices_de_ventana, 2], Δt, frecuencias_de_prueba;
                                    longitud_de_segmento = longitud_de_segmento)
espectro_con = espectro_de_potencia(con_fxlms.señales[indices_de_ventana, 2], Δt, frecuencias_de_prueba;
                                    longitud_de_segmento = longitud_de_segmento)
# "Banda del ruido": las frecuencias donde el ruido sin control está a menos de 20 dB de su máximo
frecuencias_de_verificacion = collect(frecuencias_de_prueba)[espectro_sin .> 1e-2 * maximum(espectro_sin)]
banda_con_ruido = extrema(frecuencias_de_verificacion)
println("  Banda con energía de ruido (a menos de 20 dB del máximo): de ", banda_con_ruido[1], " a ",
        banda_con_ruido[2], " Hz (", length(frecuencias_de_verificacion), " frecuencias de prueba)")

# Qué deben hacer los pesos. Si la bocina emite y(q) = −x(q − i*)/pico_ŝ, el Err Mic recibe lo
# opuesto del ruido. i* = k1 − k_ŝ, donde k1 es el retardo del ruido entre el Mic y el Err Mic
# (una celda por paso, porque Sc = 1) y k_ŝ el de la bocina al Err Mic. Como el ruido solo ocupa
# una banda, el filtro solo queda determinado ahí: allí su respuesta en frecuencia debe tener
# ganancia pico_ŝ·|W(f)| = 1 y el pico de los pesos debe caer en i*.
k1 = con_fxlms.celdas_microfonos[2] - con_fxlms.celdas_microfonos[1]
indice_ideal = k1 - retardo_s
pico_s = s_estimada[retardo_s]
"Respuesta en frecuencia de los pesos (DFT evaluada en la frecuencia f, en Hz), normalizada por ŝ."
ganancia_de_los_pesos(f) = abs(pico_s) * abs(sum(fxlms.pesos[j] * cis(-2π * f * (j - 1) * Δt)
                                                  for j in eachindex(fxlms.pesos)))
ganancias_en_banda = ganancia_de_los_pesos.(frecuencias_de_verificacion)
println("  Pesos: pico esperado en i = ", indice_ideal, ", obtenido en i = ", argmax(abs.(fxlms.pesos)) - 1)
println("  Ganancia normalizada pico_ŝ·|W(f)| en la banda con ruido: media ",
        round(sum(ganancias_en_banda) / length(ganancias_en_banda), digits = 3), " (esperada: 1), mínima ",
        round(minimum(ganancias_en_banda), digits = 3), ", máxima ", round(maximum(ganancias_en_banda), digits = 3))

# -----------------------------------------------------------------------------
# 6. Gráficas
# -----------------------------------------------------------------------------
carpeta_de_graficas = joinpath(@__DIR__, "graficas")
mostrar_en_pantalla = isinteractive()

graficar_caso("Caso FxLMS: filtro adaptativo", con_fxlms; ventana_medida = ventana,
              ventana_visible = (duracion - 0.02, duracion),
              limite_de_color = 4 * presion_eficaz_del_ruido, mostrar = mostrar_en_pantalla,
              ruta = joinpath(carpeta_de_graficas, "caso_fxlms.png"))

# Figura de diagnóstico: identificación, curva de aprendizaje, espectro y pesos finales
"Potencia del error suavizada con el filtro de promediado E[n] = λ·E[n−1] + (1−λ)·e[n]²."
function potencia_suavizada(e; lambda = 0.999)
    E = zeros(length(e))
    for n in 2:length(e)
        E[n] = lambda * E[n-1] + (1 - lambda) * e[n]^2
    end
    return E
end
a_db(E) = 10 .* log10.(max.(E, 1e-30) ./ PRESION_DE_REFERENCIA^2)

panel_trayectorias = plot(1e3 .* Δt .* (1:coeficientes_h), h_estimada; label = "ĥ (bocina → Mic)",
                          xlabel = "retardo (ms)", ylabel = "Pa·s/m", linewidth = 2,
                          title = "Trayectorias identificadas")
plot!(panel_trayectorias, 1e3 .* Δt .* (1:coeficientes_s), s_estimada;
      label = "ŝ (bocina → Err Mic)", linewidth = 2)

panel_aprendizaje = plot(con_fxlms.tiempo, a_db(potencia_suavizada(sin_control.señales[:, 2]));
                         label = "sin control", xlabel = "tiempo (s)",
                         ylabel = "potencia del error (dB, ref. 20 µPa)", linewidth = 2,
                         title = "Curva de aprendizaje en el Err Mic")
plot!(panel_aprendizaje, con_fxlms.tiempo, a_db(potencia_suavizada(con_fxlms.señales[:, 2]));
      label = "con FxLMS", linewidth = 2)

panel_pesos = plot(frecuencias_de_prueba, ganancia_de_los_pesos.(frecuencias_de_prueba);
                   label = "pico_ŝ·|W(f)|", xlabel = "frecuencia (Hz)", ylabel = "ganancia normalizada",
                   linewidth = 2, title = "Respuesta en frecuencia de los pesos")
hline!(panel_pesos, [1.0]; color = :black, linestyle = :dash, label = "ganancia esperada")
vline!(panel_pesos, [banda_con_ruido[1], banda_con_ruido[2]]; color = :gray, linestyle = :dot,
       label = "banda con ruido")

nivel_relativo(P) = 10 .* log10.(max.(P, 1e-30) ./ maximum(espectro_sin))
panel_espectro = plot(frecuencias_de_prueba, nivel_relativo(espectro_sin); label = "sin control",
                      xlabel = "frecuencia (Hz)", ylabel = "nivel relativo (dB)", linewidth = 2,
                      title = "Espectro del error en el Err Mic", ylims = (-80, 5))
plot!(panel_espectro, frecuencias_de_prueba, nivel_relativo(espectro_con); label = "con FxLMS", linewidth = 2)

diagnostico = plot(panel_trayectorias, panel_aprendizaje, panel_espectro, panel_pesos;
                   layout = (4, 1), size = (1000, 1350), left_margin = 6Plots.mm)
mkpath(carpeta_de_graficas)
savefig(diagnostico, joinpath(carpeta_de_graficas, "caso_fxlms_diagnostico.png"))
mostrar_en_pantalla && display(diagnostico)

caso = (; sin_control, con_fxlms, identificacion, s_estimada, h_estimada, pesos = fxlms.pesos)
println("\nFiguras guardadas en: ", carpeta_de_graficas)
