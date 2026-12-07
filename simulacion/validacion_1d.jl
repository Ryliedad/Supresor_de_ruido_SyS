# =============================================================================
# validacion_1d.jl  —  Pruebas numéricas de la FDTD 1D (sin dependencias externas)
# Ejecutar:  julia validacion_1d.jl
# =============================================================================
include(joinpath(@__DIR__, "fdtd_1d.jl"))

const c = VELOCIDAD_DEL_SONIDO
const Z = IMPEDANCIA_CARACTERISTICA
const L = 3.0

resultados = Bool[]
function verificar(nombre, condicion, detalle)
    push!(resultados, condicion)
    println(condicion ? "  [OK]    " : "  [FALLA] ", nombre, " — ", detalle)
end

"Pico positivo con interpolación parabólica: devuelve (tiempo, valor)."
function pico_interpolado(tiempo, señal)
    k = argmax(señal)
    (k == 1 || k == length(señal)) && return tiempo[k], señal[k]
    y1, y2, y3 = señal[k-1], señal[k], señal[k+1]
    corrimiento = 0.5 * (y1 - y3) / (y1 - 2y2 + y3)
    Δt = tiempo[2] - tiempo[1]
    return tiempo[k] + corrimiento * Δt, y2 - 0.25 * (y1 - y3) * corrimiento
end

malla = crear_malla(longitud = L, frecuencia_maxima = 10_000.0,
                    celdas_por_longitud_de_onda = 10.0, numero_de_courant = 1.0)
println("Malla: ", malla.numero_de_celdas, " celdas, δ = ", round(malla.delta*1e3, digits=3),
        " mm, Δt = ", round(malla.paso_de_tiempo*1e6, digits=3), " µs, Sc = ", malla.numero_de_courant)

σ = 100e-6; t0 = 6σ
pulso = pulso_gaussiano(t0 = t0, ancho = σ, amplitud = 1.0)

# ---------------------------------------------------------------------------
println("\nPrueba A: velocidad de propagación y ausencia de pérdidas")
r = simular(malla; ruido = pulso, posiciones_microfonos = [0.2, 1.5], duracion = 0.012)
ts = r.tiempo
(tA, aA) = pico_interpolado(ts, r.señales[:, 1]); yA = r.posiciones_reales_microfonos[1]
(tB, aB) = pico_interpolado(ts, r.señales[:, 2]); yB = r.posiciones_reales_microfonos[2]
esperado_A = t0 + yA / c; esperado_B = t0 + yB / c
verificar("llegada al Mic (y≈0,2 m)", abs(tA - esperado_A) < 0.5 * malla.paso_de_tiempo,
          "error de tiempo = $(round((tA-esperado_A)*1e6, digits=3)) µs")
verificar("llegada al Err Mic (y≈1,5 m)", abs(tB - esperado_B) < 0.5 * malla.paso_de_tiempo,
          "error de tiempo = $(round((tB-esperado_B)*1e6, digits=3)) µs")
verificar("amplitud conservada (1 Pa)", abs(aA - 1) < 0.01 && abs(aB - 1) < 0.01,
          "picos = $(round(aA, digits=4)) Pa y $(round(aB, digits=4)) Pa")
verificar("retardo entre micrófonos = Δy/c", abs((tB - tA) - (yB - yA) / c) < malla.paso_de_tiempo,
          "medido $(round((tB-tA)*1e3, digits=4)) ms, esperado $(round((yB-yA)/c*1e3, digits=4)) ms")

# ---------------------------------------------------------------------------
println("\nPrueba B1: reflexión en la pared superior absorbente")
r = simular(malla; ruido = pulso, posiciones_microfonos = [1.5], duracion = 0.030)
(t_principal, a_principal) = pico_interpolado(r.tiempo, r.señales[:, 1])
resto = r.señales[r.tiempo .> t_principal + 3e-3, 1]
R_superior = maximum(abs, resto) / a_principal
verificar("coeficiente de reflexión superior < 1 %", R_superior < 0.01,
          "|R| = $(round(100R_superior, sigdigits=3)) %")

println("\nPrueba B2: reflexión en la Frontera absorbente (pulso emitido por la bocina)")
pulso_bocina = pulso_gaussiano(t0 = t0, ancho = σ, amplitud = 1.0 / Z)   # produce 1 Pa
r = simular(malla; ruido = t -> 0.0, parlante = pulso_bocina,
            posiciones_microfonos = [1.5], duracion = 0.030)
(t_principal, a_principal) = pico_interpolado(r.tiempo, r.señales[:, 1])
resto = r.señales[r.tiempo .> t_principal + 3e-3, 1]
R_frontera = maximum(abs, resto) / a_principal
verificar("la bocina emite P = ρ c u (signo y amplitud)", abs(a_principal - 1) < 0.01,
          "pico = $(round(a_principal, digits=4)) Pa para 1 Pa esperado")
verificar("coeficiente de reflexión en la Frontera < 1 %", R_frontera < 0.01,
          "|R| = $(round(100R_frontera, sigdigits=3)) %")

# ---------------------------------------------------------------------------
println("\nPrueba C: pared superior rígida (debe reflejar con R = +1)")
r = simular(malla; ruido = pulso, posiciones_microfonos = [1.5], duracion = 0.030,
            frontera_superior = :rigida)
antes   = r.tiempo .< 0.009          # primer paso del pulso (subiendo), antes del reflejo
despues = r.tiempo .>= 0.009         # segundo paso (reflejo de la pared rígida)
(t1, a1) = pico_interpolado(r.tiempo[antes],   r.señales[antes, 1])
(t2, a2) = pico_interpolado(r.tiempo[despues], r.señales[despues, 1])
verificar("reflejo en fase y con la misma amplitud", abs(a2 / a1 - 1) < 0.01,
          "segundo pico / primer pico = $(round(a2/a1, digits=4))")
verificar("retardo del reflejo = 2·(L − y)/c", abs((t2 - t1) - 2 * (L - r.posiciones_reales_microfonos[1]) / c) < malla.paso_de_tiempo,
          "medido $(round((t2-t1)*1e3, digits=4)) ms, esperado $(round(2*(L-r.posiciones_reales_microfonos[1])/c*1e3, digits=4)) ms")

# ---------------------------------------------------------------------------
println("\nPrueba D: intensidad de una onda plana progresiva, I = p²/(ρc)")
presion_eficaz = 0.2                                   # 80 dB de presión sonora
ruido_tono = ruido_de_tonos([500.0]; presion_eficaz = presion_eficaz, duracion_rampa = 0.02)
r = simular(malla; ruido = ruido_tono, posiciones_microfonos = [0.2, 1.5],
            duracion = 0.10, ventana_intensidad = (0.05, 0.09))   # 20 periodos completos
I_esperada = presion_eficaz^2 / Z
I_celdas = r.intensidad_media[3:end-1]                 # se excluye la celda 1 (campo disperso)
desviacion = maximum(abs.(I_celdas ./ I_esperada .- 1))
verificar("intensidad uniforme y igual a p²/(ρc) en todo el tubo", desviacion < 0.01,
          "esperada $(round(I_esperada*1e6, digits=3)) µW/m², desviación máxima $(round(100desviacion, sigdigits=3)) %")
verificar("la intensidad apunta hacia +y (de la Frontera a la bocina)", all(I_celdas .> 0), "todas las celdas positivas")
println("         nivel de intensidad esperado = ", round(nivel_de_intensidad(I_esperada), digits=2), " dB")
println("         nivel de intensidad medido   = ", round(nivel_de_intensidad(sum(I_celdas)/length(I_celdas)), digits=2), " dB")

# ---------------------------------------------------------------------------
println("\nPrueba E1: cancelación ideal en el Err Mic (referencia perfecta, causal)")
y_mic, y_err = 0.2, 2.0
frecuencias = [100.0, 250.0, 700.0]
ruido_mt = ruido_de_tonos(frecuencias; presion_eficaz = 0.2)
celda_err = celda_mas_cercana(malla, y_err); y_err_real = posicion_de_celda(malla, celda_err)
retardo_ideal = (2 * y_err_real - L) / c                # u(t) = -ruido(t - retardo)/Z
parlante_ideal = t -> -ruido_mt(t - retardo_ideal) / Z
ventana = (0.08, 0.14)
sin_control = simular(malla; ruido = ruido_mt, posiciones_microfonos = [y_err], duracion = 0.14)
con_control = simular(malla; ruido = ruido_mt, parlante = parlante_ideal,
                      posiciones_microfonos = [y_err], duracion = 0.14)
indices = findall(t -> ventana[1] <= t <= ventana[2], sin_control.tiempo)
atenuacion_db = 20 * log10(valor_eficaz(con_control.señales[indices, 1]) / valor_eficaz(sin_control.señales[indices, 1]))
verificar("atenuación en el Err Mic mayor a 40 dB", atenuacion_db < -40,
          "atenuación = $(round(atenuacion_db, digits=1)) dB (Err Mic en y = $(round(y_err_real, digits=3)) m)")

# ---------------------------------------------------------------------------
println("\nPrueba E2: efecto de la causalidad con las posiciones por defecto (Mic 0,2 m; Err Mic 1,5 m)")
y_mic, y_err = 0.2, 1.5
celda_mic = celda_mas_cercana(malla, y_mic); y_mic_real = posicion_de_celda(malla, celda_mic)
celda_err = celda_mas_cercana(malla, y_err); y_err_real = posicion_de_celda(malla, celda_err)
τ_error = (L + y_mic_real - 2 * y_err_real) / c        # cuánto llega tarde el antirruido
println("         el antirruido llega tarde τ = ", round(τ_error*1e3, digits=4), " ms (Dm − 2·Do = ",
        round(L - y_mic_real - 2*(L - y_err_real), digits=3), " m)")
for f in (100.0, 250.0, 500.0, 1000.0)
    ruido_f = ruido_de_tonos([f]; presion_eficaz = 0.2)
    # mejor controlador causal con referencia perfecta: u(t) = -P_ref(t)/Z, P_ref(t) = ruido(t - y_mic/c)
    parlante_causal = t -> -ruido_f(t - y_mic_real / c) / Z
    sin_c = simular(malla; ruido = ruido_f, posiciones_microfonos = [y_err], duracion = 0.14)
    con_c = simular(malla; ruido = ruido_f, parlante = parlante_causal, posiciones_microfonos = [y_err], duracion = 0.14)
    idx = findall(t -> 0.08 <= t <= 0.14, sin_c.tiempo)
    medido   = 20 * log10(valor_eficaz(con_c.señales[idx, 1]) / valor_eficaz(sin_c.señales[idx, 1]))
    previsto = 20 * log10(2 * abs(sin(pi * f * τ_error)))
    verificar("tono de $(Int(f)) Hz", abs(medido - previsto) < 0.5,
              "medido $(round(medido, digits=2)) dB, previsto 20·log10(2|sin(π f τ)|) = $(round(previsto, digits=2)) dB")
end

println("\nResumen: ", count(resultados), " de ", length(resultados), " verificaciones correctas.")
