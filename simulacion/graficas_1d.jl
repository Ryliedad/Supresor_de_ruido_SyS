# =============================================================================
# graficas_1d.jl  —  Gráficas de la FDTD 1D (usa Plots.jl)
#
# Instalación (una sola vez):   julia> using Pkg; Pkg.add("Plots")
# Uso desde el REPL:
#     julia> include("graficas_1d.jl")
#     julia> generar_graficas()            # guarda tres PNG en la carpeta "graficas"
#
# Compara tres casos con el mismo ruido (tonos de 100, 250 y 700 Hz, 80 dB de presión):
#   1. Sin control.
#   2. Control ideal: referencia perfecta y Err Mic en y = 2,0 m (causal con margen).
#   3. Control causal con las posiciones por defecto (Mic 0,2 m, Err Mic 1,5 m):
#      el antirruido llega tarde, y se ve el efecto en las gráficas.
# En los casos 2 y 3 la "referencia perfecta" conoce exactamente el ruido que entra
# (sin el antirruido contaminando el micrófono de referencia): sirve para validar la
# física, no para evaluar el controlador PID.
# =============================================================================
using Plots
isdefined(Main, :simular) || include(joinpath(@__DIR__, "fdtd_1d.jl"))

const LONGITUD_DEL_TUBO = 3.0

"Nivel de presión sonora en dB (referencia 20 µPa) con piso numérico."
nivel_de_presion(p; piso_db = -20.0) =
    max(20 * log10(max(p, 1e-30) / PRESION_DE_REFERENCIA), piso_db)

"Presión eficaz en cada celda, calculada con las instantáneas dentro de la ventana."
function perfil_de_presion_eficaz(resultado, ventana)
    indices = findall(τ -> ventana[1] <= τ <= ventana[2], resultado.tiempo_instantaneas)
    matriz = reduce(hcat, resultado.instantaneas[indices])        # celdas × instantes
    return sqrt.(vec(sum(abs2, matriz, dims = 2)) ./ length(indices))
end

# ----------------------------------------------------------------------------
# Escenarios
# ----------------------------------------------------------------------------
function ejecutar_escenarios(; frecuencia_maxima = 2000.0, celdas_por_longitud_de_onda = 20.0,
                               frecuencias_del_ruido = [100.0, 250.0, 700.0], presion_eficaz = 0.2,
                               y_mic = 0.2, y_err_defecto = 1.5, y_err_ideal = 2.0,
                               duracion = 0.14, ventana = (0.08, 0.14))
    c = VELOCIDAD_DEL_SONIDO
    Z = IMPEDANCIA_CARACTERISTICA
    malla = crear_malla(longitud = LONGITUD_DEL_TUBO, frecuencia_maxima = frecuencia_maxima,
                        celdas_por_longitud_de_onda = celdas_por_longitud_de_onda,
                        numero_de_courant = 1.0)
    ruido = ruido_de_tonos(frecuencias_del_ruido; presion_eficaz = presion_eficaz)
    posiciones = [y_mic, y_err_defecto, y_err_ideal]

    correr(parlante) = simular(malla; ruido = ruido, parlante = parlante,
                               posiciones_microfonos = posiciones, duracion = duracion,
                               ventana_intensidad = ventana, guardar_cada = 1)

    sin_control = correr(t -> 0.0)

    y_ideal = posicion_de_celda(malla, celda_mas_cercana(malla, y_err_ideal))
    retardo_ideal = (2 * y_ideal - LONGITUD_DEL_TUBO) / c
    ideal = correr(t -> -ruido(t - retardo_ideal) / Z)

    y_mic_real = posicion_de_celda(malla, celda_mas_cercana(malla, y_mic))
    causal = correr(t -> -ruido(t - y_mic_real / c) / Z)

    return (; malla, ventana, sin_control, ideal, causal,
              posiciones = sin_control.posiciones_reales_microfonos)
end

casos(e) = [("Sin control", e.sin_control, :black),
            ("Control ideal (Err Mic en y = 2,0 m)", e.ideal, :dodgerblue),
            ("Control causal, posiciones por defecto (Err Mic en y = 1,5 m)", e.causal, :crimson)]

# ----------------------------------------------------------------------------
# Figura 1: diagrama espacio-tiempo de la presión
# ----------------------------------------------------------------------------
function grafica_espacio_tiempo(e; ventana_visible = (0.10, 0.12))
    todas = reduce(hcat, e.sin_control.instantaneas)
    limite = maximum(abs, todas)
    paneles = []
    for (titulo, r, _) in casos(e)
        idx = findall(τ -> ventana_visible[1] <= τ <= ventana_visible[2], r.tiempo_instantaneas)
        matriz = reduce(hcat, r.instantaneas[idx])[2:end, :]      # sin la celda 1 (campo disperso)
        panel = heatmap(1e3 .* r.tiempo_instantaneas[idx], r.y_celdas[2:end], matriz;
                        c = :balance, clims = (-limite, limite), title = titulo,
                        xlabel = "tiempo (ms)", ylabel = "posición y (m)",
                        colorbar = true, colorbar_title = "presión (Pa)", legend = false,
                        yticks = ([e.posiciones[1], e.posiciones[2], e.posiciones[3], 3.0],
                                  ["Mic (0,2)", "Err Mic (1,5)", "Err Mic (2,0)", "3,0"]))
        for y_micro in e.posiciones
            hline!(panel, [y_micro]; color = :black, linestyle = :dash, label = "")
        end
        push!(paneles, panel)
    end
    return plot(paneles...; layout = (3, 1), size = (1000, 1100), left_margin = 6Plots.mm)
end

# ----------------------------------------------------------------------------
# Figura 2: señales de presión en los tres micrófonos
# ----------------------------------------------------------------------------
function grafica_senales(e; ventana_visible = (0.10, 0.12))
    nombres = ["Mic de referencia", "Err Mic por defecto", "Err Mic ideal"]
    paneles = []
    for k in 1:3
        panel = plot(; title = "$(nombres[k]) (y = $(round(e.posiciones[k], digits = 2)) m)",
                       xlabel = "tiempo (ms)", ylabel = "presión (Pa)", legend = :outerright)
        for (nombre, r, color) in casos(e)
            idx = findall(τ -> ventana_visible[1] <= τ <= ventana_visible[2], r.tiempo)
            plot!(panel, 1e3 .* r.tiempo[idx], r.señales[idx, k]; label = nombre, color = color, linewidth = 1.5)
        end
        push!(paneles, panel)
    end
    return plot(paneles...; layout = (3, 1), size = (1100, 900), left_margin = 6Plots.mm)
end

# ----------------------------------------------------------------------------
# Figura 3: perfiles a lo largo del tubo
# ----------------------------------------------------------------------------
function grafica_perfiles(e)
    y = e.sin_control.y_celdas[2:end]
    p_intensidad = plot(; title = "Intensidad media con signo (positiva = hacia la bocina)",
                          ylabel = "Iy (µW/m²)", legend = :outerright)
    p_nivel_i = plot(; title = "Nivel de intensidad (piso en −20 dB)",
                       ylabel = "dB (ref. 1e-12 W/m²)", legend = :outerright)
    p_nivel_p = plot(; title = "Nivel de presión sonora (piso en −20 dB)",
                       xlabel = "posición y (m)", ylabel = "dB (ref. 20 µPa)", legend = :outerright)
    for (nombre, r, color) in casos(e)
        intensidad = r.intensidad_media[2:end]
        presion = perfil_de_presion_eficaz(r, e.ventana)[2:end]
        plot!(p_intensidad, y, 1e6 .* intensidad; label = nombre, color = color, linewidth = 2)
        plot!(p_nivel_i, y, nivel_de_intensidad.(intensidad); label = nombre, color = color, linewidth = 2)
        plot!(p_nivel_p, y, nivel_de_presion.(presion); label = nombre, color = color, linewidth = 2)
    end
    for panel in (p_intensidad, p_nivel_i, p_nivel_p)
        vline!(panel, [e.posiciones[1]]; color = :gray, linestyle = :dash, label = "Mic (0,2 m)")
        vline!(panel, [e.posiciones[2]]; color = :darkgreen, linestyle = :dash, label = "Err Mic (1,5 m)")
        vline!(panel, [e.posiciones[3]]; color = :purple, linestyle = :dash, label = "Err Mic (2,0 m)")
    end
    return plot(p_intensidad, p_nivel_i, p_nivel_p; layout = (3, 1), size = (1100, 1000),
                left_margin = 6Plots.mm)
end

# ----------------------------------------------------------------------------
# Resumen numérico en consola
# ----------------------------------------------------------------------------
function imprimir_resumen(e)
    println("Presión eficaz en los micrófonos (ventana ", e.ventana, " s):")
    nombres = ["Mic (0,2 m)", "Err Mic (1,5 m)", "Err Mic (2,0 m)"]
    for k in 1:3
        idx = findall(τ -> e.ventana[1] <= τ <= e.ventana[2], e.sin_control.tiempo)
        base = valor_eficaz(e.sin_control.señales[idx, k])
        println("  ", nombres[k], ":  sin control = ", round(nivel_de_presion(base), digits = 1), " dB")
        for (nombre, r, _) in casos(e)[2:end]
            p = valor_eficaz(r.señales[idx, k])
            println("      ", nombre, ": ", round(nivel_de_presion(p), digits = 1), " dB  (",
                    round(20 * log10(max(p, 1e-30) / base), digits = 1), " dB respecto a sin control)")
        end
    end
end

"""
    generar_graficas(; carpeta = "graficas", mostrar = true)

Ejecuta los tres escenarios, guarda tres PNG (espacio_tiempo, senales_microfonos,
perfiles) en `carpeta` y, si `mostrar` es verdadero, también los abre en pantalla.
"""
function generar_graficas(; carpeta = "graficas", mostrar = true)
    mkpath(carpeta)
    println("Simulando los tres escenarios...")
    e = ejecutar_escenarios()
    imprimir_resumen(e)
    figuras = ["espacio_tiempo"     => grafica_espacio_tiempo(e),
               "senales_microfonos" => grafica_senales(e),
               "perfiles"           => grafica_perfiles(e)]
    for (nombre, figura) in figuras
        ruta = joinpath(carpeta, nombre * ".png")
        savefig(figura, ruta)
        println("Guardada: ", ruta)
        mostrar && display(figura)
    end
    return e
end

if abspath(PROGRAM_FILE) == @__FILE__
    generar_graficas(mostrar = false)
end
