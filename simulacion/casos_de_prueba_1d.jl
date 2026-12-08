# =============================================================================
# casos_de_prueba_1d.jl — Tres escenarios de ejemplo de la simulación FDTD 1D
#
# Los tres casos usan el mismo tubo y el mismo ruido; solo cambia lo que hace la bocina:
#   1. Sin control      : la bocina está apagada.
#   2. Control ideal    : la bocina emite el ruido invertido y retardado, de modo que
#                         la presión se anula en el Err Mic (referencia perfecta).
#   3. Función propia   : la bocina emite una función escrita por el usuario
#                         (aquí, un tono de 200 Hz); es el lugar para probar otras.
#
# Cada caso imprime un resumen y guarda su figura en la carpeta "graficas" con
# `graficar_caso`, definida en fdtd_1d.jl (requiere Plots.jl; instalación única:
# julia> using Pkg; Pkg.add("Plots")).
#
# Ejecutar (en la misma carpeta que fdtd_1d.jl):   julia casos_de_prueba_1d.jl
# Desde el REPL:  include("casos_de_prueba_1d.jl")  abre las figuras y deja `casos`
# con los tres resultados.
# =============================================================================
include(joinpath(@__DIR__, "fdtd_1d.jl"))

# -----------------------------------------------------------------------------
# 1. Parámetros del escenario (editables)
# -----------------------------------------------------------------------------
longitud_del_tubo           = 3.0                      # m
frecuencia_maxima           = 2000.0                   # Hz, frecuencia más alta que se representa
celdas_por_longitud_de_onda = 20.0
frecuencias_del_ruido       = [100.0, 250.0, 700.0]    # Hz
presion_eficaz_del_ruido    = 0.2                      # Pa (80 dB de presión sonora)
posicion_mic                = 0.2                      # m, micrófono de referencia (medida desde la Frontera)
posicion_err_mic            = 2.0                      # m, micrófono de error
duracion                    = 0.14                     # s
ventana                     = (0.08, 0.14)             # s, intervalo en que se miden los resultados

# -----------------------------------------------------------------------------
# 2. Construcción común: malla y ruido
# -----------------------------------------------------------------------------
const Z = IMPEDANCIA_CARACTERISTICA
const c = VELOCIDAD_DEL_SONIDO

malla = crear_malla(longitud = longitud_del_tubo, frecuencia_maxima = frecuencia_maxima,
                    celdas_por_longitud_de_onda = celdas_por_longitud_de_onda)
ruido = ruido_de_tonos(frecuencias_del_ruido; presion_eficaz = presion_eficaz_del_ruido)

# Posición real del Err Mic (centro de la celda más cercana a la pedida)
y_err_real = posicion_de_celda(malla, celda_mas_cercana(malla, posicion_err_mic))

# -----------------------------------------------------------------------------
# 3. Función de la bocina de cada caso: t (s) -> velocidad (m/s)
#    Para producir una onda de presión p(t) la bocina debe emitir p(t)/Z.
# -----------------------------------------------------------------------------
# Caso 1: apagada
parlante_sin_control = t -> 0.0

# Caso 2: ruido invertido y retardado hasta que llegue al Err Mic a la vez que el ruido
retardo_ideal  = (2 * y_err_real - longitud_del_tubo) / c
parlante_ideal = t -> -ruido(t - retardo_ideal) / Z

# Caso 3: función propia. Un tono de 200 Hz de 0,1 Pa de amplitud con entrada suave de 20 ms
parlante_propio = t -> rampa_suave(t, 0.02) * (0.1 / Z) * sin(2π * 200.0 * t)

# -----------------------------------------------------------------------------
# 4. Simulación de los tres casos
# -----------------------------------------------------------------------------
# guardar_cada = 1 guarda la presión de todas las celdas en cada paso (la usan las gráficas)
correr(parlante) = simular(malla; ruido = ruido, parlante = parlante,
                           posiciones_microfonos = [posicion_mic, posicion_err_mic],
                           duracion = duracion, ventana_intensidad = ventana,
                           guardar_cada = 1)

casos = (sin_control = correr(parlante_sin_control),
         ideal       = correr(parlante_ideal),
         propio      = correr(parlante_propio))

# -----------------------------------------------------------------------------
# 5. Resumen de resultados
# -----------------------------------------------------------------------------
"Presión eficaz (Pa) de un micrófono dentro de la ventana de medida."
function presion_eficaz_en(resultado, columna)
    indices = findall(t -> ventana[1] <= t <= ventana[2], resultado.tiempo)
    return valor_eficaz(resultado.señales[indices, columna])
end

function resumir(nombre, resultado)
    println("\n", nombre)
    for (k, etiqueta) in enumerate(("Mic    ", "Err Mic"))
        p      = presion_eficaz_en(resultado, k)
        p_base = presion_eficaz_en(casos.sin_control, k)
        println("  ", etiqueta, " (y = ", round(resultado.posiciones_reales_microfonos[k], digits = 2),
                " m): ", round(nivel_de_presion(p), digits = 1), " dB de presión sonora, ",
                round(20 * log10(max(p, 1e-30) / p_base), digits = 1), " dB respecto a sin control")
    end
    I = resultado.intensidad_media[resultado.celdas_microfonos[2]]
    println("  Intensidad en el Err Mic: ", round(1e6 * I, digits = 2), " µW/m²  (nivel ",
            round(nivel_de_intensidad(I), digits = 1), " dB)")
end

resumir("Caso 1: sin control", casos.sin_control)
resumir("Caso 2: control ideal", casos.ideal)
resumir("Caso 3: función propia en la bocina (tono de 200 Hz)", casos.propio)

# -----------------------------------------------------------------------------
# 6. Gráficas de cada caso
# -----------------------------------------------------------------------------
carpeta_de_graficas = joinpath(@__DIR__, "graficas")
mostrar_en_pantalla = isinteractive()                 # abre las figuras solo desde el REPL
limite_de_color     = 4 * presion_eficaz_del_ruido    # Pa, misma escala de color en los tres casos

graficar_caso("Caso 1: sin control", casos.sin_control; ventana_medida = ventana,
              limite_de_color = limite_de_color, mostrar = mostrar_en_pantalla,
              ruta = joinpath(carpeta_de_graficas, "caso_1_sin_control.png"))

graficar_caso("Caso 2: control ideal", casos.ideal; ventana_medida = ventana,
              limite_de_color = limite_de_color, mostrar = mostrar_en_pantalla,
              ruta = joinpath(carpeta_de_graficas, "caso_2_control_ideal.png"))

graficar_caso("Caso 3: función propia en la bocina (tono de 200 Hz)", casos.propio;
              ventana_medida = ventana, limite_de_color = limite_de_color,
              mostrar = mostrar_en_pantalla,
              ruta = joinpath(carpeta_de_graficas, "caso_3_funcion_propia.png"))

println("\nFiguras guardadas en: ", carpeta_de_graficas)
1