# =============================================================================
# ruido_wav_1d.jl — Ruido de la simulación leído desde un archivo de audio WAV
#
# Se incluye DESPUÉS de fdtd_1d.jl (usa `rampa_suave` y `valor_eficaz` de ese archivo).
# Requiere WAV.jl (instalación única:  julia> using Pkg; Pkg.add("WAV")).
#
# El motor pide el ruido como una función  t -> presión en Pa  que se evalúa en instantes
# arbitrarios, no solo en las muestras del archivo. Por eso `ruido_de_wav` prepara el audio
# y devuelve esa función. Lo que hace, en orden:
#   1. Lee el archivo (cualquier frecuencia de muestreo; un canal, o el promedio de todos).
#   2. Recorta el tramo que se va a simular.
#   3. Le quita la componente continua (el promedio), que no es sonido.
#   4. Lo pasa por un filtro pasabajas FIR para que no tenga contenido por encima de lo que
#      la malla representa bien (`frecuencia_maxima`). El filtro es de fase cero: no retarda
#      ni deforma el audio.
#   5. Lo escala para que la presión eficaz del tramo sea la pedida (en pascales). El WAV solo
#      trae números entre −1 y 1: el nivel real lo decide usted.
#   6. Entre muestras del archivo interpola linealmente; antes de t = 0 vale cero y la entrada
#      es suave (rampa), como pide el motor.
# =============================================================================
using WAV

"""
    filtro_pasabajas_fir(frecuencia_de_corte, frecuencia_de_muestreo, numero_de_coeficientes)

Respuesta al impulso de un pasabajas por el método de la ventana: la sinc ideal
h[n] = sin(2π·fc·n)/(π·n), con fc = frecuencia_de_corte/frecuencia_de_muestreo, multiplicada
por una ventana de Blackman para que sea finita, y normalizada para tener ganancia 1 en continua.
`numero_de_coeficientes` debe ser impar. Con más coeficientes la transición es más angosta.
"""
function filtro_pasabajas_fir(frecuencia_de_corte, frecuencia_de_muestreo, numero_de_coeficientes)
    @assert isodd(numero_de_coeficientes) "numero_de_coeficientes debe ser impar"
    M  = (numero_de_coeficientes - 1) ÷ 2
    fc = frecuencia_de_corte / frecuencia_de_muestreo
    h  = zeros(2M + 1)
    for n in -M:M
        ideal   = n == 0 ? 2fc : sin(2π * fc * n) / (π * n)
        ventana = 0.42 + 0.5 * cos(π * n / M) + 0.08 * cos(2π * n / M)
        h[n + M + 1] = ideal * ventana
    end
    return h ./ sum(h)
end

"Convolución de `señal` con el filtro simétrico `h`, centrada (fase cero); fuera del vector se supone cero."
function filtrar_fase_cero(señal::Vector{Float64}, h::Vector{Float64})
    M, N = (length(h) - 1) ÷ 2, length(señal)
    salida = zeros(N)
    for n in 1:N
        acumulado = 0.0
        @inbounds for j in max(1, n + M + 1 - N):min(2M + 1, n + M)
            acumulado += h[j] * señal[n + M + 1 - j]
        end
        salida[n] = acumulado
    end
    return salida
end

"""
    ruido_de_wav(ruta; frecuencia_maxima, duracion, presion_eficaz, inicio, canal,
                 duracion_rampa, coeficientes_del_filtro, frecuencia_de_corte, informar)

Devuelve la función `t -> presión (Pa)` para usar como `ruido` en `simular` o
`simular_con_controlador`.

Entradas
- `ruta`                    : archivo .wav.
- `frecuencia_maxima` (Hz)  : la de la malla; el audio se limita por debajo de ella.
- `duracion` (s)            : cuánto audio se necesita (la duración de la simulación).
- `presion_eficaz` (Pa)     : presión eficaz del tramo usado (0,2 Pa = 80 dB). Por defecto, 0,2.
- `inicio` (s)              : instante del archivo donde empieza el tramo. Por defecto, 0.
- `canal`                   : 0 = promedio de los canales (por defecto), 1 = izquierdo, 2 = derecho.
- `duracion_rampa` (s)      : entrada suave al inicio. Por defecto, 0,02.
- `coeficientes_del_filtro` : longitud (impar) del FIR pasabajas. Por defecto, 2001.
- `frecuencia_de_corte` (Hz): por defecto, 0,9·frecuencia_maxima.
- `informar`                : si es verdadero, imprime qué se hizo con el archivo.
"""
function ruido_de_wav(ruta::AbstractString; frecuencia_maxima, duracion,
                      presion_eficaz = 0.2, inicio = 0.0, canal = 0,
                      duracion_rampa = 0.02, coeficientes_del_filtro = 2001,
                      frecuencia_de_corte = 0.9 * frecuencia_maxima, informar = true)
    isfile(ruta) || error("No se encontró el archivo de audio: ", ruta)
    muestras, fs_leida = wavread(ruta)
    fs = Float64(fs_leida)
    numero_de_canales = size(muestras, 2)
    canal in 0:numero_de_canales ||
        error("El archivo tiene $numero_de_canales canal(es); canal = $canal no existe")
    fs >= 2 * frecuencia_de_corte ||
        error("El archivo se muestrea a $fs Hz y no alcanza para representar hasta $frecuencia_de_corte Hz")

    señal = canal == 0 ? vec(sum(muestras, dims = 2)) ./ numero_de_canales :
                         Vector{Float64}(muestras[:, canal])
    duracion_del_archivo = length(señal) / fs

    primera = floor(Int, inicio * fs) + 1
    ultima  = ceil(Int, (inicio + duracion) * fs) + 1
    ultima <= length(señal) ||
        error("El archivo dura ", round(duracion_del_archivo, digits = 3), " s y se necesitan ",
              round(inicio + duracion, digits = 3), " s (inicio + duración de la simulación)")

    # El filtro necesita M muestras a cada lado del tramo para no tener efectos de borde
    M = (coeficientes_del_filtro - 1) ÷ 2
    desde, hasta = max(1, primera - M), min(length(señal), ultima + M)
    trozo = señal[desde:hasta]
    trozo .-= sum(señal[primera:ultima]) / (ultima - primera + 1)          # quita la componente continua
    filtrada = filtrar_fase_cero(trozo, filtro_pasabajas_fir(frecuencia_de_corte, fs, coeficientes_del_filtro))
    segmento = filtrada[(primera - desde + 1):(ultima - desde + 1)]

    rms = valor_eficaz(segmento)
    rms > 0 || error("El tramo elegido del archivo es silencio: no hay ruido que simular")
    escala = presion_eficaz / rms
    segmento .*= escala

    if informar
        println("Ruido desde WAV: ", ruta)
        println("  archivo: ", round(fs, digits = 1), " Hz, ", numero_de_canales, " canal(es), ",
                round(duracion_del_archivo, digits = 2), " s; tramo usado: de ", inicio, " s a ",
                round(inicio + duracion, digits = 3), " s (",
                canal == 0 ? "promedio de canales" : "canal $canal", ")")
        println("  filtrado por debajo de ", round(frecuencia_de_corte, digits = 1),
                " Hz; presión eficaz ajustada a ", presion_eficaz, " Pa (factor de escala ",
                round(escala, sigdigits = 4), " Pa por unidad del WAV)")
    end

    return function (t)
        t <= 0 && return 0.0
        x = t * fs
        i = floor(Int, x)
        i + 1 > length(segmento) && return 0.0
        a = segmento[i + 1]
        b = segmento[min(i + 2, length(segmento))]
        return rampa_suave(t, duracion_rampa) * (a + (x - i) * (b - a))
    end
end
