# =============================================================================
# generar_wav_de_ejemplo.jl — Crea un archivo de audio de ejemplo para probar el ruido desde WAV
#
# Genera "audio/ruido_de_ejemplo.wav": 5 s, 44100 Hz, un canal, 16 bits. Imita una máquina:
# ruido de banda ancha con más energía en graves, un zumbido de 120 Hz y variaciones lentas de
# volumen, más una pequeña componente continua (que `ruido_de_wav` elimina).
# Ejecutar:   julia generar_wav_de_ejemplo.jl
# =============================================================================
using WAV, Random

frecuencia_de_muestreo = 44100
duracion = 5.0
n = round(Int, duracion * frecuencia_de_muestreo)
generador = MersenneTwister(7)

blanco = randn(generador, n)
graves = zeros(n)                                    # pasabajas de un polo: más energía en graves
for k in 2:n
    graves[k] = 0.97 * graves[k-1] + 0.03 * blanco[k]
end
t = (0:n-1) ./ frecuencia_de_muestreo
volumen = 1 .+ 0.4 .* sin.(2π * 0.7 .* t)            # variación lenta del volumen
audio = volumen .* (graves ./ maximum(abs.(graves)) .+ 0.3 .* sin.(2π * 120.0 .* t)) .+ 0.02
audio ./= 1.2 * maximum(abs.(audio))                 # que no se pase de ±1

mkpath(joinpath(@__DIR__, "audio"))
ruta = joinpath(@__DIR__, "audio", "ruido_de_ejemplo.wav")
wavwrite(audio, ruta, Fs = frecuencia_de_muestreo, nbits = 16, compression = WAV.WAVE_FORMAT_PCM)
println("Archivo creado: ", ruta)
