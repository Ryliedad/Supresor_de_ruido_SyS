# Supresor_de_ruido_SyS

El objetivo de este repositorio es crear una simulación de un supresor de ruido dentro de un recinto acústico para la clase de **Señales y Sistemas II**, modelando la propagación del sonido mediante **FDTD** y el procesamiento/control de señales en **Julia**.

## Alcance del sistema

Simular un entorno acústico (en 1D/2D como base) que contemple:
- Una **fuente primaria de ruido** operando dentro del recinto.
- Un **sistema cancelador** (sensor, filtrado/control y fuente secundaria) funcionando dentro de la misma simulación en el tiempo.
- El análisis de la señal antes y después de la cancelación (en el tiempo y en frecuencia).

## Herramientas

Para la realización de este proyecto se usarán las siguientes herramientas.

### JuliaLang
<img width="292" height="165" alt="image" src="https://github.com/user-attachments/assets/c8f20a90-1f7b-4ff0-9ce1-067f3bf24f54" />

[Página](https://julialang.org) | [Documentación](https://docs.julialang.org)

Es un lenguaje de programación científica con gran facilidad para el modelado matemático, el cálculo numérico y la representación gráfica.

#### Instalación
Para la descarga e instalación hágase uso de la [guía de instalación](https://docs.julialang.org/en/v1/manual/installation/) de Julia o de la [página oficial de instalación](https://julialang.org/install/).
Sin embargo, para sistemas **Linux** basados en **Debian** aquí va una pequeña guía:

1. Verificamos que `curl` esté instalado. Debería venir por defecto en el sistema, pero no sobra verificar.
   ```bash
   sudo apt update && sudo apt install -y curl ca-certificates
   ```
   <img width="966" height="444" alt="image" src="https://github.com/user-attachments/assets/1dabc7eb-5361-411f-b1c8-008d5ab97edf" />

2. Descargamos el lenguaje por medio de su instalador **juliaup**.
   ```bash
   curl -fsSL https://install.julialang.org | sh
   ```
   <img width="966" height="721" alt="image" src="https://github.com/user-attachments/assets/830bcd1e-52de-45a2-b2cc-f915884b86a5" />

   Aceptamos la instalación con las opciones por defecto (Enter) y el instalador hace el resto por sí solo.

   <img width="966" height="151" alt="image" src="https://github.com/user-attachments/assets/a1973623-a5ee-4ea1-9731-512f4c77c547" />

3. Verificamos la instalación. Si el comando no se reconoce, abrimos una terminal nueva para que se actualice el `PATH`.
   ```bash
   juliaup status
   julia --version
   ```
   Esto debe mostrar la versión instalada.

4. Para usar el entorno desde la terminal basta con escribir:
   ```bash
   julia
   ```
   <img width="955" height="691" alt="image" src="https://github.com/user-attachments/assets/dea660ce-dc7a-4a9f-978f-fa6e861997d0" />

   Esto nos da acceso al entorno de programación interactivo (REPL).

#### En Visual Studio Code
Para usar el lenguaje en VS Code simplemente descargamos la [extensión de Julia](https://marketplace.visualstudio.com/items?itemName=julialang.language-julia) y creamos un archivo **.jl**.

<img width="287" height="390" alt="image" src="https://github.com/user-attachments/assets/799175cc-ea44-4c2a-9c93-9f50a7a238d0" />

#### Pluto.jl

[Documentación](https://plutojl.org/en/docs/)

Entorno de cuadernos (notebooks) interactivos y reactivos para Julia: cuando cambia una variable o se mueve un control deslizante, las celdas dependientes se actualizan automáticamente.

##### Instalación
1. Ejecutamos `julia` en la terminal (Bash).

   <img width="756" height="289" alt="image" src="https://github.com/user-attachments/assets/45b81a24-fb8a-40e3-8a12-19fd06c21fe3" />

2. Instalamos Pluto con el siguiente comando (puede tardar unos minutos):
   ```julia
   import Pkg; Pkg.add("Pluto")
   ```
3. Ejecutamos Pluto:
   ```julia
   import Pluto; Pluto.run()
   ```
   Esto abre una ventana en el navegador con la herramienta.

> **Nota:** Pluto administra los paquetes de cada cuaderno por sí mismo. Dentro de un notebook basta con escribir `using Plots` y Pluto instala lo necesario automáticamente.

#### Plots.jl

[Documentación](https://docs.juliaplots.org/stable/)

Librería de visualización con una interfaz unificada para crear gráficas de señales, espectros, diagramas de Bode y mapas de calor, y para generar animaciones.

##### Instalación
```julia
import Pkg; Pkg.add("Plots")
```
Prueba rápida (debe mostrar una gráfica del seno):
```julia
using Plots
plot(sin, 0, 2π)
```

#### Symbolics.jl

[Documentación](https://docs.sciml.ai/Symbolics/stable/)

Librería de álgebra simbólica: permite escribir, derivar y simplificar ecuaciones de forma natural, como en el papel.

##### Instalación
```julia
import Pkg; Pkg.add("Symbolics")
```
Prueba rápida (debe devolver la derivada simbólica de sin²(x), equivalente a 2sin(x)cos(x)):
```julia
using Symbolics
@variables x
Symbolics.derivative(sin(x)^2, x)
```

#### DSP.jl

[Documentación](https://docs.juliadsp.org/stable/)

Herramientas de procesamiento digital de señales: diseño y aplicación de filtros, convolución, ventanas y análisis espectral.

##### Instalación
```julia
import Pkg; Pkg.add("DSP")
```
Prueba rápida (convolución de dos señales; debe devolver `[0.0, 1.0, 2.5, 4.0, 1.5]`):
```julia
using DSP
conv([1, 2, 3], [0, 1, 0.5])
```

#### ControlSystems.jl

[Documentación](https://juliacontrol.github.io/ControlSystems.jl/stable/)

Análisis y diseño de sistemas de control: funciones de transferencia, controladores PID (proporcional-integral-derivativo), diagramas de Bode y de Nyquist, y márgenes de estabilidad.

##### Instalación
```julia
import Pkg; Pkg.add("ControlSystems")
```
Prueba rápida (crea la función de transferencia 1/(s+1)):
```julia
using ControlSystems
G = tf(1, [1, 1])
```

#### FFTW.jl

[Documentación](https://juliamath.github.io/FFTW.jl/stable/)

Interfaz a la librería FFTW para calcular la transformada rápida de Fourier (FFT), usada para obtener el espectro en frecuencia de las señales.

##### Instalación
```julia
import Pkg; Pkg.add("FFTW")
```
Prueba rápida (el espectro de un impulso es plano; debe devolver `[1.0, 1.0, 1.0, 1.0]`):
```julia
using FFTW
abs.(fft([1, 0, 0, 0]))
```

#### WAV.jl

[Repositorio y documentación](https://github.com/dancasimiro/WAV.jl)

Lectura y escritura de archivos de audio en formato WAV, para cargar ruido real y guardar los resultados de la simulación.

##### Instalación
```julia
import Pkg; Pkg.add("WAV")
```
Prueba rápida (genera un tono de 1 kHz y lo guarda como `prueba.wav`):
```julia
using WAV
fs = 8e3
t = 0.0:1/fs:prevfloat(1.0)
y = sin.(2π * 1e3 * t) * 0.1
wavwrite(y, "prueba.wav", Fs=fs)
```

#### Instalación de todas las librerías con un solo comando

Desde la terminal (Bash), en la carpeta del repositorio, instalamos todo en el entorno del proyecto. Esto crea los archivos `Project.toml` y `Manifest.toml`, que guardan las versiones exactas usadas:

```bash
julia --project=. -e 'import Pkg; Pkg.add(["Pluto", "Plots", "Symbolics", "DSP", "ControlSystems", "FFTW", "WAV"])'
```

Quien clone el repositorio solo necesita ejecutar:

```bash
julia --project=. -e 'import Pkg; Pkg.instantiate()'
```

Y para abrir Pluto con ese entorno:

```bash
julia --project=. -e 'import Pluto; Pluto.run()'
```

Si se prefiere instalar en el entorno global de Julia (sin `Project.toml`), basta quitar `--project=.`:

```bash
julia -e 'import Pkg; Pkg.add(["Pluto", "Plots", "Symbolics", "DSP", "ControlSystems", "FFTW", "WAV"])'
```

> La primera instalación y la primera ejecución de cada librería tardan varios minutos porque Julia precompila los paquetes. Las siguientes veces es mucho más rápido.
### FDTD

Herramienta de simulación numérica explícita en el dominio del tiempo (*Finite-Difference Time-Domain*), originalmente popularizada en electromagnetismo (esquema escalonado de Yee) y adaptable a la acústica de pequeña señal mediante ecuaciones diferenciales acopladas de primer orden para la presión (P) y la velocidad de partícula (**v**):

* ∂P / ∂t = -ρ · cₐ² · (∇ · **v**)
* ∂**v** / ∂t = -(1 / ρ) · ∇P

* **Malla escalonada y *leap-frog*:** las variables se discretizan con diferencias centrales y se actualizan de forma alternada en el tiempo (desfasadas medio paso Δt) y en el espacio (desplazadas media celda). En 2D, los componentes de velocidad se ubican alineados con el gradiente/divergencia respecto a los nodos de presión, y en código se indexan como arreglos regulares (`Pr`, `Vx`, `Vy`) absorbiendo los desplazamientos de ±1/2.
* **Estabilidad y resolución:** se requiere suficiente resolución espacial respecto a la longitud de onda mínima (o frecuencia máxima útil) y cumplir la condición de estabilidad de Courant (Δt ≤ Δ / (c₀ · √d)) para evitar inestabilidad o dispersión numérica.
* **Medios y fronteras:** las propiedades del medio (ρ y velocidad relativa cᵣ) se asocian a los nodos de presión —promediando densidades adyacentes en las actualizaciones de velocidad— y en dominios abiertos se emplean condiciones de frontera absorbentes para reducir reflexiones artificiales.

<img width="937" height="183" alt="image" src="https://github.com/user-attachments/assets/2979fbb5-59d7-44b2-a0e4-52aa5ab8e504" />

<img width="924" height="791" alt="image" src="https://github.com/user-attachments/assets/0700437a-03f1-4d73-bd21-77196221df6b" />
#### Notas de implementación / instalación
*(Espacio reservado para notas sobre cómo abordar el FDTD en Julia para acústica)*
