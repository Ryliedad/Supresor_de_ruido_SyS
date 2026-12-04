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
*(Espacio reservado para el tutorial de instalación de JuliaLang)*

#### Pluto.jl

[Documentación](https://plutojl.org)

Entorno de cuadernos (notebooks) interactivos y reactivos para Julia: cuando cambia una variable o se mueve un control deslizante, las celdas dependientes se actualizan automáticamente.

##### Instalación
*(Espacio reservado para el tutorial de instalación de Pluto.jl)*

#### Plots.jl

[Documentación](https://docs.juliaplots.org)

Librería de visualización con una interfaz unificada para crear gráficas de señales, espectros, diagramas de Bode y mapas de calor, y para generar animaciones.

##### Instalación
*(Espacio reservado para el tutorial de instalación de Plots.jl)*

#### Symbolics.jl

[Documentación](https://docs.sciml.ai/Symbolics/stable/)

Librería de álgebra simbólica: permite escribir, derivar y simplificar ecuaciones de forma natural, como en el papel.

##### Instalación
*(Espacio reservado para el tutorial de instalación de Symbolics.jl)*

#### DSP.jl

[Documentación](https://docs.juliadsp.org/stable/contents/)

Herramientas de procesamiento digital de señales: diseño y aplicación de filtros, convolución, ventanas y análisis espectral.

##### Instalación
*(Espacio reservado para el tutorial de instalación de DSP.jl)*

#### ControlSystems.jl

[Documentación](https://juliacontrol.github.io/ControlSystems.jl/stable/)

Análisis y diseño de sistemas de control: funciones de transferencia, controladores PID (proporcional-integral-derivativo), diagramas de Bode y de Nyquist, y márgenes de estabilidad.

##### Instalación
*(Espacio reservado para el tutorial de instalación de ControlSystems.jl)*

#### FFTW.jl

[Documentación](https://juliamath.github.io/FFTW.jl/stable/)

Interfaz a la librería FFTW para calcular la transformada rápida de Fourier (FFT), usada para obtener el espectro en frecuencia de las señales.

##### Instalación
*(Espacio reservado para el tutorial de instalación de FFTW.jl)*

#### WAV.jl

[Repositorio y documentación](https://github.com/dancasimiro/WAV.jl)

Lectura y escritura de archivos de audio en formato WAV, para cargar ruido real y guardar los resultados de la simulación.

##### Instalación
*(Espacio reservado para el tutorial de instalación de WAV.jl)*

### FDTD

Herramienta de simulación numérica en el dominio del tiempo (*Finite-Difference Time-Domain*), originalmente popularizada en electromagnetismo (esquema escalonado de Yee), pero adaptable a la propagación de ondas acústicas mediante ecuaciones diferenciales de primer orden (presión y velocidad de partícula) o la ecuación de onda.
<img width="937" height="183" alt="image" src="https://github.com/user-attachments/assets/2979fbb5-59d7-44b2-a0e4-52aa5ab8e504" />

#### Notas de implementación / instalación
*(Espacio reservado para notas sobre cómo abordar el FDTD en Julia para acústica)*
