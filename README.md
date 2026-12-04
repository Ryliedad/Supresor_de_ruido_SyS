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
Para la descarga e instalación hagase uso de la [Guia](https://docs.julialang.org/en/v1/manual/installation/) de instalación de julia.
Sin embargo para sistemas **Linux** basados en **Debian** aqui va una pequeña guia:

1. Verificamos la descarga de curl, debería venir por defecto en el sistema sin embargo no sobre verificar.
   ```bash
   sudo apt update && sudo apt install -y curl ca-certificates
   ```
   <img width="966" height="444" alt="image" src="https://github.com/user-attachments/assets/1dabc7eb-5361-411f-b1c8-008d5ab97edf" />

2. Descargamos el lenguaje por medio de su instalador **juliaup**
   ```bash
   curl -fsSL https://install.julialang.org | sh
   ```
   <img width="966" height="721" alt="image" src="https://github.com/user-attachments/assets/830bcd1e-52de-45a2-b2cc-f915884b86a5" />
   Le damos en procedemos con la instalacion y esto realizara el trabajo por si solo
<img width="966" height="151" alt="image" src="https://github.com/user-attachments/assets/a1973623-a5ee-4ea1-9731-512f4c77c547" />

3. Verificamos instalacion
  ```bash
   juliaup status
   julia --version
```
Esto debe retornar la versión
4. Para usar el entorno desde terminal basta con escribir 
    ```bash
    julia
      ```
      <img width="955" height="691" alt="image" src="https://github.com/user-attachments/assets/dea660ce-dc7a-4a9f-978f-fa6e861997d0" />
      Esto nos da acceso al entorno de programacion.
#### En Visual Studio Code
Para usar el lenguaje en VScode simplemente descargamos la extención, y creamos un archivo **.jl**
<img width="287" height="390" alt="image" src="https://github.com/user-attachments/assets/799175cc-ea44-4c2a-9c93-9f50a7a238d0" />


#### Pluto.jl

[Documentación](https://plutojl.org)

Entorno de cuadernos (notebooks) interactivos y reactivos para Julia: cuando cambia una variable o se mueve un control deslizante, las celdas dependientes se actualizan automáticamente.

##### Instalación
1. Ejecutamos julia en el **Bash**
<img width="756" height="289" alt="image" src="https://github.com/user-attachments/assets/45b81a24-fb8a-40e3-8a12-19fd06c21fe3" />
2. Instalamos pluto por medio del comando
    ```bash
    import Pkg; Pkg.add("Pluto")
      ```
3. Ejecutamos pluto
    ```bash
    import Pluto; Pluto.run()
      ```
    Esto crea una ventana en el navegador con la herramienta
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
