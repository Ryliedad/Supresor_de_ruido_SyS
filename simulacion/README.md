# Simulación FDTD 1D de un supresor de ruido

Simulación en Julia de un tubo de 3 m con una fuente de ruido en un extremo y una bocina en el otro. Sirve para ver cómo se propaga el ruido, cómo responde el tubo a lo que emite la bocina y cuánto se logra atenuar en un punto.

| Archivo | Para qué sirve |
|---|---|
| `fdtd_1d.jl` | El motor: la simulación completa y la función que dibuja las gráficas |
| `validacion_1d.jl` | 16 pruebas que comprueban que el motor reproduce la teoría |
| `casos_de_prueba_1d.jl` | Tres casos de ejemplo (sin control, control ideal, función propia) con sus gráficas |

---

## 1. Cómo funciona la simulación

### 1.1 Qué se simula

Un tubo de longitud L (3 m por defecto) a lo largo del eje y. Solo importa la posición y, porque el ruido llega como onda plana, uniforme en el ancho del tubo.

```
 y = L   ┌──────────────┐  Bocina: pared (absorbente o rígida) que además emite
         │              │
         │   Err Mic    │  micrófono de error
         │              │
         │     Mic      │  micrófono de referencia
 y = 0   └──────────────┘  Frontera: entra el ruido y se absorbe lo que le llegue
```

- **Frontera (y = 0):** inyecta el ruido como onda plana que viaja hacia +y. Lo que llegue a ella viajando hacia −y (por ejemplo, el sonido de la bocina) se absorbe sin reflejarse.
- **Bocina (y = L):** es la pared superior. Puede ser absorbente (por defecto) o rígida. Emite una velocidad que usted define; esa velocidad produce una onda de presión que viaja hacia −y.
- **Convención de signos:** la velocidad y la intensidad son positivas hacia +y, es decir, de la Frontera hacia la bocina. El ruido viaja en ese sentido; lo que emite la bocina, en el contrario.
- **Medio:** aire, con velocidad del sonido c = 343 m/s, densidad ρ = 1,21 kg/m³ e impedancia característica Z = ρc ≈ 415 Pa·s/m.

**Límite del modelo en 1D:** la bocina cubre todo el ancho del tubo. Por encima de unos 343 Hz, una bocina más angosta que un tubo real excitaría modos transversales que este modelo no puede representar; los resultados a esas frecuencias corresponden a un tubo ideal de onda plana.

### 1.2 Las ecuaciones

Son las ecuaciones acústicas del capítulo 12 de los apuntes, solo en la dirección y:

```
dP/dt = −ρ c² · dv/dy        (la presión cambia donde la velocidad no es uniforme)
dv/dt = −(1/ρ) · dP/dy       (la velocidad cambia donde la presión no es uniforme)
```

P es la presión (Pa) y v es la velocidad de las partículas de aire (m/s).

### 1.3 La malla

El tubo se divide en N celdas de tamaño δ. La presión se guarda en el centro de cada celda y la velocidad en las caras entre celdas, de modo que los dos extremos del tubo caen exactamente sobre caras:

```
 cara 0     celda 1     cara 1     celda 2   ...   celda N     cara N
  y=0       y=δ/2        y=δ       y=3δ/2          y=L-δ/2     y=L
 V[1]       P[1]        V[2]       P[2]            P[N]        V[N+1]
```

- El tamaño de celda sale de la frecuencia máxima que se quiere representar: `δ = c / (frecuencia_maxima × celdas_por_longitud_de_onda)`. Se ajusta un poco para que la longitud del tubo sea un número entero de celdas.
- El paso de tiempo es `Δt = Sc · δ / c`, donde Sc es el número de Courant. Se usa Sc = 1: la onda avanza exactamente una celda por paso y no hay error de propagación.
- Ejemplo: con 2 kHz y 20 celdas por longitud de onda hay 350 celdas, δ = 8,57 mm y Δt = 25 µs. La onda tarda L/c = 8,75 ms en cruzar el tubo.

### 1.4 Qué pasa en cada paso de tiempo

`simular` repite este ciclo hasta completar la duración:

1. **Lee** la presión de las celdas donde están los micrófonos.
2. **Pregunta** a la función `parlante` qué velocidad emite la bocina en este instante.
3. **Actualiza las velocidades** de todas las caras con `dv/dt = −(1/ρ) dP/dy`, aplicando las condiciones de frontera (ruido entrando por la Frontera, pared y bocina arriba).
4. **Actualiza las presiones** de todas las celdas con `dP/dt = −ρ c² dv/dy`.
5. **Acumula** el producto presión × velocidad para promediar la intensidad.

### 1.5 Cómo se mide

- **Micrófono:** la presión de la celda más cercana a la posición pedida. Un micrófono es solo una columna de la salida; no altera el tubo.
- **Intensidad:** I = P·v, en W/m². Se promedia en el tiempo sobre una ventana que usted elige. Es positiva si la energía fluye hacia la bocina.
- **Niveles en decibeles:**
  - nivel de presión sonora: `20·log10(presión_eficaz / 20 µPa)`; un ruido de 0,2 Pa eficaces son 80 dB.
  - nivel de intensidad: `10·log10(|I| / 10⁻¹² W/m²)`, con un piso de −20 dB para que el logaritmo no se vaya a −∞ cuando la intensidad es casi cero.

---

## 2. Variables de entrada e información de salida

### 2.1 Entradas

**La malla**, con `crear_malla(...)`:

| Variable | Por defecto | Qué decide |
|---|---|---|
| `longitud` | 3,0 m | Largo del tubo. La Frontera está en y = 0 y la bocina en y = longitud |
| `frecuencia_maxima` | 10 000 Hz | La frecuencia más alta que se quiere representar bien |
| `celdas_por_longitud_de_onda` | 10 | Resolución; junto con la frecuencia máxima fija el tamaño de celda |
| `numero_de_courant` | 1,0 | Paso de tiempo; en 1D conviene dejarlo en 1,0 |

**La simulación**, con `simular(malla; ...)`:

| Variable | Por defecto | Qué decide |
|---|---|---|
| `ruido` | obligatoria | Función `t -> presión en Pa`: la onda plana que entra por la Frontera |
| `parlante` | `t -> 0.0` | Función `t -> velocidad en m/s` que emite la bocina. Apagada por defecto |
| `posiciones_microfonos` | `[0.2, 1.5]` | Posiciones y (m) medidas desde la Frontera |
| `duracion` | obligatoria | Tiempo simulado, en segundos |
| `frontera_superior` | `:absorbente` | Pared de la bocina: `:absorbente` o `:rigida` |
| `ventana_intensidad` | `(0.0, duracion)` | Intervalo `(t_inicial, t_final)` sobre el que se promedia la intensidad |
| `guardar_cada` | 0 | Si es mayor que 0, guarda la presión de todas las celdas cada ese número de pasos. Las gráficas necesitan `guardar_cada = 1` |

Las distancias Do (bocina a Err Mic) y Dm (bocina a Mic) no son variables aparte: salen de las posiciones de los micrófonos (`Do = longitud − y del Err Mic`).

**Funciones para construir el ruido** (las dos devuelven una función del tiempo):

| Función | Qué produce |
|---|---|
| `ruido_de_tonos(frecuencias; presion_eficaz, duracion_rampa)` | Suma de tonos con la presión eficaz total indicada y una entrada suave (0,02 s por defecto) |
| `pulso_gaussiano(; t0, ancho, amplitud)` | Un pulso centrado en `t0`, con desviación `ancho` |

**Condiciones sobre las entradas:**

- Tiempos en segundos, posiciones en metros, presiones en pascales, velocidades en m/s.
- Las funciones de `ruido` y `parlante` deben valer cero antes de `t = 0` (el motor lo fuerza).
- La frecuencia máxima debe cubrir el contenido del ruido; un tono por encima de ella no se representa bien.
- Mida después de que la onda cruce el tubo (8,75 ms) y de que termine la entrada suave del ruido (20 ms).
- Para promediar tonos, use una ventana con un número entero de períodos de cada tono.

### 2.2 Salidas

`simular` devuelve un conjunto de campos con nombre (`resultado.señales`, `resultado.tiempo`, ...):

| Campo | Contenido | Unidad |
|---|---|---|
| `tiempo` | Instante de cada paso | s |
| `señales` | Matriz: una fila por paso y una columna por micrófono, en el orden de `posiciones_microfonos` | Pa |
| `posiciones_reales_microfonos` | Posición real usada (centro de la celda más cercana) | m |
| `celdas_microfonos` | Índice de la celda de cada micrófono | – |
| `y_celdas` | Posición del centro de cada celda | m |
| `intensidad_media` | Intensidad promedio de cada celda en la ventana. Positiva hacia la bocina | W/m² |
| `instantaneas` | Presión de todas las celdas en cada paso guardado (vacío si `guardar_cada = 0`) | Pa |
| `tiempo_instantaneas` | Instante de cada instantánea | s |
| `velocidad_bocina` | Velocidad que emitió la bocina en cada paso | m/s |
| `malla` | La malla usada | – |

**No use la celda 1** (`y_celdas[1]`) para medir: guarda solo el campo disperso por la forma en que entra el ruido. Las gráficas ya la omiten.

---

## 3. Cómo plantear un caso con su parlante y graficarlo

### 3.1 La función del parlante

El parlante es una función de Julia que recibe un instante `t` (en segundos) y devuelve un número: la **velocidad, en m/s, con la que la bocina empuja el aire hacia el tubo** en ese instante.

```julia
parlante = t -> (expresión que usa t)
```

En cada paso de tiempo, `simular` calcula el instante `t` del paso y llama a esa función; el valor que devuelve se usa como velocidad del aire en la bocina. La función no sabe nada de los micrófonos: solo depende de `t`.

**Qué hace ese número en el tubo:**

- Una velocidad `u` produce una onda de presión `P = ρ·c·u = 415·u` que viaja hacia la Frontera.
- Si `u` es positiva la presión sube; si es negativa, baja.
- Para producir 1 Pa hace falta una velocidad de solo 2,4 mm/s.

**La regla práctica:** si quiere que la bocina genere una onda de presión `p(t)`, la función es `t -> p(t) / Z`, con `Z = IMPEDANCIA_CARACTERISTICA`.

**Reglas para escribirla:**

1. Devuelve m/s, no pascales; falta de dividir entre `Z` hace que emita 415 veces más fuerte.
2. Debe empezar suave (por ejemplo, multiplicada por `rampa_suave(t, 0.02)`); un arranque brusco genera frecuencias altas que la malla no representa.
3. Su contenido debe quedar por debajo de la frecuencia máxima de la malla.
4. Solo puede depender de `t`. Si necesita que dependa de lo que miden los micrófonos, no es un parlante sino un controlador: se usa `simular_con_controlador`, que está en el mismo archivo.

**Ejemplos:**

| Qué se quiere | La función |
|---|---|
| Bocina apagada | `t -> 0.0` |
| Tono de 200 Hz con 0,1 Pa de amplitud | `t -> rampa_suave(t, 0.02) * (0.1 / Z) * sin(2π * 200.0 * t)` |
| Dos tonos sumados | `t -> (0.5 / Z) * (sin(2π * 100.0 * t) + sin(2π * 300.0 * t))` |
| Ruido invertido y retardado (control ideal) | `t -> -ruido(t - retardo) / Z` |

En el control ideal, `ruido(t - retardo)` es el ruido atrasado en el tiempo y el signo menos lo invierte. El retardo es

```julia
retardo = (2 * y_err - longitud) / c
```

y debe salir positivo: la bocina solo puede emitir algo que ya ocurrió. Esa función usa el ruido en la Frontera (referencia perfecta); con un micrófono de referencia real en `y_mic`, el Err Mic debe estar en `y ≥ (longitud + y_mic) / 2` (con el Mic en 0,2 m, a partir de 1,6 m).

### 3.2 Un caso completo, paso a paso

```julia
include("fdtd_1d.jl")                       # carga el motor y las gráficas
Z = IMPEDANCIA_CARACTERISTICA               # impedancia del aire, para convertir presión en velocidad

# 1. La malla
malla = crear_malla(frecuencia_maxima = 2000.0, celdas_por_longitud_de_onda = 20.0)

# 2. El ruido: tonos de 100, 250 y 700 Hz con 0,2 Pa eficaces (80 dB)
ruido = ruido_de_tonos([100.0, 250.0, 700.0]; presion_eficaz = 0.2)

# 3. El parlante: un tono de 200 Hz con 0,1 Pa de amplitud
parlante = t -> rampa_suave(t, 0.02) * (0.1 / Z) * sin(2π * 200.0 * t)

# 4. La simulación
ventana = (0.08, 0.14)                      # tramo en que se mide (6 períodos de 100 Hz)
resultado = simular(malla; ruido = ruido, parlante = parlante,
                    posiciones_microfonos = [0.2, 2.0],     # Mic y Err Mic
                    duracion = 0.14,
                    ventana_intensidad = ventana,
                    guardar_cada = 1)       # necesario para las gráficas

# 5. Una medida: presión eficaz en el Err Mic durante la ventana
indices = findall(t -> ventana[1] <= t <= ventana[2], resultado.tiempo)
valor_eficaz(resultado.señales[indices, 2])

# 6. La gráfica
graficar_caso("Mi caso", resultado; ventana_medida = ventana,
              ruta = "graficas/mi_caso.png")
```

El orden de los dos micrófonos importa: el **primero** es el Mic (referencia) y el **segundo** el Err Mic (error); las gráficas lo suponen así.

### 3.3 La función de gráficas: `graficar_caso`

```julia
graficar_caso(titulo, resultado; ventana_medida, ventana_visible, limite_de_color, ruta, mostrar)
```

| Opción | Qué hace |
|---|---|
| `titulo` | Título de la figura |
| `resultado` | Lo que devolvió `simular`; debe tener `guardar_cada = 1` y dos micrófonos |
| `ventana_medida` | Obligatoria: la misma ventana de la simulación; se usa en el perfil de presión |
| `ventana_visible` | Tramo que se dibuja en los paneles de tiempo. Por defecto, los últimos 20 ms |
| `limite_de_color` | Escala de color del mapa de presión, en Pa. Use el mismo valor en varios casos para compararlos. Por defecto, el máximo del propio caso |
| `ruta` | Si se da, guarda la figura en ese archivo PNG (crea la carpeta si no existe) |
| `mostrar` | Si es `true`, abre la figura en pantalla |

La figura tiene cinco paneles:

| Panel | Qué muestra | Unidad |
|---|---|---|
| 1 | Presión en el espacio (vertical) y el tiempo (horizontal). Las líneas punteadas son los micrófonos. La barra de color da la escala | Pa |
| 2 | Presión en cada micrófono a lo largo del tiempo | Pa |
| 3 | Intensidad media con signo a lo largo del tubo (positiva = hacia la bocina) | µW/m² |
| 4 | Nivel de intensidad a lo largo del tubo (piso en −20 dB) | dB, referencia 10⁻¹² W/m² |
| 5 | Nivel de presión sonora a lo largo del tubo (piso en −20 dB) | dB, referencia 20 µPa |

### 3.4 Dónde poner su propia función en `casos_de_prueba_1d.jl`

El archivo ya corre tres casos. Los parámetros del escenario (frecuencias, posiciones, duración, ventana) están juntos al inicio. El caso 3 es el lugar para su función:

```julia
# Caso 3: función propia. Un tono de 200 Hz de 0,1 Pa de amplitud con entrada suave de 20 ms
parlante_propio = t -> rampa_suave(t, 0.02) * (0.1 / Z) * sin(2π * 200.0 * t)
```

Cambie esa expresión y vuelva a correr el archivo; el resumen y la figura del caso 3 se actualizan solos.

---

## 4. Cómo correr los archivos desde la terminal

### 4.1 Requisitos (una sola vez)

Necesita Julia instalado y la librería de gráficas Plots:

```bash
julia -e 'using Pkg; Pkg.add("Plots")'
```

Desmenuzado:

| Parte | Qué hace |
|---|---|
| `julia` | Programa que ejecuta el código |
| `-e '...'` | Ejecuta la instrucción que va entre comillas y termina |
| `using Pkg` | Carga el administrador de paquetes de Julia |
| `Pkg.add("Plots")` | Descarga e instala Plots |

La primera vez tarda varios minutos porque compila la librería. No hay que repetirlo.

### 4.2 Entrar a la carpeta

Los tres archivos deben estar en la **misma carpeta**. Entre a ella desde la terminal:

```bash
cd ~/Documentos/UNAL/Materias/Señales2/Proyecto/Git/Supresor_de_ruido_SyS/simulacion
ls
```

| Parte | Qué hace |
|---|---|
| `cd ruta` | Cambia la terminal a esa carpeta |
| `~` | Atajo para su carpeta personal |
| `ls` | Lista los archivos; deben aparecer `fdtd_1d.jl`, `validacion_1d.jl` y `casos_de_prueba_1d.jl` |

### 4.3 Correr la validación

```bash
julia validacion_1d.jl
```

| Parte | Qué hace |
|---|---|
| `julia` | Abre Julia |
| `validacion_1d.jl` | Archivo que se ejecuta; al terminar, Julia se cierra solo |

Imprime cada prueba con `[OK]` o `[FALLA]` y sus números. Al final debe aparecer:

```
Resumen: 16 de 16 verificaciones correctas.
```

Si alguna dice `[FALLA]`, copie esa línea para revisarla.

### 4.4 Correr los casos de prueba

```bash
julia casos_de_prueba_1d.jl
```

Hace tres cosas, en este orden:

1. Simula los tres casos.
2. Imprime un resumen de cada uno: presión en el Mic y el Err Mic (en dB y respecto al caso sin control) e intensidad en el Err Mic.
3. Guarda tres figuras en la carpeta `graficas`, que se crea sola junto al archivo:
   - `caso_1_sin_control.png`
   - `caso_2_control_ideal.png`
   - `caso_3_funcion_propia.png`

### 4.5 Correr los dos seguidos

```bash
julia validacion_1d.jl && julia casos_de_prueba_1d.jl
```

El `&&` significa "si el primer comando terminó bien, ejecuta el segundo". Si la validación falla, los casos no se ejecutan.

### 4.6 Ver las figuras

```bash
xdg-open graficas/caso_1_sin_control.png
```

`xdg-open` abre el archivo con el visor de imágenes de Linux. También puede abrirlas desde el explorador de VS Code.

### 4.7 Alternativa: el entorno interactivo de Julia

```bash
julia
```

Aparece el indicador `julia>`. Desde ahí:

```julia
julia> include("casos_de_prueba_1d.jl")    # corre el archivo y abre las figuras en ventanas
julia> casos.ideal.señales                 # los resultados quedan guardados para explorarlos
julia> exit()                              # sale de Julia
```

| Diferencia | Terminal (`julia archivo.jl`) | Entorno interactivo (`julia>`) |
|---|---|---|
| Figuras | Solo las guarda | Las guarda y las abre en ventanas |
| Resultados | Se pierden al terminar | Quedan en variables (`casos`) |
| Velocidad | Compila todo cada vez | Tras el primer `include`, es más rápido |

### 4.8 Problemas frecuentes

| Síntoma | Causa y solución |
|---|---|
| `Package Plots not found` | Falta instalar Plots: ejecute el comando de la sección 4.1 |
| `could not open file fdtd_1d.jl` | Los archivos no están en la misma carpeta, o el comando se ejecutó en otra carpeta |
| Aparece `Could not create decoration from factory!` | Es un aviso de la parte gráfica sobre las ventanas; las figuras se guardan igual |
| Los archivos `.png` no aparecen | Revise la línea final `Figuras guardadas en: ...`: indica la carpeta exacta |
