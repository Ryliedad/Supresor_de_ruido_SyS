# Filtros FIR adaptativos y algoritmo FxLMS

Apuntes de Señales y Sistemas aplicados al proyecto de cancelación activa de ruido (ANC).

## 1. ¿Qué es un filtro FIR?

Un filtro **FIR** (*Finite Impulse Response*, respuesta impulsional finita) es un sistema discreto cuya salida se calcula como una combinación lineal de la muestra actual de entrada y de un número finito de muestras anteriores:

$$
y[n]=\sum_{k=0}^{M-1} w_k x[n-k]
$$

Donde:

- $x[n]$: señal de entrada.
- $y[n]$: señal de salida.
- $w_k$: coeficientes o pesos del filtro.
- $M$: número de coeficientes, también llamado número de *taps*.

Un FIR se compone conceptualmente de:

1. **Línea de retardos:** conserva muestras anteriores de la entrada.
2. **Multiplicadores:** multiplican cada muestra retardada por su coeficiente.
3. **Sumador:** suma los productos para producir la salida.

La función de transferencia de un FIR es:

$$
H(z)=\sum_{k=0}^{M-1}w_k z^{-k}
$$

Al ser finita su respuesta impulsional, la salida depende de un número limitado de muestras pasadas. Modificando los coeficientes se modifica la respuesta del filtro. Un FIR puede aproximar distintas respuestas de filtrado, aunque una longitud finita no representa exactamente cualquier sistema o respuesta posible.

## 2. ¿Qué representa un coeficiente?

Cada coeficiente determina cuánto contribuye una muestra de la entrada a la salida. Por ejemplo, para tres coeficientes:

$$
y[n]=w_0x[n]+w_1x[n-1]+w_2x[n-2]
$$

- $w_0$ pondera la muestra actual.
- $w_1$ pondera la muestra anterior.
- $w_2$ pondera la muestra de hace dos instantes.

En un FIR de coeficientes fijos, estos valores se diseñan previamente. En un **FIR adaptativo**, los coeficientes se modifican durante la operación para conseguir un objetivo, por ejemplo, reducir una señal de error.

Los coeficientes son también las muestras de la respuesta impulsional del FIR. Por ello, su conjunto determina cómo responde el sistema ante diferentes frecuencias y retardos.

## 3. Número de coeficientes, memoria temporal y retardo

### 3.1. ¿Cómo se calcula el número de coeficientes?

El número de coeficientes depende de la respuesta que el filtro debe representar. En el dominio temporal, debe tener suficiente memoria para incluir la parte significativa de la respuesta impulsional, incluidos sus retardos y su duración.

Si se necesita representar una memoria temporal $T_{mem}$ y el periodo de muestreo es $T_s=1/f_s$, una primera estimación del número de coeficientes es:

$$
M\approx T_{mem}f_s=\frac{T_{mem}}{T_s}
$$

En la práctica se redondea al número entero de coeficientes necesario y se deja margen para la cola de la respuesta impulsional o para incertidumbres del modelo.

La memoria temporal aproximada cubierta por $M$ coeficientes es:

$$
T_{mem}\approx MT_s=\frac{M}{f_s}
$$

La separación exacta entre la muestra más reciente y la más antigua es $(M-1)T_s$.

El criterio depende de la aplicación:

- **Modelar un sistema físico:** duración de su respuesta impulsional significativa.
- **Diseñar un filtro selectivo en frecuencia:** ancho de la banda de transición y atenuación deseada. En general, una transición más estrecha requiere más coeficientes.
- **Cancelación activa de ruido:** retardos relativos entre el camino del ruido y el camino del antirruido, además de la duración de las trayectorias acústicas.

Por tanto, el número de coeficientes no se determina simplemente por la duración del archivo WAV ni por el hecho de que la señal sea compleja.

### 3.2. Relación entre coeficientes y retardo

Cada posición de la línea de retardos corresponde a una muestra separada por $T_s$. Por ello, aumentar el número de coeficientes permite representar respuestas que se extienden durante más tiempo y ubicar componentes de la respuesta en retardos mayores.

Un retardo puro de $D$ muestras se representa con un coeficiente en el índice $D$. Como los índices del FIR comienzan en cero, hacen falta al menos $D+1$ coeficientes. Si la respuesta impulsional continúa después del retardo principal, también deben incluirse los coeficientes que describen esa cola. Por eso, para dimensionar el filtro no basta con cubrir el retardo: hay que reservar memoria para la parte significativa de toda la respuesta que se desea representar.

En ANC también importa la **causalidad**: el controlador solo puede usar la información que el micrófono de referencia ya ha proporcionado. La señal de referencia debe llegar con suficiente anticipación para que el controlador genere el antirruido y este llegue al punto de cancelación a tiempo.

### 3.3. Ejemplo numérico del proyecto

En `caso_fxlms_1d.jl` se usan estos parámetros:

- Longitud del tubo: $L=3\ \text{m}$.
- Frecuencia máxima de la malla: $f_{max}=10\ \text{kHz}$.
- Celdas por longitud de onda: 20.
- Velocidad del sonido: aproximadamente $c=343\ \text{m/s}$.
- Número de Courant: $Sc=1$.

El tamaño de celda objetivo es:

$$
\Delta y_{obj}=\frac{c}{f_{max}\cdot20}
=\frac{343}{10\,000\cdot20}
=1.715\ \text{mm}
$$

El código ajusta el número de celdas para cubrir exactamente los 3 m:

$$
N=\left\lceil\frac{3}{\Delta y_{obj}}\right\rceil=1750
$$

Por tanto:

$$
\Delta y=\frac{3}{1750}=1.7143\ \text{mm}
$$

Con $Sc=1$, el paso temporal y la frecuencia de muestreo son:

$$
\Delta t=\frac{\Delta y}{c}\approx4.9979\ \mu s
$$

$$
f_s=\frac{1}{\Delta t}\approx200.08\ \text{kHz}
$$

En este escenario:

- Micrófono de referencia: $y_r=0.2\ \text{m}$.
- Micrófono de error: $y_e=2.0\ \text{m}$.
- Bocina: situada en el extremo $y=3.0\ \text{m}$.

El ruido incidente tarda aproximadamente:

$$
T_p=\frac{y_e-y_r}{c}
=\frac{2.0-0.2}{343}
\approx5.25\ \text{ms}
$$

El sonido de la bocina tarda aproximadamente:

$$
T_s^{(sec)}=\frac{3.0-y_e}{c}
=\frac{1.0}{343}
\approx2.92\ \text{ms}
$$

La diferencia es el retardo adicional que debe introducir el controlador:

$$
T_d=T_p-T_s^{(sec)}\approx2.33\ \text{ms}
$$

En muestras de la simulación:

$$
D\approx\frac{T_d}{\Delta t}
=\frac{2.33\times10^{-3}}{4.9979\times10^{-6}}
\approx467\ \text{muestras}
$$

El código reserva además un margen de aproximadamente $0.2\ \text{ms}$, equivalente a unas 40 muestras. El retardo estimado es de unas 467 muestras. Para cubrirlo, un retardo puro necesitaría al menos $467+1=468$ coeficientes. Si se reserva además un margen de unas 40 muestras para tolerar diferencias de discretización y representar una pequeña extensión de la respuesta, una estimación conservadora es:

$$
M_{nec}\approx 467+40+1=508\text{ coeficientes}
$$

La configuración utiliza 512 coeficientes:

$$
T_{mem}=512\Delta t\approx2.559\ \text{ms}
$$

Así, 512 coeficientes cubren el retardo requerido y el margen considerado, con unos cuatro coeficientes adicionales respecto a esta estimación de 508. Con 28 coeficientes, la memoria sería solo:

$$
T_{28}=28\Delta t\approx0.140\ \text{ms}
$$

Por eso 28 no alcanzan a representar el retardo de aproximadamente 2.33 ms, mientras que 512 sí lo cubren. Esta cuenta justifica que 512 sea una longitud suficiente para el retardo estimado en esta geometría; no demuestra que sea el valor óptimo para cualquier señal o configuración.

En el código, el cálculo se realiza a partir de la memoria en milisegundos:

```julia
numero_de_pesos = round(Int, memoria_de_pesos_ms * 1e-3 / Δt)
```

Y la comprobación del retardo ideal considera el índice de las celdas de los micrófonos y el retardo estimado de la trayectoria secundaria `s_estimada`.

## 4. ¿Cómo se calcula el grado del filtro?

En un FIR con $M$ coeficientes, el **grado** es:

$$
\boxed{N=M-1}
$$

El grado cuenta el máximo retardo expresado en potencias de $z^{-1}$, mientras que el número de coeficientes cuenta los valores de la línea de retardos.

Por ejemplo:

- 28 coeficientes $\rightarrow$ grado 27.
- 512 coeficientes $\rightarrow$ grado 511.

En el proyecto, el controlador tiene 512 pesos; por tanto, es un FIR de grado 511.

## 5. ¿Qué es el algoritmo LMS?

LMS significa *Least Mean Squares* (mínimos cuadrados medios). Es un algoritmo adaptativo que ajusta los coeficientes de un filtro para minimizar el error cuadrático medio entre una señal deseada y la salida del filtro.

Para un FIR adaptativo, definimos los vectores de coeficientes y de entrada como $\mathbf{w}[n]=[w_0[n],\ldots,w_{M-1}[n]]^T$ y $\mathbf{x}[n]=[x[n],\ldots,x[n-M+1]]^T$. Entonces:

$$
y[n]=\mathbf{w}^T[n]\mathbf{x}[n]
$$

Donde $\mathbf{w}$ es el vector de coeficientes y $\mathbf{x}$ contiene las muestras actuales y anteriores de la entrada.

Si la señal deseada es $d[n]$, el error es:

$$
e[n]=d[n]-y[n]
$$

La función de costo es:

$$
J(\mathbf{w})=E\{e^2[n]\}
$$

El objetivo es encontrar los coeficientes que minimizan esta función.

### 5.1. Gradiente estadístico y gradiente estocástico

El **gradiente** indica la dirección en la que una función aumenta más rápidamente. Para minimizar la función de costo se actualizan los coeficientes en la dirección contraria al gradiente.

En LMS se busca minimizar el error cuadrático medio esperado:

$$
J(\mathbf{w})=E\{e^2[n]\}
$$

El gradiente estadístico se calcula a partir de la esperanza matemática, es decir, del promedio sobre las realizaciones o muestras del proceso. Para la definición convencional $e[n]=d[n]-\mathbf{w}^T\mathbf{x}[n]$, y suponiendo que $d[n]$ y $\mathbf{x}[n]$ no dependen de los coeficientes, el gradiente de la función de costo es:

$$
\nabla_{\mathbf{w}}J=-2E\{e[n]\mathbf{x}[n]\}
$$

El gradiente indica cómo cambiarían, en promedio, el error cuadrático medio y sus coeficientes. En la práctica, la esperanza no suele conocerse exactamente. LMS la aproxima usando la muestra actual:

$$
\widehat{\nabla_{\mathbf{w}}J}[n]=-2e[n]\mathbf{x}[n]
$$

Por eso se considera un método de **gradiente estocástico** (*stochastic gradient descent*): actualiza los coeficientes muestra a muestra, usando una estimación instantánea del gradiente en lugar del gradiente promedio exacto. El factor 2 puede incorporarse al tamaño del paso.

Para esa definición convencional del error, la actualización LMS es:

$$
\boxed{\mathbf{w}[n+1]=\mathbf{w}[n]+\mu e[n]\mathbf{x}[n]}
$$

Donde $\mu$ es el tamaño del paso de adaptación.

- Un paso mayor puede acelerar la adaptación, pero también producir oscilaciones o inestabilidad.
- Un paso menor suele hacer la adaptación más lenta, aunque puede resultar más estable.

El LMS no genera por sí mismo una señal de aprendizaje separada: modifica los coeficientes del FIR. La salida del filtro se calcula con esos coeficientes y la señal de entrada.

## 6. ¿Qué es NLMS y por qué se utiliza?

NLMS significa *Normalized Least Mean Squares* (LMS normalizado). Es una variante que adapta el tamaño efectivo del paso según la energía de la entrada.

En LMS convencional, la magnitud de la actualización depende directamente de la amplitud de la señal de entrada. Si la energía de entrada cambia mucho, un mismo $\mu$ puede producir actualizaciones demasiado grandes o demasiado pequeñas.

NLMS normaliza la actualización mediante la energía del vector de entrada:

$$
\boxed{
\mathbf{w}[n+1]=\mathbf{w}[n]+
\frac{\mu}{\epsilon+\|\mathbf{x}[n]\|^2}
 e[n]\mathbf{x}[n]
}
$$

Donde:

- $\mu$: paso normalizado.
- $\|\mathbf{x}[n]\|^2$: energía de las muestras que participan en el cálculo.
- $\epsilon$: pequeña constante para evitar una división por cero o por un valor muy pequeño.

Se utiliza porque hace que la adaptación sea menos sensible a cambios en la amplitud de la entrada y facilita escoger un paso de adaptación. No garantiza por sí solo la convergencia: siguen importando el paso, la correlación de la señal, la longitud del filtro y la calidad del modelo.

En el proyecto, `identificar_trayectoria` utiliza NLMS para estimar las respuestas impulsionales acústicas. El código normaliza cada actualización por la suma de cuadrados de las muestras de entrada, más una regularización pequeña.

## 7. ¿Cómo se aplica FxLMS a la cancelación activa de ruido?

FxLMS significa *Filtered-x Least Mean Squares*. Es una adaptación de LMS para sistemas donde la señal que produce el filtro atraviesa una trayectoria física secundaria antes de llegar al punto donde se mide el error.

En ANC, el filtro adaptativo genera la señal que controla la bocina. El sonido de la bocina se propaga por el entorno antes de combinarse con el ruido original en el micrófono de error. Por tanto, el algoritmo debe considerar esa trayectoria secundaria.

### 7.1. Señales y trayectorias del sistema

- **Micrófono de referencia:** mide el ruido antes del punto donde se quiere cancelar.
- **Filtro adaptativo $W$:** calcula la señal de control a partir de la referencia.
- **Bocina:** emite la señal de control.
- **Trayectoria secundaria $S$:** propagación desde la bocina hasta el micrófono de error.
- **Micrófono de error:** mide la combinación del ruido original y el sonido generado por la bocina.

La referencia debe proporcionar información con suficiente anticipación respecto al ruido que llegará al micrófono de error. Esa anticipación, junto con los retardos del controlador y de la trayectoria secundaria, es la condición de causalidad del sistema.

### 7.2. ¿Por qué se filtra la referencia?

En el LMS de la sección 5, el filtro adaptativo produce la señal $y[n]$ y el error se mide **directamente** sobre ella. En ANC no ocurre así: entre el filtro y el micrófono de error están la bocina y el aire, es decir, la trayectoria secundaria $S$. Esta sección deduce, paso a paso, cómo cambia el gradiente por culpa de $S$, y de ahí sale la referencia filtrada $x'[n]$.

#### 7.2.1. Planteamiento (convención del proyecto)

- $x[n]$: referencia (la lectura del Mic ya sin la realimentación de la bocina).
- $w_i[n]$, con $i=0,\dots,L-1$: pesos del filtro adaptativo.
- $y[n]$: salida del filtro, que es la velocidad de la bocina:

$$
y[n]=\sum_{i=0}^{L-1}w_i[n]\,x[n-i]
$$

- $s_k$, con $k=1,\dots,M_s$: respuesta impulsional de la trayectoria secundaria (bocina $\rightarrow$ micrófono de error). Empieza en $k=1$ porque lo que la bocina emite en el paso $n$ se mide, como pronto, en el paso $n+1$.
- $d[n]$: ruido que llega al micrófono de error cuando la bocina está apagada.

En el motor del proyecto la presión de la bocina **se suma** a la del ruido, y $\hat{s}$ se identifica como la respuesta medida (positiva). Por eso el error es:

$$
e[n]=d[n]+\sum_{k=1}^{M_s}s_k\,y[n-k]
$$

> **Nota sobre la convención.** Muchos libros definen $e[n]=d[n]-(s*y)[n]$. La deducción es la misma; solo cambia el signo de la actualización final (más en esos libros, menos en este proyecto).

#### 7.2.2. Qué falla si se usa el LMS directamente

En un filtro FIR solo, $y[n]=\sum_i w_i x[n-i]$ y por eso $\partial y[n]/\partial w_i=x[n-i]$: el LMS actualiza con $x[n-i]$. Pero en ANC el peso $w_i$ no llega al error directamente. Sustituyendo $y$ en el error:

$$
e[n]=d[n]+\sum_{k=1}^{M_s}s_k\sum_{i=0}^{L-1}w_i[n-k]\,x[n-k-i]
$$

Se ve que $w_i$ afecta a $e[n]$ a través de $x[n-k-i]$, no de $x[n-i]$: primero pasa por el filtro y luego por $S$. Si se actualizara con $x[n-i]$, el algoritmo supondría que $S$ es un cable sin retardo ni cambio de fase, y calcularía una dirección de corrección equivocada.

#### 7.2.3. Deducción de la regla FxLMS

**Paso 1: error como doble suma.** Es la expresión anterior: $e[n]$ depende de los pesos en los instantes $n-1,\dots,n-M_s$.

**Paso 2: hipótesis de adaptación lenta.** Si los pesos cambian poco durante el tiempo que dura la memoria de $S$, entonces:

$$
w_i[n-k]\approx w_i[n]\qquad k=1,\dots,M_s
$$

y los pesos salen de la suma sobre $k$:

$$
e[n]\approx d[n]+\sum_{i=0}^{L-1}w_i[n]\left(\sum_{k=1}^{M_s}s_k\,x[n-i-k]\right)
$$

Esto equivale a intercambiar el orden del filtro y de la trayectoria. Para sistemas lineales e invariantes en el tiempo, la convolución es conmutativa:

$$
s*(w*x)=w*(s*x)
$$

**Paso 3: referencia filtrada.** Se define:

$$
x'[n]=\sum_{k=1}^{M_s}s_k\,x[n-k]=(s*x)[n]
$$

Como $S$ es invariante en el tiempo, la suma interior del paso 2 es esa misma señal desplazada $i$ muestras: $\sum_k s_k\,x[n-i-k]=x'[n-i]$. Entonces:

$$
e[n]\approx d[n]+\sum_{i=0}^{L-1}w_i[n]\,x'[n-i]
$$

Es la misma estructura del LMS de la sección 5, con $x'$ en el lugar de $x$.

**Paso 4: gradiente aproximado.** Bajo la hipótesis de adaptación lenta, $\partial e[n]/\partial w_i\approx x'[n-i]$. La función de costo es $J=E\{e^2[n]\}$ y, como en LMS, se aproxima con la muestra actual:

$$
\frac{\partial\,e^2[n]}{\partial w_i}=2\,e[n]\,x'[n-i]
\qquad\Rightarrow\qquad
\widehat{\nabla_{\mathbf{w}}J}[n]=2\,e[n]\,\mathbf{x}'[n]
$$

con $\mathbf{x}'[n]=[x'[n],\,x'[n-1],\,\dots,\,x'[n-L+1]]^T$.

**Paso 5: descenso por gradiente.** Se avanza en sentido contrario al gradiente, y el factor 2 se absorbe en el paso:

$$
\boxed{w_i[n+1]=w_i[n]-\mu\,e[n]\,x'[n-i]}
$$

**Paso 6: normalización.** Igual que en la sección 6, se divide el paso por la energía de lo que participa en la actualización, ahora la de $x'$:

$$
w_i[n+1]=w_i[n]-\frac{\mu_n}{\epsilon+\sum_{j=0}^{L-1}x'^2[n-j]}\;e[n]\,x'[n-i]
$$

**Paso 7: $S$ real y $S$ estimada.** La trayectoria real $s_k$ no se conoce, y por eso se usa la estimación $\hat{s}_k$ obtenida en la identificación, es decir, $x'[n]=(\hat{s}*x)[n]$. Esto es lo que ya implementa el controlador.

#### 7.2.4. Lo que significa en este proyecto: un retardo puro

En un tubo ideal 1D, la trayectoria secundaria puede aproximarse como un retardo dominante y una ganancia relacionada con la impedancia característica del aire, $Z_0=\rho c\approx415\ \text{Pa·s/m}$. Esta ganancia es una referencia física ideal; la amplitud exacta de la respuesta identificada también depende de cómo el motor impone la velocidad de la bocina y mide la presión:

$$
s_k\approx Z\,\delta[k-D],\qquad D\approx\frac{2.92\ \text{ms}}{\Delta t}\approx584\ \text{muestras}
$$

La posición y amplitud exactas del pico deben comprobarse en la respuesta identificada $\hat{s}$; no se deducen únicamente de la impedancia característica. Bajo la aproximación de retardo dominante:

$$
x'[n]=Z\,x[n-D]
$$

es decir, la actualización de $w_i$ usa la muestra de la referencia $x[n-D-i]$: justamente la que, tras pasar por el filtro, la bocina y el aire, influyó en el error de este instante. **Filtrar la referencia es, en este caso, alinear en el tiempo la información de la que depende el error.**

Si no se filtrara, la corrección usaría $x[n-i]$, desfasada $D$ muestras (2.92 ms). Para una componente de frecuencia $f$, ese desfase es $2\pi f D\Delta t$; por ejemplo, a 100 Hz:

$$
2\pi\cdot100\cdot2.92\times10^{-3}\approx1.83\ \text{rad}\approx105^\circ
$$

Un error de fase grande puede hacer que la dirección estimada del gradiente deje de ser una dirección de descenso y comprometer la convergencia. El umbral de $90^\circ$ es una referencia de ciertos análisis simplificados de banda estrecha; no es una garantía universal de divergencia para cualquier señal, filtro o trayectoria.

#### 7.2.5. Condiciones de validez y límites

1. **Adaptación lenta (paso 2).** La deducción supone que los pesos varían poco durante la memoria de $S$ (unos 3 ms en este proyecto). En la práctica, FxLMS resulta estable incluso cuando esa condición se cumple solo aproximadamente (Håkansson, *The Filtered-x LMS Algorithm*), pero cuanto menor es $\mu$, mejor se cumple.
2. **$\hat{s}$ debe aproximar adecuadamente a $s$.** El modelo secundario debe representar correctamente, sobre todo, la fase de la trayectoria real en la banda de frecuencias que se desea cancelar. En análisis de banda estrecha se utiliza a menudo una discrepancia de fase inferior a $90^\circ$ como condición orientativa de convergencia; no es una garantía universal para señales de banda ancha ni para cualquier configuración. La calidad de $\hat{s}$ debe evaluarse con el residuo de identificación y, especialmente, con la diferencia de fase en la banda de interés. Un residuo pequeño es favorable, pero por sí solo no demuestra que el error de fase sea despreciable.
3. **El paso de adaptación debe elegirse considerando la trayectoria secundaria.** La estabilidad de FxLMS depende del paso de adaptación, la potencia y correlación de la referencia filtrada, la longitud del controlador y la respuesta de $S$. No existe un único límite numérico válido para cualquier señal y geometría: las cotas teóricas dependen de las hipótesis del análisis, por ejemplo, referencia blanca, estacionariedad y modelo exacto de la trayectoria. En este proyecto se utiliza $\mu_n=0.003$ como valor de configuración y su conveniencia debe evaluarse mediante pruebas de convergencia y error residual. **No debe interpretarse como un valor universal ni como una garantía matemática de estabilidad.**

#### 7.2.6. Comprobación numérica

Se comparó FxLMS con un LMS que actualiza con $x[n-i]$ (sin filtrar), en el mismo escenario: ruido de 60 tonos entre 50 y 1000 Hz, Err Mic en 2.0 m, 256 pesos, 0.8 s de simulación, mismos $\hat{s}$ y $\hat{h}$:

| $\mu_n$ | FxLMS (referencia filtrada) | LMS sin filtrar |
|---|---|---|
| 0.03 | $-39.9\ \text{dB}$ | diverge |
| 0.003 | $-31.1\ \text{dB}$ | diverge |
| 0.0003 | $-6.2\ \text{dB}$ (muy lenta, aún no converge) | diverge |

(Atenuación de la presión eficaz en el Err Mic entre 0.7 y 0.8 s, respecto a no controlar.) El LMS sin filtrar diverge con los tres pasos, mientras que FxLMS converge o, con el paso más pequeño, simplemente es lento. Para reproducirlo, basta cambiar en el paso 3 del controlador `historia_filtrada` por `historia_referencia`.

### 7.3. Secuencia de operación en el proyecto

El programa implementa las siguientes etapas:

**1. Identificación de las trayectorias.** Con el ruido incidente apagado, la bocina emite ruido blanco. El algoritmo NLMS estima:

- $\hat{s}$: trayectoria bocina $\rightarrow$ micrófono de error.
- $\hat{h}$: trayectoria bocina $\rightarrow$ micrófono de referencia, utilizada para estimar y retirar la realimentación acústica en la referencia.

**2. Medición de referencia y error.** En cada paso de simulación se leen el micrófono de referencia y el micrófono de error.

**3. Neutralización de la realimentación.** Si la bocina también llega al micrófono de referencia, se estima esa contribución usando $\hat{h}$ y las emisiones anteriores de la bocina. Se resta para obtener una referencia menos contaminada:

$$
x[n]=Mic[n]-\hat{h}*y[n]
$$

**4. Filtrado de la referencia.** Se filtra $x[n]$ con la trayectoria secundaria estimada:

$$
x'[n]=\hat{s}*x[n]
$$

**5. Actualización de los pesos.** Se utiliza el error medido y la referencia filtrada para adaptar el FIR. En la implementación normalizada:

$$
\boxed{
 w_i\leftarrow w_i-
 \frac{\mu_n e[n]x'[n-i]}
 {\epsilon+\sum_j x'^2[n-j]}
}
$$

El signo negativo corresponde a la convención de signos del motor del proyecto: la presión de la bocina se suma a la presión existente y el error se define con esa convención.

**6. Generación de la señal de control.** El FIR calcula la salida usando la referencia sin filtrar:

$$
y[n]=\sum_{i=0}^{M-1}w_i x[n-i]
$$

En la simulación, $y[n]$ representa la velocidad impuesta a la bocina, en m/s.

**7. Propagación y repetición.** El motor acústico FDTD propaga la señal de la bocina junto con el ruido original. Los micrófonos vuelven a medir y el proceso se repite en cada paso temporal.

### 7.4. ¿Qué se adapta y qué permanece fijo?

En la configuración del proyecto:

- $\hat{s}$ y $\hat{h}$ se identifican antes de la fase de cancelación y permanecen fijos durante ella.
- Los 512 pesos del controlador $W$ empiezan en cero y se actualizan continuamente mediante FxLMS.
- El paso normalizado configurado es $\mu_n=0.003$.

La señal de salida no es una señal de cancelación calculada directamente a partir del error; es la salida del FIR aplicada a la referencia. El error se usa para modificar los pesos y mejorar las siguientes salidas.

## 8. Resumen

| Concepto | Función |
|---|---|
| FIR | Combina muestras actuales y pasadas mediante coeficientes. |
| Coeficiente | Pondera la contribución de una muestra retardada. |
| Número de coeficientes | Determina la memoria temporal y la capacidad de representar la respuesta. |
| Grado | Número de coeficientes menos uno. |
| LMS | Ajusta los coeficientes mediante una estimación muestra a muestra del gradiente del error cuadrático medio. |
| NLMS | Normaliza el paso de adaptación con la energía de la entrada. |
| FxLMS | Utiliza la referencia filtrada por la trayectoria secundaria estimada para adaptar el controlador ANC. |

**Idea central:** el proyecto identifica primero cómo se propaga el sonido desde la bocina hasta los micrófonos. Luego utiliza esa información en un FIR adaptativo FxLMS, que modifica sus pesos para generar una señal de control que reduzca el error acústico.

---

## Archivos del proyecto relacionados

- `caso_fxlms_1d.jl`: configura el escenario, calcula las longitudes de los filtros, identifica las trayectorias y ejecuta las simulaciones.
- `fxlms_1d.jl`: implementa la identificación NLMS y el controlador FxLMS normalizado.
- `fdtd_1d.jl`: simula la propagación acústica y conecta las lecturas de los micrófonos con la salida del controlador.
- `ruido_wav_1d.jl`: prepara el audio WAV que se utiliza como ruido incidente.
