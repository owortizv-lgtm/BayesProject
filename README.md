# Restauración bayesiana de imágenes

Caso de estudio de Estadística Bayesiana (Universidad Nacional de Colombia, semestre 2026-II, prof. Juan Camilo Sosa Martínez).
Se recupera una imagen limpia a partir de una versión contaminada con ruido, usando modelos que aprovechan la semejanza entre píxeles vecinos y algoritmos MCMC implementados solo en R (barridos de Gibbs vectorizados).

![R](https://img.shields.io/badge/R-4.6-276DC3?logo=r&logoColor=white)
![Estado](https://img.shields.io/badge/estado-final-brightgreen)

## Informe

<a href="https://raw.githubusercontent.com/owortizv-lgtm/BayesProject/main/informe/bayes%20-%20caso%20de%20estudio%20-%20melissa%20chaves%20-%20owen%20ortiz.pdf">
  <img src="figuras/informe_portada.png" width="300" alt="Portada del informe (clic para abrir el PDF)">
</a>

[![Informe PDF](https://img.shields.io/badge/Informe-PDF-red?logo=adobeacrobatreader&logoColor=white)](https://raw.githubusercontent.com/owortizv-lgtm/BayesProject/main/informe/bayes%20-%20caso%20de%20estudio%20-%20melissa%20chaves%20-%20owen%20ortiz.pdf)

Haz clic en la portada o en el botón para abrir el informe completo, de 77 páginas.

## Integrantes

- **Melissa Chaves Beltrán**, estudiante de Estadística, Universidad Nacional de Colombia.
- **Owen Deybis Ortiz Velasquez**, estudiante de Estadística, Universidad Nacional de Colombia.

## Contenido

- [Modelos](#modelos)
- [Resultados](#resultados)
- [Conclusiones](#conclusiones)
- [Qué contiene cada script](#qué-contiene-cada-script)
- [Orden de ejecución](#orden-de-ejecución)
- [Reproducibilidad](#reproducibilidad)
- [Librería `restaurabayes`](#librería-restaurabayes)
- [Requisitos](#requisitos)
- [Estructura del repositorio](#estructura-del-repositorio)

## Modelos

Se trabaja con tres imágenes de 128 × 128 píxeles (P = 16 384), cada una con un formato distinto. Las tres se contaminan con un mecanismo de ruido conocido en tres niveles, ρ0 o σ0 ∈ {0.05, 0.10, 0.20}, y se restauran con 3 cadenas MCMC por escenario. En los tres modelos la previa es un campo aleatorio de Markov sobre el grafo de 4 vecinos, con L = D − A la Laplaciana del grafo. Por eso cada píxel depende solo de su observación y de sus vecinos, y los píxeles de un mismo color de un tablero de ajedrez se actualizan todos a la vez.

| Imagen | Ruido | Modelo | Algoritmo |
|:--|:--|:--|:--|
| Binaria (`horse`) | Cada píxel cambia de estado con probabilidad ρ0 | Ising: p(x \| β) ∝ exp{β Σ xᵢxⱼ} | Gibbs por tablero de ajedrez + algoritmo de intercambio aproximado para β (K = 300 barridos) |
| Escala de grises (`camera`) | Gaussiano aditivo, N(0, σ0²) | GMRF, Q = τI + λL | Gibbs + Metropolis-Hastings para (τ, λ), con Cholesky disperso para log \|Q\| |
| RGB (`astronaut`) | Gaussiano trivariado, N₃(0, σ0² I₃) | GMRF multivariado, Q = (I + λL) ⊗ Ω | Gibbs + Metropolis-Hastings para λ + movimiento de escala conjunto (λ, Ω) |

**Previas** (declaradas antes de ver los datos y poco informativas; la Gamma con forma y tasa):

| Modelo | Parámetros | Previas | Iteraciones por cadena (calentamiento) |
|:--|:--|:--|:--|
| Ising | x, β, ρ | β ~ G(2, 2); ρ ~ Beta(1, 1) truncada en (0, ½) | 12 000 (2 000) |
| GMRF grises | x, σ², μ, τ, λ | σ² ~ IG(1, 0.01); μ ~ N(0.5, 1); τ ~ G(1, 0.1); λ ~ G(1, 0.01) | 30 000 (1 000) |
| GMRF RGB | x, Σ, μ, Ω, λ | Σ ~ IW₃(5, 0.005 I₃); μ ~ N₃(0.5·1₃, I₃); Ω ~ W₃(4, I₃); λ ~ G(1, 10⁻⁴) | 100 000 (2 000); 300 000 con σ0 = 0.20 |

- **Ising:** la constante Z(β) no se puede calcular, así que β se actualiza con el algoritmo de intercambio: cada propuesta simula una imagen auxiliar con K barridos de Gibbs. K = 300 se eligió en una prueba piloto con un criterio declarado antes de correr. ρ tiene condicional Beta truncada y cada píxel es Bernoulli.
- **GMRF grises:** x, σ² y μ tienen condicionales conocidas (normal, Gamma inversa y normal). τ y λ se actualizan con Metropolis-Hastings en escala logarítmica, porque |Q|^½ rompe la conjugación.
- **GMRF RGB:** cada píxel es un vector (R, G, B). x, Σ, μ y Ω tienen condicionales conocidas (normal trivariada, Wishart inversa, normal y Wishart). λ se actualiza con Metropolis-Hastings, y un movimiento de escala (λe^ε, e^−ε Ω) mejora la mezcla sobre la cresta en la que solo λΩ está bien identificado. El código guarda la imagen como una matriz P × 3 y nunca construye Q, que sería de 49 152 × 49 152.
- **Convergencia:** el criterio, declarado de antemano, es ESS combinado ≥ 400 y cota superior de R̂ < 1.05 para cada parámetro. Además se revisaron trazas, autocorrelación, EEMC, Geweke y tasas de aceptación.

Las posteriores conjuntas, las condicionales completas y el movimiento de escala se derivan en los apéndices A a D del informe.

## Resultados

<table>
  <tr>
    <th align="center">Binaria</th>
    <th align="center">Escala de grises</th>
    <th align="center">RGB</th>
  </tr>
  <tr>
    <td><img src="figuras/ising_comparacion.png" width="270"></td>
    <td><img src="figuras/gmrf_comparacion.png" width="270"></td>
    <td><img src="figuras/rgb_comparacion.png" width="270"></td>
  </tr>
</table>

Cada panel muestra, por fila, la imagen original, la contaminada y la restaurada en los tres niveles de ruido.

| Modelo | Nivel de ruido | Métrica | Observada (y) | Restaurada | Reducción relativa | Ganancia en SNR (dB) |
|:--|:--|:--|--:|--:|--:|--:|
| Ising | 0.05 | Error de clasificación | 0.0493 | 0.0137 | 72.24 % | – |
| Ising | 0.10 | Error de clasificación | 0.0999 | 0.0165 | 83.44 % | – |
| Ising | 0.20 | Error de clasificación | 0.2037 | 0.0236 | 88.41 % | – |
| Grises | 0.05 | MSE | 0.00255 | 0.00232 | 9.05 % | 0.412 |
| Grises | 0.10 | MSE | 0.01004 | 0.00470 | 53.19 % | 3.297 |
| Grises | 0.20 | MSE | 0.04046 | 0.00603 | 85.09 % | 8.264 |
| RGB | 0.05 | MSE global | 0.00248 | 0.00158 | 36.14 % | 1.948 |
| RGB | 0.10 | MSE global | 0.01012 | 0.00431 | 57.38 % | 3.704 |
| RGB | 0.20 | MSE global | 0.04019 | 0.01295 | 67.77 % | 4.918 |

En Ising, la proporción de píxeles recuperados pasa de 0.9507, 0.9001 y 0.7963 en la imagen observada a 0.9863, 0.9835 y 0.9764 en la restaurada. Como cada modelo se aplicó a una imagen distinta y con su propia métrica, las diferencias entre filas no se deben solo al modelo. Las tablas completas (parámetros, diagnósticos, incertidumbre por píxel, calibración de los intervalos y costo computacional) están en el informe.

## Conclusiones

- **Aporte de la dependencia espacial.** La previa de campo de Markov reduce el error en los tres modelos: de 72.24 % a 88.41 % en Ising, de 9.05 % a 85.09 % en el MSE de grises y de 36.14 % a 67.77 % en el MSE global de RGB. La dependencia espacial aporta poco con ruido bajo y mucho con ruido alto, pero con mucho ruido la imagen restaurada pierde bordes y detalles finos (patas del caballo, trípode, rasgos de la cara).
- **La posterior como medida de incertidumbre.** La incertidumbre crece con el ruido. En Ising se concentra en la silueta y en puntos aislados, de modo que señala dónde desconfiar: en el 5 % de píxeles más inciertos el error va de 22.7 % a 28.1 %, frente a 0.19 % a 1.01 % en el resto. En los GMRF la desviación posterior es casi uniforme y no señala los bordes, que es donde más falla la restauración; sus intervalos del 95 % son demasiado estrechos, salvo en grises con σ0 = 0.20.
- **Recuperación de los parámetros de ruido.** ρ, σ² y Σ se subestiman en los tres modelos, con intervalos que no contienen el valor simulado, y en RGB aparecen correlaciones espurias entre canales. El campo absorbe parte del ruido como si fuera textura. Una prueba con una imagen simulada del propio GMRF sí recupera σ0 y da intervalos calibrados, lo que indica que la discrepancia viene de la previa (un único λ para regiones planas y bordes) y no del código.
- **Costo computacional y limitaciones.** El GMRF en grises es el más rápido (unos 37 min por cadena). El Ising es el más costoso por iteración, porque cada propuesta de β simula una imagen auxiliar con K = 300 barridos, y conserva un sesgo residual por K finito (β cambia 1.4 % entre K = 300 y K = 1000). El RGB tiene el mayor costo total (hasta 8 h por cadena), porque λ y Ω solo se identifican bien en conjunto y con σ0 = 0.20 se necesitaron 300 000 iteraciones. Cada escenario usa una sola realización del ruido, no se estudió la sensibilidad a las previas, los GMRF admiten valores fuera de [0, 1] y solo se probaron imágenes de 128 × 128.

## Qué contiene cada script

Los scripts están numerados; la decena indica la etapa. Todos se corren desde la raíz del proyecto, leen las imágenes de `imagenes/`, guardan resultados en `output/*.rds` y figuras en `figuras/`.

| Script | Etapa | Contenido |
|:--|:--|:--|
| `01_grafo.R` | Base | Construye el grafo de 4 vecinos de una imagen M × N y las matrices dispersas A, D y L = D − A (paquete `Matrix`), con los píxeles en orden por columnas. Incluye la conversión imagen ↔ vector, la matriz RGB P × 3, `preparar_vecinos()` (vecinos de cada píxel como índices, para los barridos) y `lapply_paralelo()` (cadenas en paralelo en Linux, macOS y Windows). Los demás scripts lo cargan con `source()`; correrlo solo ejecuta sus verificaciones. |
| `02_exploracion.R` | Exploración | Describe las imágenes originales: frecuencias de la binaria, histograma de grises, distribuciones y correlación de los canales RGB y proporción de aristas con saltos grandes. No se usa para elegir nada del MCMC. Salidas: `figuras/exploracion_*.png`, `output/exploracion.rds`. |
| `03_ising.R` | Modelo | Funciones del modelo de Ising: contaminación, barrido de Gibbs por tablero de ajedrez (con una tabla 9 × 2 de probabilidades en lugar de `exp()` por píxel), imagen auxiliar sin datos, actualización de ρ (Beta truncada) y de β (algoritmo de intercambio con calibración del paso δ en el calentamiento). Solo define funciones. |
| `04_gmrf_grises.R` | Modelo | Funciones del GMRF en escala de grises: barrido de Gibbs de x, condicionales de σ² y μ, Metropolis-Hastings de (τ, λ) en escala log y log \|Q\| con factorización de Cholesky dispersa. Solo define funciones. |
| `05_gmrf_rgb.R` | Modelo | Funciones del GMRF multivariado RGB: barrido de Gibbs de cada píxel trivariado (Cholesky de 3 × 3 por grado del píxel), condicionales de Σ (Wishart inversa), μ y Ω (Wishart), Metropolis-Hastings de λ, movimiento de escala (λ, Ω) y checkpoints cada 10 000 iteraciones para continuar una corrida interrumpida. Solo define funciones. |
| `20_piloto_ising_K.R` | Piloto | Sensibilidad del Ising al número de barridos K de la imagen auxiliar (ρ0 = 0.10, una cadena). Con un criterio declarado antes de correr, eligió K = 300. Salidas: `output/ising_sensK*.rds`. |
| `21_piloto_gmrf.R` | Piloto | Elige n_iter y calentamiento del GMRF en grises (σ0 = 0.10, una cadena) por la estabilización de las trazas y el ESS de τ y λ. Salida: `output/gmrf_piloto.rds`. |
| `22_piloto_rgb.R` | Piloto | Lo mismo para el GMRF RGB (σ0 = 0.05, una cadena), con el ESS de λ y de los elementos de Σ, μ y Ω. Salida: `output/rgb_piloto.rds`. |
| `30_ejecutar.R` | Escenarios | Configuración declarada (semillas, hiperparámetros, valores iniciales, iteraciones) y ejecución de los 9 escenarios: contamina, corre las 3 cadenas en paralelo, calcula diagnósticos y métricas y genera las figuras de comparación, trazas, ACF y parámetros fijos (β, λ). Se puede correr por modelo y por nivel. Salidas: `output/{ising,gmrf,rgb}_*.rds` y las figuras de cada modelo. |
| `40_incertidumbre.R` | Análisis posterior | Incertidumbre por píxel en los tres modelos, relación con los bordes (estimados sin la imagen original y, solo para evaluar, con ella), calibración de los intervalos del 95 % en los GMRF y de las probabilidades π del Ising (ECE). No corre MCMC. Salidas: `output/incertidumbre.rds`, `figuras/incertidumbre_*.png`, `figuras/calibracion_ic*.png`. |
| `41_sintetico_gmrf.R` | Análisis posterior | Prueba con datos sintéticos: simula una imagen del propio GMRF con parámetros conocidos, la contamina con los tres niveles y la ajusta con el mismo algoritmo, para ver si la subestimación de σ viene del código o de la previa. Salidas: `output/sintetico_gmrf.rds`, `figuras/sintetico_gmrf.png`. |
| `42_verificar_marginal_gmrf.R` | Análisis posterior | Verificación independiente del MCMC de grises: integra x y compara las cadenas con la posterior marginal p(θ \| y). Salidas: `output/gmrf_marginal.rds`, `figuras/gmrf_marginal.png`. |
| `43_verificar_marginal_rgb.R` | Análisis posterior | La misma verificación para el RGB, con la verosimilitud marginal en dimensión 3P (Woodbury y Cholesky disperso). Salida: `output/rgb_marginal*.rds`. |

## Orden de ejecución

`output/` no está en el repositorio porque pesa demasiado para GitHub: se puede generar con los pasos de abajo o [descargar de Google Drive](https://drive.google.com/drive/folders/1jy6uEeOwYym-GiG3Hrq264joEfhpXPS7?usp=drive_link) y copiar en la raíz del proyecto, para no repetir las corridas de varias horas.

**Para repetir los resultados del informe** (sección 9 del informe) basta con correr, en este orden y desde la raíz del proyecto:

```sh
Rscript 02_exploracion.R              # exploración de las imágenes
Rscript 30_ejecutar.R ising           # modelo de Ising
Rscript 30_ejecutar.R gmrf            # GMRF en escala de grises
Rscript 30_ejecutar.R rgb             # GMRF RGB
Rscript 40_incertidumbre.R            # incertidumbre por píxel
Rscript 41_sintetico_gmrf.R           # prueba sintética
Rscript 42_verificar_marginal_gmrf.R  # verificación (grises)
Rscript 43_verificar_marginal_rgb.R   # verificación (RGB)
```

Los scripts `01` y `03`–`05` no se corren directamente: contienen las funciones y los demás los cargan con `source()`. Los pilotos `2x` tampoco son necesarios, porque sus decisiones (K, iteraciones y calentamiento) ya están fijadas en `30_ejecutar.R`; se incluyen para documentar cómo se tomaron.

| Paso | Comando | Qué hace | Requiere | Tiempo aprox. |
|:--|:--|:--|:--|:--|
| 1 | `Rscript 01_grafo.R` | (Opcional) Verifica el grafo, la Laplaciana y la vectorización. | – | segundos |
| 2 | `Rscript 02_exploracion.R` | Exploración de las tres imágenes. | – | segundos |
| 3 | `Rscript 20_piloto_ising_K.R` y `Rscript 20_piloto_ising_K.R 300 1000` | (Opcional) Piloto de K. | – | minutos a horas |
| 4 | `Rscript 21_piloto_gmrf.R` | (Opcional) Piloto de iteraciones en grises. | – | minutos |
| 5 | `Rscript 22_piloto_rgb.R` | (Opcional) Piloto de iteraciones en RGB. | – | minutos |
| 6 | `Rscript 30_ejecutar.R ising` | Ising: 3 escenarios × 3 cadenas, métricas y figuras. | – | ≈ 2.5 h |
| 7 | `Rscript 30_ejecutar.R gmrf` | GMRF en grises: 9 cadenas de 30 000 iteraciones. | – | ≈ 1–1.5 h |
| 8 | `Rscript 30_ejecutar.R rgb` | GMRF RGB: 9 cadenas (100 000 iteraciones; 300 000 con σ0 = 0.20). | – | ≈ 6–8 h |
| 9 | `Rscript 40_incertidumbre.R` | Incertidumbre por píxel y calibración. | pasos 6 a 8 | < 1 min |
| 10 | `Rscript 41_sintetico_gmrf.R` | Prueba con datos sintéticos. | pasos 7 y 9 | ≈ 1.3 h |
| 11 | `Rscript 42_verificar_marginal_gmrf.R` | Verificación marginal de grises. | paso 7 | minutos |
| 12 | `Rscript 43_verificar_marginal_rgb.R` y luego `Rscript 43_verificar_marginal_rgb.R niveles=sig20 salida=output/rgb_marginal_sig20_n300k.rds` | Verificación marginal de RGB; la segunda llamada es para σ0 = 0.20 (300 000 iteraciones). | paso 8 | ≈ 8 min por escenario |

Notas:
- **Pasos 6 a 8 de una vez:** `Rscript 30_ejecutar.R`, sin argumentos, los corre en ese orden.
- **Solo un nivel:** `Rscript 30_ejecutar.R ising rho05` o `Rscript 30_ejecutar.R rgb sig20`.
- **Regenerar solo las figuras, sin MCMC:** `Rscript 30_ejecutar.R figuras`, `gmrf_figuras` o `rgb_figuras`.
- **Corrida RGB interrumpida:** basta con volver a lanzar `Rscript 30_ejecutar.R rgb`. Cada cadena continúa desde su último checkpoint en `output/ckpt/` y el resultado es idéntico al de una corrida sin cortes.
- **Tiempos:** son los observados en 12 núcleos y dependen de la máquina. En corridas largas conviene evitar que el equipo se suspenda (por ejemplo, con `systemd-inhibit --what=sleep:idle` en Linux).

## Reproducibilidad

- **Semillas fijadas en los scripts:** no hay que configurar nada. Se generó una sola realización del ruido por escenario, con una semilla declarada de antemano, y no se probaron otras semillas.
- **Las imágenes originales** solo se usan para contaminar y, después del MCMC, para calcular los errores (proporción recuperada, MSE y SNR). **Nunca** se usan para elegir hiperparámetros, valores iniciales ni número de iteraciones.
- **Decisiones tomadas después de ver resultados** están declaradas en el informe: el inicio ρ = 0.06 de la cadena 1 en Ising con ρ0 = 0.05, K = 300 y las 300 000 iteraciones del RGB con σ0 = 0.20.
- **Datos sin recortar:** las observaciones contaminadas no se recortan a [0, 1] durante la inferencia, solo para visualizar.
- **Mismos resultados:** en la misma máquina, repetir una corrida con la misma configuración da resultados idénticos, con o sin paralelo. Entre sistemas operativos pueden cambiar los últimos decimales.
- **Versiones:** las versiones exactas de R y de los paquetes usados están en [`output/sessionInfo.txt`](output/sessionInfo.txt).

Semillas del ruido (el primer dígito identifica el modelo, los dos centrales son 100 veces el nivel de ruido y el último es 1):

| | ρ0 / σ0 = 0.05 | 0.10 | 0.20 |
|:--|:--|:--|:--|
| Ruido, Ising | 2051 | 2101 | 2201 |
| Ruido, grises | 3051 | 3101 | 3201 |
| Ruido, RGB | 4051 | 4101 | 4201 |
| Ruido, prueba sintética (x simulado con semilla 5000) | 5051 | 5101 | 5201 |

- **Cadenas MCMC:** semillas 1, 2 y 3, iguales en todos los escenarios y modelos.
- **Píxeles monitoreados (GMRF):** las 4 esquinas, el centro y 7 más elegidos con la semilla 4242.

## Librería `restaurabayes`

Los tres modelos también están disponibles como librería de R en [`restaurabayes/`](restaurabayes/) (sección 10 del informe). Lee una imagen PNG, le agrega ruido si se pide, ajusta por MCMC el modelo que le corresponde y entrega la imagen restaurada con su incertidumbre y sus diagnósticos de convergencia. Con la misma semilla y la misma configuración, produce las mismas cadenas que los scripts de este repositorio. Todo el código es R, sin compilación.

### Cómo funciona

| Función | Qué hace |
|:--|:--|
| `leer_imagen(ruta, tipo)` | Lee un PNG. `tipo` define el modelo: `"binaria"` → Ising, `"grises"` → GMRF, `"rgb"` → GMRF multivariado. |
| `contaminar(img, nivel, semilla)` | Agrega ruido: en binaria, `nivel` es ρ0 (probabilidad de cambiar de estado); en grises y RGB, σ0 (desviación del ruido gaussiano). Si la imagen ya tiene ruido, este paso se omite. |
| `restaurar(y, hiper, iniciales, control, semilla)` | Elige el modelo según el tipo de imagen, corre las cadenas y estima también el nivel de ruido. Nunca recibe la imagen original. Sin más argumentos usa la configuración del informe. La cadena c usa la semilla `semilla + c` (por defecto 1, 2 y 3). |
| `control_mcmc()` | Iteraciones (`n_iter`, incluye el calentamiento), calentamiento (`n_burn`), número de cadenas (`n_cadenas`), barridos `K` del Ising y ejecución en paralelo (`paralelo`). |
| `hiper_ising()`, `hiper_gmrf()`, `hiper_rgb()` | Hiperparámetros de las previas. Basta con nombrar los que se quieren cambiar, por ejemplo `hiper_gmrf(a_lambda = 2, b_lambda = 0.02)`. |
| `valores_iniciales(modelo)` | Valores iniciales por defecto de las cadenas, para modificarlos. |
| `print(fit)`, `plot(fit)` | Resumen posterior y verificación del criterio de convergencia (ESS ≥ 400 y R̂ < 1.05); imagen observada, restaurada e incertidumbre. `plot(fit, que = "trazas")` dibuja las trazas. |
| `evaluar(fit, original)` | Solo si se conoce la original: proporción recuperada en Ising, MSE y SNR en grises y RGB, junto con el valor de la imagen contaminada. |
| `como_imagen()` | Convierte una matriz o arreglo de R en una imagen de la librería. |

El objeto `fit` guarda, entre otros, `fit$x_hat` (píxeles restaurados), `fit$pi` (probabilidad posterior de negro en Ising) y `fit$sd_post` (desviación estándar posterior en grises y RGB). Cada función tiene una página de ayuda en español, por ejemplo `?restaurar`.

Valores por defecto de `control_mcmc()`:

| Opción | Ising | Grises | RGB |
|:--|:--|:--|:--|
| `n_iter` | 12 000 | 30 000 | 100 000 |
| `n_burn` | 2 000 | 1 000 | 2 000 |
| `n_cadenas` | 3 | 3 | 3 |
| `K` | 300 | – | – |
| `paralelo` | `FALSE` | `FALSE` | `FALSE` |

### Instalación

R ≥ 4.1, sin compilador:

```r
install.packages("remotes")
options(timeout = 600)   # hasta 10 min de descarga; por defecto R la corta a los 60 s
remotes::install_github("owortizv-lgtm/BayesProject", subdir = "restaurabayes")
```

Si la descarga se corta (`download from ... failed`), aumente el límite, por ejemplo `options(timeout = 3600)`. También puede descargar el repositorio desde el navegador (**Code → Download ZIP**), descomprimirlo e instalar desde esa carpeta:

```r
install.packages(c("cli", "coda", "Matrix", "png"))
install.packages("restaurabayes", repos = NULL, type = "source")
```

### Ejemplo de uso

```r
library(restaurabayes)

# 1. Leer la imagen original (incluida en la librería)
ruta <- system.file("extdata", "horse_binaria.png", package = "restaurabayes")
img  <- leer_imagen(ruta, tipo = "binaria")        # "binaria", "grises" o "rgb"

# 2. Agregar ruido: cada píxel cambia con probabilidad 0.10
y <- contaminar(img, nivel = 0.10, semilla = 2101)

# 3. Restaurar, con 3 cadenas a la vez (menos iteraciones que el informe)
fit <- restaurar(y, control = control_mcmc(n_iter = 1000, n_burn = 200, K = 100, paralelo = TRUE))

# 4. Revisar la convergencia, ver el resultado y medir el error
print(fit)
plot(fit, original = img)
evaluar(fit, original = img)                       # proporción de píxeles recuperados
```

Este ejemplo tardó unos 2 minutos en un computador de 12 hilos (unos 5 sin `paralelo = TRUE`). El 98.5 % de los píxeles de la imagen restaurada coincide con la original, frente al 90.0 % de la contaminada. Con tan pocas iteraciones, `print(fit)` avisa que las cadenas todavía no cumplen el criterio de convergencia: el ejemplo sirve para ver el uso, no para sacar conclusiones.

| Por cadena | Ejemplo | Informe (Ising) |
|:--|:--|:--|
| Iteraciones totales (`n_iter`) | 1 000 | 12 000 |
| Calentamiento, se descartan (`n_burn`) | 200 | 2 000 |
| Iteraciones usadas para restaurar (`n_iter - n_burn`) | 800 | 10 000 |
| Barridos de la imagen auxiliar en cada iteración (`K`) | 100 | 300 |

Para usar los valores del informe basta con `restaurar(y)`. En imágenes de 128 × 128, cada cadena tarda cerca de 1 h en Ising, de 30 a 40 min en grises y más de 2 h en RGB.

### Con su propia imagen

```r
library(restaurabayes)
img <- leer_imagen(file.choose(), tipo = "rgb")    # abre una ventana para elegir el PNG
plot(img)

# Si la imagen está limpia: agregar ruido, restaurar y medir el error
y   <- contaminar(img, nivel = 0.10, semilla = 123)
fit <- restaurar(y, control = control_mcmc(n_iter = 1000, n_burn = 200, paralelo = TRUE))
plot(fit, original = img)
evaluar(fit, original = img)

# Si la imagen ya tiene ruido: restaurarla directamente (no hay original para evaluar)
fit <- restaurar(img, control = control_mcmc(n_iter = 1000, n_burn = 200, paralelo = TRUE))
plot(fit)
```

- `file.choose()` necesita una sesión interactiva, como RStudio. En un script, escriba la ruta: `leer_imagen("C:/Users/usuario/Downloads/mi_imagen.png", tipo = "rgb")`. En Windows use `/` en lugar de `\`.
- La imagen debe ser un PNG sin transparencia. Para otro formato, como JPG, ábrala en un editor y guárdela como PNG: cambiar la extensión no basta.
- **Tamaño:** acepta cualquier tamaño desde 4 × 4 píxeles y no tiene que ser cuadrada, pero se recomiendan imágenes de 128 × 128 a 150 × 150, porque el tiempo crece mucho: una de 256 × 256 tarda entre 4 y 7 veces más que una de 128 × 128, y una de 512 × 512, entre 17 y 60 veces más.
- Antes de sacar conclusiones, revise la convergencia con `print(fit)` y aumente `n_iter` si no se cumple.
- Los hiperparámetros, las iteraciones y las semillas no deben elegirse según el resultado de `evaluar()`, porque eso equivaldría a usar la imagen original en la restauración.
- **Limitaciones:** solo considera cambios de estado independientes en imágenes binarias y ruido gaussiano aditivo en grises y RGB; no corrige otros daños, como el desenfoque. Los valores por defecto no garantizan la convergencia en cualquier imagen.

Las demás opciones están en el [README de la librería](restaurabayes/README.md).

### Reproducir un escenario del informe con la librería

Ejemplo, desde la raíz del proyecto, para grises con σ0 = 0.10:

```r
library(restaurabayes)
img <- leer_imagen("imagenes/camera_grises.png", tipo = "grises")
y   <- contaminar(img, nivel = 0.10, semilla = 3101)        # semilla del ruido
fit <- restaurar(y, semilla = 0,                            # cadenas con semillas 1, 2 y 3
                 control = control_mcmc(paralelo = TRUE))   # las 3 cadenas a la vez
print(fit)
evaluar(fit, original = img)
```

Para los demás escenarios, cambie la imagen, el tipo, el nivel y la semilla del ruido. La última columna es el valor del informe que debe dar `evaluar()`:

| Imagen | `tipo` | `nivel` | `semilla` del ruido | Cambio en `restaurar()` | Resultado del informe |
|:--|:--|:--|:--|:--|:--|
| `horse_binaria.png` | `"binaria"` | 0.05 | 2051 | ninguno | 98.63 % recuperado |
| | | 0.10 | 2101 | `iniciales = ini` | 98.35 % recuperado |
| | | 0.20 | 2201 | `iniciales = ini` | 97.64 % recuperado |
| `camera_grises.png` | `"grises"` | 0.05 | 3051 | ninguno | MSE 0.002318, SNR 21.63 dB |
| | | 0.10 | 3101 | ninguno | MSE 0.004698, SNR 18.56 dB |
| | | 0.20 | 3201 | ninguno | MSE 0.006034, SNR 17.47 dB |
| `astronaut_rgb.png` | `"rgb"` | 0.05 | 4051 | ninguno | MSE 0.001582, SNR 22.78 dB |
| | | 0.10 | 4101 | ninguno | MSE 0.004313, SNR 18.43 dB |
| | | 0.20 | 4201 | `n_iter = 300000` en `control_mcmc()` | MSE 0.012954, SNR 13.65 dB |

En RGB, el MSE y la SNR son los globales de los tres canales. En Ising con ρ0 = 0.10 y 0.20, la cadena 1 del informe empezó en ρ = 0.05, mientras que la librería empieza en 0.06. Para usar el mismo inicio:

```r
ini <- valores_iniciales("ising")
ini$rho_ini[1] <- 0.05
fit <- restaurar(y, iniciales = ini, control = control_mcmc(paralelo = TRUE))
```

En la misma máquina los resultados son idénticos: se comprobó con la corrida completa de grises con σ0 = 0.10 (unos 35 minutos) y con corridas cortas de los tres modelos. Entre sistemas operativos pueden cambiar los últimos decimales, y en corridas muy largas esa diferencia puede separar las cadenas; aun así, si convergen, la restauración es casi la misma.

## Requisitos

- **R ≥ 4.6** con los paquetes `Matrix`, `coda` y `png` para los scripts (la librería funciona desde R ≥ 4.1 y usa además `cli`). `parallel` viene incluido en R.
- No se necesita compilador (ni Rtools en Windows): todo el código es R.
- **Linux, macOS o Windows.** Las cadenas se corren en paralelo con `lapply_paralelo()` (en `01_grafo.R`): `parallel::mclapply` en Linux/macOS y un clúster PSOCK en Windows.
- **Recursos:** se usaron 12 núcleos y 15.6 GB de RAM. El pico de memoria de una corrida completa ronda los 6 GB.

## Estructura del repositorio

```
BayesProject/
├── informe/                       informe final en PDF
├── caso.Rmd                       enunciado del caso de estudio
├── imagenes/                      imágenes de referencia (128 × 128)
│   ── 01–02: grafo y exploración ──
├── 01_grafo.R                     grafo de vecindad, Laplaciana, vectorización, RGB P×3, paralelización
├── 02_exploracion.R               exploración de las imágenes
│   ── 03–05: modelos (funciones, se cargan con source) ──
├── 03_ising.R                     MCMC del modelo de Ising
├── 04_gmrf_grises.R               MCMC del GMRF en escala de grises
├── 05_gmrf_rgb.R                  MCMC del GMRF RGB (con checkpoints)
│   ── 2x: pilotos ──
├── 20_piloto_ising_K.R            sensibilidad a K (Ising)
├── 21_piloto_gmrf.R               iteraciones del GMRF en grises
├── 22_piloto_rgb.R                iteraciones del GMRF RGB
│   ── 30: escenarios ──
├── 30_ejecutar.R                  configuración declarada (semillas) y ejecución de todos los escenarios
│   ── 4x: análisis posterior ──
├── 40_incertidumbre.R             incertidumbre por píxel y calibración de los IC
├── 41_sintetico_gmrf.R            prueba con datos sintéticos (GMRF en grises)
├── 42_verificar_marginal_gmrf.R   verificación con la verosimilitud marginal (grises)
├── 43_verificar_marginal_rgb.R    verificación con la verosimilitud marginal (RGB)
│   ── librería ──
├── restaurabayes/                 librería de R con los tres modelos
├── informe_overleaf.zip           fuentes LaTeX del informe (Overleaf)
├── seccion_libreria/              fuente LaTeX de la sección del informe sobre la librería
├── figuras/                       figuras del informe
└── output/                        resultados .rds (se generan o se descargan de Drive)
```
