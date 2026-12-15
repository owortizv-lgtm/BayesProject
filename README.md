# Restauración bayesiana de imágenes

Caso de estudio de Estadística Bayesiana (Universidad Nacional de Colombia, prof. Juan Sosa).
Se recupera una imagen limpia a partir de una versión contaminada con ruido, usando modelos que aprovechan la semejanza entre píxeles vecinos y algoritmos MCMC implementados solo en R (barridos de Gibbs vectorizados).

![R](https://img.shields.io/badge/R-4.6-276DC3?logo=r&logoColor=white)
![Estado](https://img.shields.io/badge/estado-final-brightgreen)

## Informe

<a href="informe/bayes%20-%20caso%20de%20estudio%20-%20melissa%20chaves%20-%20owen%20ortiz.pdf">
  <img src="figuras/informe_portada.png" width="300" alt="Portada del informe (clic para abrir el PDF)">
</a>

[![Informe PDF](https://img.shields.io/badge/Informe-PDF-red?logo=adobeacrobatreader&logoColor=white)](informe/bayes%20-%20caso%20de%20estudio%20-%20melissa%20chaves%20-%20owen%20ortiz.pdf)

Haz clic en la portada o en el botón para abrir el informe completo, de 77 páginas.

## Modelos

| Imagen | Ruido | Modelo | Algoritmo |
|:--|:--|:--|:--|
| Binaria (`horse`) | Cambio de estado con probabilidad ρ | Ising | Gibbs por tablero de ajedrez + algoritmo de intercambio aproximado (K = 300 barridos) |
| Escala de grises (`camera`) | Gaussiano | GMRF, Q = τI + λL | Gibbs + Metropolis-Hastings (τ, λ) con Cholesky disperso |
| RGB (`astronaut`) | Gaussiano | GMRF multivariado, Q = (I + λL) ⊗ Ω | Gibbs + Metropolis-Hastings (λ) + movimiento de escala (λ, Ω) |

Cada modelo se corre en tres escenarios de ruido, ρ0 o σ0 ∈ {0.05, 0.10, 0.20}, con 3 cadenas por escenario.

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

Cada panel muestra, por fila, la imagen original, la contaminada y la restaurada en los tres niveles de ruido. Las cifras completas están en el informe.

## Librería `restaurabayes`

Los tres modelos también están disponibles como librería de R en [`restaurabayes/`](restaurabayes/). Con unas pocas funciones se lee una imagen PNG, se contamina con ruido, se restaura y se mide el error. Con la misma semilla y la misma configuración, produce las mismas cadenas que los scripts de este repositorio.

**Instalación** (R ≥ 4.1, sin compilador):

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

**Ejemplo de uso:**

```r
library(restaurabayes)

# 1. Leer la imagen original (incluida en la librería)
ruta <- system.file("extdata", "horse_binaria.png", package = "restaurabayes")
img  <- leer_imagen(ruta, tipo = "binaria")        # "binaria", "grises" o "rgb"

# 2. Agregar ruido: cada píxel cambia con probabilidad 0.10
y <- contaminar(img, nivel = 0.10, semilla = 2101)

# 3. Restaurar (menos iteraciones que el informe; el modelo se elige según el tipo de imagen)
fit <- restaurar(y, control = control_mcmc(n_iter = 1000, n_burn = 200, K = 100))

# 4. Ver el resultado y medir el error
plot(fit, original = img)
print(fit)                                         # resumen posterior y convergencia
evaluar(fit, original = img)                       # proporción de píxeles recuperados
```

Este ejemplo tarda unos 5 minutos (menos con `paralelo = TRUE` dentro de `control_mcmc()`). El 98.5 % de los píxeles de la imagen restaurada coincide con la original, frente al 90.0 % de la contaminada.

**El ejemplo usa menos iteraciones que el informe**, para que sea rápido:

| Por cadena | Ejemplo | Informe (Ising) |
|:--|:--|:--|
| Iteraciones totales (`n_iter`) | 1 000 | 12 000 |
| Calentamiento, se descartan (`n_burn`) | 200 | 2 000 |
| Iteraciones usadas para restaurar (`n_iter - n_burn`) | 800 | 10 000 |
| Barridos de la imagen auxiliar en cada iteración (`K`) | 100 | 300 |

El total ya incluye el calentamiento. Como se corren 3 cadenas, la restauración del informe usa 3 × 10 000 = 30 000 iteraciones, y la del ejemplo, 3 × 800 = 2 400. El ejemplo no sirve para sacar conclusiones: `print(fit)` avisa que todavía no cumple el criterio de convergencia. Para usar los valores del informe basta con `restaurar(y)`.

**Con su propia imagen:**

```r
library(restaurabayes)
img <- leer_imagen(file.choose(), tipo = "rgb")    # abre una ventana para elegir el PNG; "binaria", "grises" o "rgb"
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
- **Tamaño:** acepta cualquier tamaño desde 4 × 4 píxeles y no tiene que ser cuadrada, pero se recomienda usar imágenes pequeñas, de unos 128 × 128 (las del informe) a 150 × 150, porque el tiempo crece mucho: una de 256 × 256 tarda entre 4 y 7 veces más que una de 128 × 128, y una de 512 × 512, entre 17 y 60 veces más. Reduzca antes las imágenes grandes con un editor.
- `system.file()` solo encuentra las imágenes que vienen dentro de la librería.
- Estas iteraciones son para una prueba. Antes de sacar conclusiones, revise la convergencia con `print(fit)` y aumente `n_iter` si no se cumple.

`restaurar(y)`, sin `control`, usa las iteraciones y los hiperparámetros del proyecto. En imágenes de 128 × 128, cada cadena tarda cerca de 1 h en Ising, de 30 a 40 min en grises y más de 2 h en RGB. Las demás opciones (hiperparámetros, cadenas, valores iniciales y ejecución en paralelo) están en el [README de la librería](restaurabayes/README.md).

### Reproducir los resultados del informe

Hay dos formas:

- **Con los scripts:** genera todas las tablas y figuras. Ver [Orden de ejecución](#orden-de-ejecución).
- **Con la librería:** repite un escenario a la vez. Hay que usar la misma imagen, nivel de ruido, semillas, iteraciones e hiperparámetros.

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

En la misma máquina los resultados son idénticos: se comprobó con la corrida completa del ejemplo (grises, σ0 = 0.10; unos 35 minutos) y con corridas cortas de los tres modelos. Entre sistemas operativos pueden cambiar los últimos decimales, y en corridas muy largas esa diferencia puede separar las cadenas; aun así, si convergen, la restauración es casi la misma.

## Requisitos

- **R ≥ 4.6** con los paquetes `Matrix`, `coda` y `png`. `parallel` viene incluido en R.
- No se necesita compilador (ni Rtools en Windows): todo el código es R.
- **Linux, macOS o Windows.** Las cadenas se corren en paralelo con `lapply_paralelo()` (en `01_grafo.R`): `parallel::mclapply` en Linux/macOS y un clúster PSOCK en Windows.
- **Recursos:** se usaron 12 núcleos y 15.6 GB de RAM. El pico de memoria de una corrida completa ronda los 6 GB.
- **Solo para el informe:** `rmarkdown`, `knitr` y una distribución de LaTeX (TinyTeX) con `babel-spanish`, `biblatex-apa` y `biber`. La versión exacta de los paquetes usados está en `output/sessionInfo.txt`.

## Orden de ejecución

Todos los comandos se corren **desde la raíz del proyecto**. Los resultados se guardan en `output/*.rds` y las figuras en `figuras/`. `output/` no está en el repositorio porque pesa demasiado para GitHub: se puede generar con los pasos de abajo o [descargar de Google Drive](https://drive.google.com/drive/folders/1jy6uEeOwYym-GiG3Hrq264joEfhpXPS7?usp=drive_link) y copiar en la raíz del proyecto, para no repetir las corridas de varias horas.

Los scripts están numerados en orden de ejecución; la decena indica la etapa:

| Prefijo | Etapa |
|:--|:--|
| `01`–`02` | Grafo de vecindad y análisis exploratorio de las imágenes. |
| `03`–`05` | Funciones de cada modelo (Ising, GMRF grises, GMRF RGB). No se ejecutan solas: los demás scripts las cargan con `source()`, igual que `01_grafo.R`. |
| `2x` | Pilotos (opcionales): documentan cómo se eligieron K, n_iter y burn. |
| `30` | Escenarios: MCMC de los tres modelos, métricas y figuras. |
| `4x` | Análisis posterior: leen los resultados de `30` (en este orden). |

| Paso | Comando | Qué hace | Tiempo aprox. |
|:--|:--|:--|:--|
| 1 | `Rscript 01_grafo.R` | (Opcional) Construye y verifica el grafo de 4 vecinos, la Laplaciana L = D − A, los grados 2, 3 y 4, la vectorización por columnas y la matriz RGB P×3. | segundos |
| 2 | `Rscript 02_exploracion.R` | Exploración de las tres imágenes: frecuencias binarias e histogramas de grises y de los canales RGB. | segundos |
| 3 | `Rscript 20_piloto_ising_K.R` (y `Rscript 20_piloto_ising_K.R 300 1000`) | (Opcional) Sensibilidad a K; eligió K = 300 con un criterio declarado antes de correr. Sale en `output/ising_sensK*.rds`. | minutos a horas |
| 4 | `Rscript 21_piloto_gmrf.R` | (Opcional) n_iter y burn del GMRF en grises. | minutos |
| 5 | `Rscript 22_piloto_rgb.R` | (Opcional) n_iter y burn del GMRF RGB. | minutos |
| 6 | `Rscript 30_ejecutar.R ising` | Ising: MCMC de los 3 escenarios, métricas, figura con β fijo y figuras. | ≈ 2.5 h |
| 7 | `Rscript 30_ejecutar.R gmrf` | GMRF en grises: 9 cadenas en paralelo de 30 000 iteraciones, métricas y figuras. | ≈ 1–1.5 h |
| 8 | `Rscript 30_ejecutar.R rgb` | GMRF RGB: 9 cadenas en paralelo (100 000 iteraciones para σ0 = 0.05 y 0.10, 300 000 para σ0 = 0.20), métricas y figuras. Guarda checkpoints cada 10 000 iteraciones. | ≈ 6 h |
| 9 | `Rscript 40_incertidumbre.R` | Incertidumbre por píxel, calibración de los IC y ECE del Ising. Requiere los pasos 6 a 8. | < 1 min |
| 10 | `Rscript 41_sintetico_gmrf.R` | Prueba con datos sintéticos: se simula x desde el GMRF y se comprueba que el código recupera σ0 y que los IC quedan calibrados. Lee `output/incertidumbre.rds` (paso 9). | ≈ 1.3 h |
| 11 | `Rscript 42_verificar_marginal_gmrf.R` | Verifica el MCMC de grises con la verosimilitud marginal (x integrado). | minutos |
| 12 | `Rscript 43_verificar_marginal_rgb.R` y luego `Rscript 43_verificar_marginal_rgb.R niveles=sig20 salida=output/rgb_marginal_sig20_n300k.rds` | La misma verificación para el RGB. La segunda llamada corresponde a σ0 = 0.20, que tiene 300 000 iteraciones. | ≈ 8 min por escenario |

Notas:
- **Pasos 6 a 8 de una vez:** `Rscript 30_ejecutar.R`, sin argumentos, los corre en ese orden.
- **Solo un nivel:** se puede correr un nivel con `Rscript 30_ejecutar.R ising rho05` o `Rscript 30_ejecutar.R rgb sig20`.
- **Regenerar solo las figuras, sin MCMC:** `Rscript 30_ejecutar.R figuras`, `gmrf_figuras` o `rgb_figuras`.
- **Corrida RGB interrumpida:** basta con volver a lanzar `Rscript 30_ejecutar.R rgb`. Cada cadena continúa desde su último checkpoint en `output/ckpt/` y el resultado es idéntico al de una corrida sin cortes.
- **Pandoc:** fuera de RStudio, R no encuentra pandoc. Con RStudio instalado en Linux suele estar en `/usr/lib/rstudio/resources/app/bin/quarto/bin/tools/x86_64`. También se puede usar *Knit* desde RStudio.
- **Tiempos:** son los observados en 12 núcleos y dependen de la máquina. En corridas largas conviene evitar que el equipo se suspenda, por ejemplo con `systemd-inhibit --what=sleep:idle`.

### Documentos de teoría

- `teoria.tex`: derivación de las posteriores conjuntas y de las condicionales completas de los tres modelos.
- `teoria_respuestas.tex`: respuestas conceptuales sobre Z(β), el algoritmo de intercambio, |Q| y |I_P + λL|.
- `teoria_pdf.Rmd` → `teoria_pdf.pdf` (ambos documentos) y `teoria_respuesta.Rmd` → `teoria_respuesta.pdf` (solo las respuestas). Se generan con `RSTUDIO_PANDOC=<ruta de pandoc> Rscript -e 'rmarkdown::render("teoria_pdf.Rmd")'` (y lo mismo con el otro archivo).

## Semillas (declaradas de antemano, una sola realización del ruido por escenario)

| | ρ0 / σ0 = 0.05 | 0.10 | 0.20 |
|:--|:--|:--|:--|
| Ruido, Ising | 2051 | 2101 | 2201 |
| Ruido, grises | 3051 | 3101 | 3201 |
| Ruido, RGB | 4051 | 4101 | 4201 |
| Ruido, prueba sintética (x simulado con semilla 5000) | 5051 | 5101 | 5201 |

- **Cadenas MCMC:** semillas 1, 2 y 3, iguales en todos los escenarios y modelos.
- **Píxeles monitoreados (GMRF):** las 4 esquinas, el centro y 7 más elegidos con la semilla 4242.

Las imágenes originales solo se usan para generar la contaminación y para calcular los errores (proporción recuperada, MSE y SNR). **Nunca** se usan para elegir hiperparámetros, valores iniciales ni número de iteraciones.

## Estructura

```
BayesProject/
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
├── teoria.tex, teoria_respuestas.tex
├── output/                    resultados .rds (se generan o se descargan de Drive)
├── figuras/                   figuras del informe
└── informe/                   informe final en PDF
```

## Autores

Melissa Chaves Beltrán y Owen Deybis Ortiz Velasquez, estudiantes de Estadística, Universidad Nacional de Colombia.
