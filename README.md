# Restauración bayesiana de imágenes

Caso de estudio de Estadística Bayesiana (Universidad Nacional de Colombia, prof. Juan Sosa).
Se recupera una imagen limpia a partir de una versión contaminada con ruido, usando modelos que aprovechan la semejanza entre píxeles vecinos y algoritmos MCMC implementados en R y C++ (Rcpp).

![R](https://img.shields.io/badge/R-4.6-276DC3?logo=r&logoColor=white)
![Estado](https://img.shields.io/badge/estado-final-brightgreen)

## Informe

<a href="informe/bayes%20-%20caso%20de%20estudio%20-%20melissa%20chaves%20-%20owen%20ortiz.pdf">
  <img src="figuras/informe_portada.png" width="300" alt="Portada del informe (clic para abrir el PDF)">
</a>

[![Informe PDF](https://img.shields.io/badge/Informe-PDF-red?logo=adobeacrobatreader&logoColor=white)](informe/bayes%20-%20caso%20de%20estudio%20-%20melissa%20chaves%20-%20owen%20ortiz.pdf)

Haz clic en la portada o en el botón para abrir el informe completo, de 65 páginas.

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

## Librería `restauraBayes`

Todo el código de los modelos está en el paquete [`restauraBayes/`](restauraBayes/). Además de los muestreadores que usa el proyecto, ofrece una interfaz para restaurar cualquier imagen:

```r
# Instalación (desde la raíz del proyecto)
install.packages("restauraBayes", repos = NULL, type = "source")
# o desde GitHub, si el repositorio es público:
# remotes::install_github("<usuario>/BayesProject", subdir = "restauraBayes")

library(restauraBayes)
img <- leer_imagen("imagenes/camera_grises.png")   # detecta binaria / grises / RGB
y   <- contaminar(img, nivel = 0.10, semilla = 3101)
fit <- restaurar(y, n_iter = 5000, burn = 1000)    # barra de progreso con tiempo estimado
summary(fit)                                       # parámetros, IC 95 %, ESS, R-hat, aceptación
plot(fit)                                          # contaminada | restaurada | incertidumbre
evaluar(fit, original = img)                       # MSE / SNR o proporción recuperada
```

Aparte de `contaminar()`, `evaluar()` es la única función de la interfaz que recibe la imagen original, y sirve solo para medir el error. Ninguna función de inferencia (`restaurar`, `mcmc_*`, `hiper_por_defecto`, `inicios_por_defecto`) la recibe. Con las mismas semillas e inicios, el paquete produce cadenas idénticas bit a bit a las del código con el que se obtuvieron los resultados del informe. Lo comprueba `90_equivalencia_paquete.R`; el resultado está en `output/equivalencia_paquete.rds`.

## Requisitos

- **R ≥ 4.1** (los resultados se obtuvieron con R 4.6.2) con los paquetes `Rcpp`, `Matrix`, `coda`, `png` y `cli`. `parallel` viene incluido en R.
- **Compilador de C++** para Rcpp: `build-essential` en Linux o Xcode CLT en macOS. Los barridos de Gibbs (`restauraBayes/src/*.cpp`) se compilan al instalar el paquete.
- **Linux o macOS** para los scripts del proyecto: `99_ejecutar.R` corre las cadenas en paralelo con `parallel::mclapply`, que en Windows no paraleliza. Allí habría que usar `mc.cores = 1` y el tiempo se multiplica. La función `restaurar()` del paquete cambia sola a modo secuencial en Windows.
- **Recursos:** se usaron 12 núcleos y 15.6 GB de RAM. El pico de memoria de una corrida completa ronda los 6 GB.
- **Solo para el informe:** `rmarkdown`, `knitr` y una distribución de LaTeX (TinyTeX) con `babel-spanish`, `biblatex-apa` y `biber`. La versión exacta de los paquetes usados está en `output/sessionInfo.txt`.

## Orden de ejecución

Todos los comandos se corren **desde la raíz del proyecto**. Los resultados se guardan en `output/*.rds` y las figuras en `figuras/`. `output/` no está en el repositorio, así que hay que generarlo.

| Paso | Comando | Qué hace | Tiempo aprox. |
|:--|:--|:--|:--|
| 0 | `R CMD INSTALL restauraBayes` | **Obligatorio.** Instala el paquete `restauraBayes`, que contiene todo el código de los modelos. Los archivos `01_grafo.R` a `04_gmrf_rgb.R` solo lo cargan. | ≈ 1 min |
| 1 | `Rscript -e 'restauraBayes::verificar_grafo(restauraBayes::construir_grafo(128, 128))'` | (Opcional) Verifica el grafo de 4 vecinos, la Laplaciana L = D − A y los grados 2, 3 y 4. | segundos |
| 2 | `Rscript 00_exploracion.R` | Exploración de las tres imágenes: frecuencias binarias e histogramas de grises y de los canales RGB. | segundos |
| 3 | `Rscript 99_ejecutar.R ising` | Ising: MCMC de los 3 escenarios, métricas, figura con β fijo y figuras. | ≈ 2.5 h |
| 4 | `Rscript 99_ejecutar.R gmrf` | GMRF en grises: 9 cadenas en paralelo de 30 000 iteraciones, métricas y figuras. | ≈ 1–1.5 h |
| 5 | `Rscript 99_ejecutar.R rgb` | GMRF RGB: 9 cadenas en paralelo (100 000 iteraciones para σ0 = 0.05 y 0.10, 300 000 para σ0 = 0.20), métricas y figuras. Guarda checkpoints cada 10 000 iteraciones. | ≈ 6 h |
| 6 | `Rscript 96_verificar_marginal_gmrf.R` | Verifica el MCMC de grises con la verosimilitud marginal (x integrado). | minutos |
| 7 | `Rscript 94_verificar_marginal_rgb.R` y luego `Rscript 94_verificar_marginal_rgb.R niveles=sig20 salida=output/rgb_marginal_sig20_n300k.rds` | La misma verificación para el RGB. La segunda llamada corresponde a σ0 = 0.20, que tiene 300 000 iteraciones. | ≈ 8 min por escenario |
| 8 | `Rscript 92_sintetico_gmrf.R` | Prueba con datos sintéticos: se simula x desde el GMRF y se comprueba que el código recupera σ0 y que los IC quedan calibrados. | ≈ 1.3 h |
| 9 | `Rscript 93_incertidumbre.R` | Incertidumbre por píxel, calibración de los IC y ECE del Ising. Requiere los pasos 3 a 5. | < 1 min |
| 10 | `RSTUDIO_PANDOC=<ruta de pandoc> Rscript -e 'rmarkdown::render("informe/informe.Rmd")'` | Genera el informe en PDF. Las tablas y cifras se leen de `output/*.rds`. | minutos |

Notas:
- **Equivalencia del paquete:** `Rscript 90_equivalencia_paquete.R` (entre 10 y 70 min) comprueba que los muestreadores del paquete dan cadenas idénticas bit a bit al código anterior y a las guardadas en `output/`. Necesita la copia local del código anterior (`.refs/codigo_original/`, no versionada). El resultado de la última comprobación está en `output/equivalencia_paquete.rds`.
- **Pasos 3 a 5 de una vez:** `Rscript 99_ejecutar.R`, sin argumentos, los corre en ese orden.
- **Solo un nivel:** se puede correr un nivel con `Rscript 99_ejecutar.R ising rho05` o `Rscript 99_ejecutar.R rgb sig20`.
- **Regenerar solo las figuras, sin MCMC:** `Rscript 99_ejecutar.R figuras`, `gmrf_figuras` o `rgb_figuras`.
- **Corrida RGB interrumpida:** basta con volver a lanzar `Rscript 99_ejecutar.R rgb`. Cada cadena continúa desde su último checkpoint en `output/ckpt/` y el resultado es idéntico al de una corrida sin cortes.
- **Pandoc:** fuera de RStudio, R no encuentra pandoc. Con RStudio instalado en Linux suele estar en `/usr/lib/rstudio/resources/app/bin/quarto/bin/tools/x86_64`. También se puede usar *Knit* desde RStudio.
- **Tiempos:** son los observados en 12 núcleos y dependen de la máquina. En corridas largas conviene evitar que el equipo se suspenda, por ejemplo con `systemd-inhibit --what=sleep:idle`.

### Pilotos (opcionales, documentan cómo se eligió la configuración)

| Script | Qué decidió |
|:--|:--|
| `98_piloto_ising_K.R` | K = 300 barridos para el intercambio, con un criterio declarado antes de correr. `Rscript 98_piloto_ising_K.R 300 1000` corre la ampliación de la malla. Sale en `output/ising_sensK*.rds`. |
| `97_piloto_gmrf.R` | n_iter y burn del GMRF en grises. |
| `95_piloto_rgb.R` | n_iter y burn del GMRF RGB. |

### Documentos de teoría

- `teoria.tex`: derivación de las posteriores conjuntas y de las condicionales completas de los tres modelos.
- `teoria_respuestas.tex`: respuestas conceptuales sobre Z(β), el algoritmo de intercambio, |Q| y |I_P + λL|.
- `teoria_pdf.Rmd` → `teoria_pdf.pdf` (ambos documentos) y `teoria_respuesta.Rmd` → `teoria_respuesta.pdf` (solo las respuestas). Se renderizan igual que el informe.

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
├── imagenes/                  imágenes de referencia (128 × 128)
├── restauraBayes/             paquete de R con todo el código de los modelos
│   ├── R/                     grafo, Ising, GMRF grises, GMRF RGB e interfaz (contaminar, restaurar, evaluar)
│   ├── src/                   barridos de Gibbs en C++ (ising.cpp, gmrf.cpp, gmrf_rgb.cpp)
│   └── tests/                 pruebas (testthat)
├── 01_grafo.R … 04_gmrf_rgb.R cargan el paquete (library(restauraBayes)); se conservan por compatibilidad
├── 90_equivalencia_paquete.R  prueba de equivalencia bit a bit paquete frente al código anterior
├── 99_ejecutar.R              configuración declarada y ejecución de todos los escenarios
├── 00_exploracion.R           exploración de las imágenes
├── 92_sintetico_gmrf.R        prueba con datos sintéticos (GMRF en grises)
├── 93_incertidumbre.R         incertidumbre por píxel y calibración de los IC
├── 94_…, 96_…                 verificación con la verosimilitud marginal (RGB y grises)
├── 95_…, 97_…, 98_…           pilotos (iteraciones y K)
├── teoria.tex, teoria_respuestas.tex
├── output/                    resultados .rds (se generan; no están en el repositorio)
├── figuras/                   figuras del informe
└── informe/                   informe.Rmd, tablas.R, referencias.bib y el PDF final
```

`02_ising_experimento.R` y `scripts01_exploracion.R` son exploraciones iniciales de los autores, con otra semilla. No forman parte de los resultados del informe.

## Autores

Melissa Chaves Beltrán y Owen Deybis Ortiz Velasquez, estudiantes de Estadística, Universidad Nacional de Colombia.
