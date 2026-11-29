# restauraBayes

Restauración bayesiana de imágenes con campos aleatorios de Markov en una grilla de 4 vecinos:

| Imagen | Modelo | Algoritmo |
|:--|:--|:--|
| Binaria (±1) | Ising con ruido de inversión de signo `rho` | Gibbs por tablero de ajedrez (C++) + Beta truncada para `rho` + *exchange* aproximado para `beta` (`K` barridos auxiliares) |
| Escala de grises | GMRF gaussiano, `Q = tau I + lambda L` | Gibbs por tablero (C++) + MH en escala log para `tau` y `lambda` con Cholesky disperso (`Matrix`) |
| RGB | GMRF multivariado, `Q = (I + lambda L) ⊗ Omega` | Gibbs (C++) con Wishart / Wishart Inversa + MH para `lambda` + movimiento de escala `(lambda, Omega)` |

Las condicionales completas están derivadas en `teoria.tex` del proyecto. El paquete es la única fuente del
código de los modelos del caso de estudio. Con las mismas semillas e inicios, produce cadenas idénticas bit a bit
a las del código con el que se obtuvieron los resultados del informe (comprobado en `90_equivalencia_paquete.R`,
en la raíz del proyecto: muestreadores frente al código anterior, reanudación desde checkpoint y primeras 200
iteraciones de `ising_rho10`, `gmrf_sig10` y `rgb_sig05`).

Autores: Melissa Chaves Beltrán y Owen Deybis Ortiz Velasquez. Licencia MIT.

> Nota: el correo del mantenedor en `DESCRIPTION` (`pendiente@reemplazar.invalid`) es provisional;
> reemplazar el correo del mantenedor antes de publicar.

## Instalación

Desde GitHub (subcarpeta del repositorio del proyecto):

```r
# install.packages("remotes")
remotes::install_github("<usuario>/BayesProject", subdir = "restauraBayes")
```

Desde una copia local del proyecto (en la raíz):

```r
devtools::install("restauraBayes")
# o, en la terminal: R CMD INSTALL restauraBayes
```

Necesita un compilador de C++ (Rtools en Windows).

## Ejemplo completo

```r
library(restauraBayes)

# 1. Leer la imagen. La binaria se codifica 0 (negro) -> +1, 1 (blanco) -> -1.
ruta <- system.file("extdata", "figura_binaria.png", package = "restauraBayes")
img  <- leer_imagen(ruta)
img
#> <imagen binaria 16 x 16>

# 2. Contaminar: una sola realización con semilla declarada de antemano.
y <- contaminar(img, nivel = 0.10, semilla = 2101)

# 3. Restaurar: 3 cadenas (semillas 1, 2, 3), hiperparámetros e inicios del proyecto.
#    Antes de empezar se estima el tiempo; la barra muestra iteración, % y tiempo restante.
fit <- restaurar(y, n_iter = 2000, burn = 500, K = 30)
fit
summary(fit)          # media, IC 95 %, ESS, R-hat (punto y cota superior), aceptación
plot(fit)             # contaminada | restaurada | mapa de pi_i

# 4. Evaluar frente a la original. Aparte de contaminar(), evaluar() es la única función de la
#    interfaz que recibe la imagen original; ninguna función de inferencia (restaurar, mcmc_*,
#    hiper_por_defecto, inicios_por_defecto) la recibe.
evaluar(fit, img)
#>  prop_recuperada     referencia_y
```

Escala de grises y RGB funcionan igual (`modelo = "auto"` elige el modelo según el tipo de imagen):

```r
gr  <- leer_imagen(system.file("extdata", "figura_grises.png", package = "restauraBayes"))
fit <- restaurar(contaminar(gr, nivel = 0.10, semilla = 3101), n_iter = 3000, burn = 500)
evaluar(fit, gr)      # MSE y SNR de la restaurada y de y

rgb <- leer_imagen(system.file("extdata", "figura_rgb.png", package = "restauraBayes"))
fit <- restaurar(contaminar(rgb, nivel = 0.10, semilla = 4101), n_iter = 3000, burn = 500,
                 ckpt = file.path(tempdir(), "rgb"))   # puntos de control opcionales
evaluar(fit, rgb)     # MSE y SNR global y por canal
```

## Configuración del caso de estudio

`hiper_por_defecto()` e `inicios_por_defecto()` devuelven los valores declarados en `99_ejecutar.R`
(ninguno depende de la imagen original ni del nivel de ruido verdadero). Las corridas del informe usaron:

| Modelo | `n_iter` | `burn` | Otros |
|:--|--:|--:|:--|
| Ising | 12 000 | 2 000 | `K = 300` |
| GMRF grises | 30 000 | 1 000 | |
| GMRF RGB | 100 000 (300 000 con `sigma0 = 0.20`) | 2 000 | |

## Reproducibilidad

* Cada cadena llama a `set.seed(semilla)` al empezar; los barridos en C++ usan el RNG de R.
* La barra de progreso y la estimación de tiempo no consumen números aleatorios: `progreso = FALSE` da
  exactamente las mismas cadenas.
* En paralelo (no en Windows) la cadena 1 corre en el proceso principal y muestra la barra; las demás corren en
  procesos hijos. En Windows las cadenas corren en secuencia.
* Aparte de `contaminar()`, `evaluar()` es la única función de la interfaz que recibe la imagen original;
  ninguna función de inferencia (`restaurar`, `mcmc_*`, `hiper_por_defecto`, `inicios_por_defecto`) la recibe.
  La original nunca se usa para elegir hiperparámetros, inicios, pasos, `K` o el número de iteraciones.
* Inicios por defecto del Ising: `rho_ini = (0.06, 0.25, 0.45)`, que no coinciden con ningún `rho0`. Las
  corridas del informe usaron `rho_ini = 0.05` en la cadena 1 para `rho0 = 0.10` y `0.20` (y 0.06 para
  `rho0 = 0.05`); para reproducirlas exactamente, pase `inicios` (ver `?inicios_por_defecto`).
* `restaurar()` deja modificado el RNG global: la cadena 1 corre en el proceso principal con `set.seed`.

## Funciones de bajo nivel

`mcmc_ising()`, `mcmc_gmrf()`, `mcmc_rgb()` (muestreadores), `construir_grafo()`, `barrido_ising()`,
`barrido_gmrf()`, `barrido_gmrf_rgb()` (C++), `diagnosticos_*()`, `combinar_cadenas_*()`, `metricas_*()`,
`media_condicional_*()`, `gibbs_ising_fijo()`, `descomponer_rho()` y `theta_plugin_rgb()`, entre otras
(ver `help(package = "restauraBayes")`).
