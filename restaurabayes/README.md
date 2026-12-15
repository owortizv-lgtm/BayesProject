# restaurabayes

Librería de R para restaurar imágenes contaminadas con ruido mediante modelos bayesianos espaciales y MCMC. El modelo se elige según el tipo de imagen:

| Imagen | Modelo | Algoritmo |
|:--|:--|:--|
| Binaria | Ising | Gibbs por tablero de ajedrez e intercambio aproximado para β |
| Escala de grises | Campo gaussiano de Markov (GMRF) | Gibbs y Metropolis-Hastings para τ y λ |
| RGB | GMRF multivariado | Gibbs, Metropolis-Hastings para λ y movimiento de escala (λ, Ω) |

Empaqueta el código del caso de estudio de Melissa Chaves y Owen Ortiz (Estadística Bayesiana, UNAL). Las distribuciones condicionales están derivadas en los apéndices A a D del [informe final](../informe/bayes%20-%20caso%20de%20estudio%20-%20melissa%20chaves%20-%20owen%20ortiz.pdf).

## Instalación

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

Funciona en Windows, macOS y Linux y no necesita compilador propio: todo el código es R. Requiere R ≥ 4.1 y `Matrix` ≥ 1.6-0. En Linux, el paquete `png` necesita la biblioteca del sistema `libpng-dev` (`sudo apt install libpng-dev` en Debian y Ubuntu).

## Ejemplo

```r
library(restaurabayes)
img <- leer_imagen(system.file("extdata", "horse_binaria.png", package = "restaurabayes"), tipo = "binaria")
y   <- contaminar(img, nivel = 0.10, semilla = 2101)
fit <- restaurar(y, control = control_mcmc(n_iter = 1000, n_burn = 200, K = 100))  # menos iteraciones que el informe
plot(fit, original = img)
evaluar(fit, original = img)
```

Este ejemplo tarda unos 5 minutos (menos con `paralelo = TRUE` dentro de `control_mcmc()`). El 98.5 % de los píxeles de la imagen restaurada coincide con la original, frente al 90.0 % de la contaminada.

**El ejemplo usa menos iteraciones que el informe**, para que sea rápido:

| Por cadena | Ejemplo | Informe (Ising) |
|:--|:--|:--|
| Iteraciones totales (`n_iter`) | 1 000 | 12 000 |
| Calentamiento, se descartan (`n_burn`) | 200 | 2 000 |
| Iteraciones usadas para restaurar (`n_iter - n_burn`) | 800 | 10 000 |
| Barridos de la imagen auxiliar en cada iteración (`K`) | 100 | 300 |

El total ya incluye el calentamiento. Como se corren 3 cadenas, la restauración del informe usa 3 × 10 000 = 30 000 iteraciones, y la del ejemplo, 3 × 800 = 2 400. El ejemplo no sirve para sacar conclusiones: `print(fit)` avisa que todavía no cumple el criterio de convergencia. Para usar los valores del informe basta con `restaurar(y)`; revise después la convergencia con `print(fit)`. Los valores de grises y RGB están en [Parámetros de ejecución](#parámetros-de-ejecución-control_mcmc).

Para probar solo que la instalación funciona, bastan unos segundos con `control_mcmc(n_iter = 200, n_burn = 100, K = 20)`.

Otras dos imágenes de ejemplo vienen en el paquete: `camera_grises.png` (`tipo = "grises"`) y `astronaut_rgb.png` (`tipo = "rgb"`).

## Con su propia imagen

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
- `leer_imagen()` también acepta una URL.

## Funciones

| Función | Uso |
|:--|:--|
| `leer_imagen()`, `como_imagen()` | Leer un PNG (ruta o URL) o convertir una matriz |
| `contaminar()` | Agregar ruido con una semilla declarada |
| `restaurar()` | Ajustar el modelo; no recibe la imagen original |
| `hiper_ising()`, `hiper_gmrf()`, `hiper_rgb()` | Hiperparámetros |
| `control_mcmc()`, `valores_iniciales()` | Ejecución del MCMC e inicios de las cadenas |
| `plot()`, `print()` | Imágenes, trazas, resumen posterior y convergencia |
| `evaluar()` | Errores frente a la imagen original |
| `as.array()` | Pasar una imagen a `png::writePNG()` |

## Parámetros de ejecución (`control_mcmc()`)

| Argumento | Significado | Ising | Grises | RGB |
|:--|:--|:--|:--|:--|
| `n_iter` | Iteraciones por cadena | 12 000 | 30 000 | 100 000 (el proyecto usó 300 000 con σ₀ = 0.20) |
| `n_burn` | Calentamiento | 2 000 | 1 000 | 2 000 |
| `n_thin` | Adelgazamiento de las cadenas guardadas | 1 | 1 | 1 |
| `n_cadenas` | Número de cadenas | 3 | 3 | 3 |
| `K` | Barridos del intercambio | 300 | no aplica | no aplica |
| `paso_ini` | Pasos iniciales de las propuestas | 0.05 (β) | 0.5 (τ, λ) | 0.5 (λ, escala) |
| `rango_acept` | Rango objetivo de aceptación | 0.20–0.40 | 0.25–0.45 | 0.25–0.50 |
| `paralelo`, `n_nucleos` | Correr las cadenas a la vez | `FALSE` | `FALSE` | `FALSE` |

Los valores por defecto no garantizan la convergencia. El proyecto usó como criterio un tamaño efectivo (ESS) de al menos 400 y una cota superior del R-hat menor que 1.05:

- En grises con σ₀ = 0.05, 30 000 iteraciones dieron un ESS de 394.6 para σ², por debajo de 400.
- En RGB con σ₀ = 0.20, 100 000 iteraciones no bastaron y se usaron 300 000.

Si `print(fit)` dice que el criterio no se cumple, aumente `n_iter`. En Ising, el ESS y el R-hat no miden el sesgo del intercambio aproximado, que depende de `K`.

Los pasos se calibran en lotes de 50 iteraciones de calentamiento, así que con `n_burn < 50` no hay calibración.

## Hiperparámetros

Los valores por defecto son los del proyecto.

| Modelo | Previa | Argumentos y valores por defecto |
|:--|:--|:--|
| Ising | β ~ G(a_β, b_β) | `a_beta = 2`, `b_beta = 2` |
| | ρ ~ Beta(a_ρ, b_ρ) truncada en (0, ½) | `a_rho = 1`, `b_rho = 1` |
| Grises | σ² ~ IG(a_σ, b_σ) | `a_sigma = 1`, `b_sigma = 0.01` |
| | μ ~ N(m_μ, s²_μ) | `m_mu = 0.5`, `s2_mu = 1` |
| | τ ~ G(a_τ, b_τ) | `a_tau = 1`, `b_tau = 0.1` |
| | λ ~ G(a_λ, b_λ) | `a_lambda = 1`, `b_lambda = 0.01` |
| RGB | Σ ~ IW₃(ν_ε, S_ε) | `nu_sigma = 5`, `S_sigma = 0.005` (por I₃) |
| | μ ~ N₃(m_μ, V_μ) | `m_mu = 0.5`, `V_mu = 1` (por I₃) |
| | Ω ~ W₃(ν_Ω, S_Ω) | `nu_omega = 4`, `S_omega = 1` (por I₃) |
| | λ ~ G(a_λ, b_λ) | `a_lambda = 1`, `b_lambda = 1e-4` |

La imagen original no debe usarse para elegir hiperparámetros, `K`, iteraciones ni semillas.

## Tiempos aproximados

Estimados a partir de corridas de 40 a 300 iteraciones en una imagen de 128 × 128 y un equipo de 12 hilos:

| Modelo | Segundos por iteración | Una cadena con los valores por defecto |
|:--|:--|:--|
| Ising (K = 300) | 0.27–0.34 | alrededor de 1 h |
| Grises | 0.06–0.07 | de 30 a 40 min |
| RGB | alrededor de 0.08 | de 2 h a 2 h 20 min (unas 7 h con 300 000 iteraciones) |

En secuencial, las 3 cadenas tardan el triple. Con `paralelo = TRUE` y al menos 3 núcleos libres, las 3 tardan casi lo mismo que una. En Ising, el tiempo crece casi en proporción a `K`.

## Reproducibilidad

- La cadena c usa la semilla `semilla + c`. El resultado es idéntico en secuencial o en paralelo, con o sin barra de avance, y no depende del `RNGkind()` del usuario.
- En la misma máquina, los resultados son idénticos a los de los scripts originales. Entre sistemas operativos pueden diferir en los últimos decimales.
- En paralelo, en Windows se muestra una sola barra con el porcentaje de cada cadena, y en Linux y macOS un contador de cadenas terminadas.
- Las pruebas de equivalencia necesitan los scripts originales del repositorio. Si el paquete se prueba fuera de él, hay que definir la variable de entorno `RESTAURABAYES_ORIG` con su ruta; si no se encuentran, esas pruebas se omiten.

- En macOS, `paralelo = TRUE` usa procesos bifurcados (`fork`), que pueden ser inestables dentro de RStudio. Si falla, use la terminal o `paralelo = FALSE`.

## Licencia

MIT; ver [`LICENSE`](LICENSE). Las imágenes de ejemplo provienen de [`skimage.data`](https://scikit-image.org/docs/stable/api/skimage.data.html), redimensionadas a 128 × 128.
