# BayesProject — Restauración bayesiana de imágenes

Caso de estudio de Estadística Bayesiana (UNAL, prof. Juan Sosa). Autores: Melissa Chaves Beltrán y Owen Deybis Ortiz Velasquez.
Enunciado: `caso.Rmd`. Teoría ya derivada: `teoria.tex` (posteriores conjuntas y condicionales completas de los 3 modelos).

## Reglas críticas (aplican a Claude y a TODOS los subagentes)
1. **Git:** NUNCA ejecutar `git commit`, `git push`, `git add`, `git reset`, `git rebase` ni similares, ni añadir firmas `Co-Authored-By`. Los autores hacen todos los commits a mano. Un hook (`.claude/hooks/bloquear-git.sh`) bloquea solo commit/push; los demás comandos de git quedan prohibidos por esta regla aunque el hook no los detenga.
2. **Verdad conocida:** las imágenes originales (`horse_binaria.png`, `camera_grises.png`, `astronaut_rgb.png`) solo se usan para (a) generar la contaminación y (b) calcular errores (proporción recuperada, MSE, SNR). **Nunca** para elegir hiperparámetros, valores iniciales, δ², K, iteraciones ni la realización del ruido. Tampoco se usan los valores verdaderos de la simulación (ρ0, σ0, σ0²I_3) como valores iniciales o hiperparámetros.
3. **Ruido:** una sola realización por escenario con semilla fija declarada de antemano en `30_ejecutar.R`; prohibido probar varias semillas y quedarse con la mejor. Semillas declaradas y usadas (no cambiarlas: sería otra realización del ruido):
   - `seed_ruido` por modelo y nivel (0.05 / 0.10 / 0.20): Ising 2051 / 2101 / 2201; grises 3051 / 3101 / 3201; RGB 4051 / 4101 / 4201.
   - `seed_mcmc` = 1, 2, 3 (una por cadena, iguales en todos los escenarios y modelos).
   - Píxeles monitoreados (GMRF): esquinas, centro y 7 con semilla 4242.
4. **No recortar** `y` a [0,1] durante la inferencia; recortar solo al visualizar.
5. **Codificación binaria:** en `horse_binaria.png`, 0 (negro) → +1 y 1 (blanco) → −1. Así, π_i = Pr(X_i = +1 | y) es la probabilidad de negro.
6. **No re-derivar** lo que ya está en `teoria.tex`; citarlo por sección.
7. **Código eficiente y claro** comentado brevemente.
8. **Planear antes de ejecutar:** el Claude principal presenta el plan y pide aprobación antes de continuar. Los subagentes no pueden preguntar durante su trabajo: ejecutan la tarea encargada y reportan al final las decisiones que los autores deben revisar.

## Ahorro de tokens
- No leer `teoria.tex` completo (~62 KB): usar `Grep` con el encabezado y leer solo ese bloque. Mapa de secciones:
  - Ising: `\section{Imagen binaria` → condicionales `X_i` (σ(η_i), η_i = 2βS_i + y_i log((1-ρ)/ρ)), `\rho` (Beta truncada), `\beta`.
  - GMRF grises: `\section{Escala de grises` → `X_i ~ N(m_i, v_i)`, `\sigma^2` (IG), `\mu` (N), `\tau`, `\lambda` (MH, usan log|Q|).
  - GMRF RGB: `\section{Imagen RGB` → `X_i ~ N_3(μ_i*, Σ_i*)`, `Σ` (IW_3), `μ` (N_3), `Ω` (W_3), `λ` (MH, usa log|I_P+λL|).
- `.refs/` es solo de consulta y está en `.gitignore`. En `.refs/the-bayesian-way` usar únicamente: `chap06/chap06_sec_6.6.R` (Gibbs + Wishart Inversa, `metricas_mcmc`, `calcular_rhat`), `chap10/chap10_ex_10.5.R` (MH), `chap14/dist_functions.cpp` y `chap14/cap14_seccion_14.5.R` (Rcpp, `tunning`, burn/thin).
- Leer `output/*.rds` con `readRDS` y resumir en consola; no volcar vectores de 16 384 elementos.

## Estructura (numerada en orden de ejecución; la decena es la etapa)
```
imagenes/                     PNG originales (caso.Rmd los busca aquí)
01_grafo.R                    grafo 4-vecinos, A, D, L=D-A (Matrix), vectorización, preparar_vecinos, lapply_paralelo
02_exploracion.R              exploración de las imágenes
03_ising.R                    Ising: Gibbs (tablero de ajedrez) + exchange aproximado      } 03-05: solo funciones
04_gmrf_grises.R              GMRF univariado: Gibbs + MH(τ, λ) con Cholesky disperso      } (se cargan con source)
05_gmrf_rgb.R                 GMRF multivariado: Gibbs + MH(λ), Wishart / Wishart Inversa  }
10_verificar_codigo.R         verifica los barridos en R (sin Rcpp), los MCMC y los tiempos
20_piloto_ising_K.R           piloto: sensibilidad a K
21_piloto_gmrf.R / 22_piloto_rgb.R   pilotos: n_iter y burn
30_ejecutar.R                 semillas declaradas; corre los escenarios ρ0, σ0 ∈ {0.05, 0.10, 0.20} (ising | gmrf | rgb)
40_incertidumbre.R            incertidumbre por píxel (lee output de 30)
41_sintetico_gmrf.R           prueba sintética (lee output/incertidumbre.rds de 40)
42_verificar_marginal_gmrf.R / 43_verificar_marginal_rgb.R   verificación con la marginal
output/*.rds         resultados (ignorados por git), incluido ising_sensK.rds (sensibilidad a K = 10, 30, 100)
figuras/             PNG para informe y README
informe/             LaTeX final
```

## Convenciones de código (estilo de Juan Sosa)
- Encabezados `# Sección ----------`, sangría de 5 espacios en el código nuevo (no reformatear los scripts existentes de los autores), argumentos con nombre, `set.seed(seed)` dentro de cada función MCMC.
- Cadenas en mayúscula (`BETA`, `RHO`, `SIGMA`), contadores `acept`, MH en escala log: `log(runif(1)) <= min(0, log_r)`.
- Prefijo explícito `coda::`, `Matrix::`. Diagnósticos: `coda::effectiveSize`, EEMC, CVMC, `coda::gelman.diag` con ≥ 3 cadenas.
- Orden de píxeles: por columnas (`as.vector`), igual en todo el código. Todo el MCMC es R puro (sin Rcpp): barridos vectorizados por color del tablero con `preparar_vecinos()` de `01_grafo.R`; paralelización con `lapply_paralelo()` (funciona en Windows).

## Subagentes (`.claude/agents/`)
| Agente | Uso |
|:--|:--|
| `bayesian-theorist` | Respuestas conceptuales (Z(β), exchange y K finito, \|Q\|, \|I_P+λL\|) en `teoria_respuestas.tex` y correspondencia ecuación ↔ código |
| `mcmc-coder` | Implementación en R (sin Rcpp), escenarios, sensibilidad a K y `output/*.rds` |
| `bayesian-auditor` | Auditoría de fugas, codificación, convergencia y métricas (solo lectura) |
| `latex-reporter` | Informe APA final en R Markdown (`informe/informe.Rmd` → PDF; tablas desde `output/*.rds`), con figuras de exploración y de los 3 escenarios |

Flujo típico: theorist → coder → auditor → (correcciones) → reporter. Modificar un agente: `/ajustar-agente <nombre> <cambio>`.
