# Notas para el informe — Modelo de Ising

Insumo para `latex-reporter`. Resultados aprobados por `bayesian-auditor` (corrida K = 300, 2026-11-27).
Fuentes: `output/ising_rho{05,10,20}.rds`, `output/ising_metricas.rds`, `output/ising_sensK{,300,1000}.rds`,
`output/*_K100.rds` (sensibilidad), `output/ising_beta_fijo.rds`, `output/sessionInfo.txt`.

## 1. Configuración declarada
- Imagen `horse` 128×128 (P = 16 384, 32 512 aristas); 0 (negro) → +1, 1 (blanco) → −1.
- Ruido: una realización por escenario, semillas declaradas de antemano: ρ0 = 0.05 → 2051, 0.10 → 2101, 0.20 → 2201.
- Previas: β ~ G(2, 2) (tasa), ρ ~ Beta(1, 1) truncada en (0, ½).
- 3 cadenas (seeds 1–3), β0 ∈ {0.3, 0.8, 1.2}, x inicial = y.
  - ρ_ini ∈ {0.25, 0.45} en las cadenas 2 y 3.
  - En la cadena 1, ρ_ini = 0.06 para ρ0 = 0.05 y 0.05 para ρ0 = 0.10 y 0.20 (`rho_ini_cad1 = c(0.06, 0.05, 0.05)` en `30_ejecutar.R`).
- **Repetición de ρ0 = 0.05 con ρ_ini = 0.06 (2026-11-28; auditada y APROBADA):** el inicio original de 0.05 coincidía con ρ0, lo que contradice la regla 2.
  - Las cadenas 2 y 3 son bit a bit idénticas.
  - La cadena 1 difiere solo en RHO y S de las iteraciones 1–19. Desde la iteración 20 se acopla exactamente con la anterior: con números aleatorios comunes, ρ | x no depende del ρ previo.
  - Todo lo posterior al burn es idéntico a `output/ising_rho05_rhoini005.rds`.
  - **Para el informe:** presentarla como evidencia de insensibilidad al inicio, no como una corrida con resultados distintos.
- Gibbs por tablero de ajedrez (vectorizado en R) para x; ρ por inversión de la Beta truncada (escala log); β por exchange aproximado.
- δ adaptativo solo en el calentamiento (objetivo 20–40 %), fijo después; aceptación reportada post-calentamiento.
- K = 300, n_iter = 12 000, burn = 2 000 (10 000 post-calentamiento por cadena).

## 2. Elección de K (declarar la desviación del protocolo)
- Criterio declarado antes de correr (ρ0 = 0.10, una cadena): menor K tal que, frente al K siguiente, Δ media β < 2 %, Δ cada límite del IC 95 % < 3 % y Δ aceptación < 0.10.
- Grilla original K = 10/30/100: ningún par cumplió. La regla de respaldo ("el mayor K") habría dado K = 100.
- **Se amplió la grilla con K = 300 y 1000** sin usar la imagen original (solo β y aceptación). Esto es una desviación del protocolo original y debe declararse explícitamente.
- Media de β: 0.605 / 0.547 / 0.523 / 0.512 / 0.504 (K = 10/30/100/300/1000). Solo 300 vs 1000 cumple (Δ media 1.44 %, límites 1.49 % / 1.24 %, Δ aceptación 0.019).
- **Sesgo residual:** la diferencia 300 vs 1000 (≈ 0.007) es ~10 veces el error Monte Carlo, ≈ mitad del semiancho del IC de β. Por extrapolación β con K = 300 sobrestima el límite en ~2–3 %. Los IC de β son condicionales a la aproximación con K = 300.
- Sensibilidad K = 100 vs 300 (en `*_K100.rds`): β baja 0.008–0.014, ρ ~0.002, la proporción recuperada prácticamente no cambia.

## 3. Resultados (K = 300, 3 cadenas combinadas)
| | ρ0 = 0.05 | ρ0 = 0.10 | ρ0 = 0.20 |
|:--|:--|:--|:--|
| β media (IC 95 %) | 0.5325 (0.5183, 0.5480) | 0.5122 (0.4987, 0.5264) | 0.4869 (0.4741, 0.5008) |
| ρ media (IC 95 %) | 0.0307 (0.0268, 0.0347) | 0.0755 (0.0700, 0.0812) | 0.1758 (0.1679, 0.1839) |
| Aceptación β (por cadena) | 0.28 / 0.28 / 0.27 | 0.29 / 0.33 / 0.32 | 0.24 / 0.29 / 0.36 |
| R-hat máx (cota sup.) | 1.004 (1.013) | 1.001 (1.002) | 1.003 (1.010) |
| ESS β total [por cadena] | 1318 [453/420/445] | 1244 [412/434/399] | 907 [275/284/348] |
| ESS ρ / S total | 3802 / 2227 | 4243 / 1911 | 3232 / 1132 |
| Proporción recuperada | 0.9863 | 0.9835 | 0.9764 |
| Referencia mean(y == x0) | 0.9507 | 0.9001 | 0.7963 |
| Proporción realmente contaminada c | 0.0493 | 0.0999 | 0.2037 |

- Reportar el ESS de β por cadena junto al total (en ρ0 = 0.20 queda < 400 por cadena; el total ≥ 900).
- Calidad monótona con el ruido; β̂ decrece con ρ0.

## 4. Convergencia
- Con el mismo criterio que los GMRF (ESS combinado ≥ 400 y cota superior de R-hat < 1.05), el Ising cumple en los 3 escenarios.
  - En ρ0 = 0.05: ESS de β, ρ y S = 1318, 3802 y 2227; cota superior de R-hat ≤ 1.013; Geweke |z| ≤ 1.40; aceptación del exchange 0.27–0.28.
  - El auditor observa que `30_ejecutar.R` no declara explícitamente un criterio de convergencia para el Ising. **Pendiente:** escribirlo con la misma regla.
- burn = 2000 elegido porque con burn = 1000 una cadena tuvo Geweke alto (diagnóstico, no la verdad).
- Geweke de la cadena 1, ρ0 = 0.20: |z| = 2.30 / 2.05 / 2.16 (β, ρ, S). Dictamen del auditor: **fluctuación, no falta de convergencia** — solo el primer bloque de 1000 iteraciones queda algo bajo; sin él z = 0.15; sin tendencia; β y S muy correlacionados (cor = 0.78), ~9 pruebas efectivas → P(algún |z| ≥ 2.3) ≈ 0.18; R-hat ≤ 1.003. Basta mencionarlo.

## 5. Subestimación de ρ (discutir; no se ajustó nada en función de esto)
- Los IC 95 % de ρ excluyen ρ0 y la proporción realmente contaminada en los tres escenarios.
- Descomposición (evaluación a posteriori): c − E[a] + E[b] = media posterior de ρ **a 4 decimales** (diferencia < 1e-4, del orden de 1/P), con a = ruido conservado por la muestra y b = errores introducidos.
  - ρ0 = 0.05: c 0.0493, E[a] 0.0210, E[b] 0.0024
  - ρ0 = 0.10: c 0.0999, E[a] 0.0309, E[b] 0.0065
  - ρ0 = 0.20: c 0.2037, E[a] 0.0471, E[b] 0.0192
- Entre el 31 % y el 43 % de los píxeles contaminados permanecen iguales a y en cada muestra posterior.
- S por arista: media de las muestras 0.872 / 0.848 / 0.808 vs S(x̂) 0.910 / 0.915 / 0.924 → x̂ (moda marginal) es más suave que cada muestra.

Párrafo redactable (bayesian-theorist, actualizar cifras a K = 300):
> La media posterior de ρ (0.031, 0.076 y 0.176) quedó por debajo tanto de ρ0 como de la proporción de píxeles efectivamente contaminados en cada realización (4.9 %, 10.0 % y 20.4 %), y los intervalos de 95 % no los contienen. Esto se explica por la condicional completa de ρ (teoría, sección "Condicional completa de ρ"): ρ | x, y es una Beta truncada cuyos parámetros cuentan las discrepancias #{x ≠ y}, de modo que con P = 16 384 la posterior de ρ reproduce casi exactamente la proporción de discrepancias de cada muestra x^(t). Aunque la imagen restaurada por moda marginal falla solo en 1.4–2.4 % de los píxeles, cada muestra individual conserva una fracción apreciable de los píxeles ruidosos (por ejemplo, un píxel ruidoso aislado en una región homogénea sigue a y con probabilidad ≈ 0.16 con β ≈ 0.52 y ρ ≈ 0.08), lo que reduce #{x ≠ y} y, con ello, ρ. El fenómeno refleja la confusión entre β y ρ: la rugosidad de y puede atribuirse a una imagen rugosa con poco ruido o a una imagen suave con mucho ruido, y la previa de Ising con β moderado, cercano al valor crítico, considera típicas imágenes con más fluctuaciones finas que la imagen real. El sesgo no proviene de la aproximación del algoritmo de intercambio: al aumentar K, β y ρ disminuyen juntos, lo que indica que el algoritmo exacto subestimaría ρ en igual o mayor medida. Ni los hiperparámetros ni K se modificaron a la vista de estos resultados; la discrepancia se reporta como una limitación del modelo de Ising con un único β para imágenes naturales.

## 6. Exchange aproximado y dirección del sesgo de β
- La imagen auxiliar x* arranca desde el x actual (double Metropolis–Hastings, Liang 2010): el exchange es aproximado para todo K finito.
- Rechazar β* ≤ 0 sin re-muestrear conserva la simetría de la propuesta (no requiere corrección de Hastings).

Párrafo redactable (bayesian-theorist, actualizar cifras):
> Con un número finito K de barridos, la imagen auxiliar x* no proviene exactamente de p(·|β*), sino de la ley de K pasos de Gibbs iniciados en la imagen actual x (variante "doble Metropolis–Hastings", Liang, 2010). En consecuencia, Z(β*)/Z(β) solo se cancela de forma aproximada y la distribución estacionaria de la cadena difiere de la posterior. Como β̂ se ubica en el régimen ordenado (β > 0.44), donde el equilibrio sin datos es casi una sola fase, una x* iniciada en x conserva durante pocos barridos las fronteras macroscópicas de la imagen; ello subestima S(x*), sobrestima S(x) − S(x*) y favorece aceptar valores mayores de β. Esto concuerda con el análisis de sensibilidad declarado: la media posterior de β disminuye de 0.605 (K = 10) a 0.512 (K = 300) y 0.504 (K = 1000), mientras que ρ apenas cambia y la proporción de píxeles recuperados es prácticamente la misma. Por ello las conclusiones sobre la restauración son robustas a K, pero la estimación de β debe interpretarse como una cota superior aproximada del valor que daría el algoritmo exacto.

- El argumento de dirección del sesgo es cualitativo. Verificar antes de citar cifras aproximadas como la correlación entre vecinos del Ising (~0.87–0.89 en la red infinita).

## 7. Influencia de β (punto 4 del caso) — solo ilustración
- Gibbs con β fijo y ρ fijo en su media (ρ0 = 0.10): β = 0.200 / 0.512 / 1.000 → recuperada 0.9001 / 0.9833 / 0.9923.
- **Aclarar en el texto que esto no se usó para elegir β** (hacerlo sería una fuga). Puede comentarse como indicio de desajuste del modelo de Ising para esta imagen: el β posterior no es el que maximiza la restauración.

## 8. Referencias a citar
Møller et al. (2006); Murray, Ghahramani y MacKay (2006); Liang (2010); opcional Alquier et al. (2016).

## 9. Pendiente para los autores
- Figuras `figuras/ising_original.png`, `ising_contaminada.png`, `ising_restaurada.png` provienen de `02_ising_experimento.R` (semilla 123): no usarlas en el informe; moverlas o marcarlas como exploratorias.
- Figuras válidas: `figuras/ising_comparacion.png`, `ising_pi.png`, `ising_trazas_rho{05,10,20}.png`, `ising_beta_fijo.png`.
