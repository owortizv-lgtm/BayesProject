# Notas para el informe — GMRF en escala de grises

Insumo para `latex-reporter`. Resultados aprobados por `bayesian-auditor` (corrida n_iter = 30 000, 2026-11-27).
Fuentes: `output/gmrf_sig{05,10,20}.rds`, `output/gmrf_metricas.rds`, `output/gmrf_marginal.rds`,
`output/gmrf_lambda_fijo.rds`, `output/*_n10k.rds` (corrida previa, sensibilidad), `output/sessionInfo.txt`.

## 1. Configuración declarada
- Imagen `camera` 128×128 (P = 16 384), intensidades en [0, 1]; y no se recorta en la inferencia ni en las métricas (solo al visualizar).
- Ruido: una realización por escenario, semillas declaradas: σ0 = 0.05 → 3051, 0.10 → 3101, 0.20 → 3201.
- Previas (escala de intensidades en [0, 1]; no usan σ0 ni la imagen original; iguales en los 3 escenarios):
  σ² ~ IG(1, 0.01); μ ~ N(0.5, 1); τ ~ G(1, 0.1) (tasa); λ ~ G(1, 0.01) (tasa).
- Muestreo (lo que exige el enunciado): Gibbs por tablero de ajedrez (vectorizado en R) para X_i ~ N(m_i, v_i) (teoría, condicional de X_i); Gibbs para σ² (IG) y μ (N); MH con caminata aleatoria en escala log para τ y λ (con jacobiano), pasos adaptados solo en el calentamiento (objetivo 25–45 %).
- log|Q|: Cholesky disperso con factorización simbólica de L reutilizada, Q = λ(L + (τ/λ)I) ⇒ log|Q| = P log λ + log|L + (τ/λ)I| (`Matrix::update`, `determinant(sqrt = FALSE)`). Verificado contra la fórmula analítica de los autovalores (error relativo ≤ 5e-14). Cero fallos de Cholesky.
- 3 cadenas (seeds 1–3), inicios dispersos: σ² ∈ {0.002, 0.02, 0.2} (ninguno coincide con σ0²), τ ∈ {0.1, 1, 10}, λ ∈ {10, 100, 1000}, μ ∈ {0.2, 0.5, 0.8}; x: y / y + N(0, 0.1²) / suavizado de y (media condicional con var(y), mean(y), τ = 1e-3, λ = 100; solo usa y).
- n_iter = 30 000, burn = 1 000. Justificación: peor ESS/iteración observado en la corrida previa (σ² en σ0 = 0.05).
- 12 píxeles monitoreados fijados de antemano por posición (4 esquinas, centro, 7 con semilla 4242).
- SNR = 10·log10(Σ x0² / Σ (x̂ − x0)²) en dB (el enunciado no la define: declararla).

## 2. Criterio de convergencia (declarado antes de correr) — declarar el incumplimiento
- Criterio: ESS combinado (3 cadenas) ≥ 400 y R-hat cota superior < 1.05 para σ², μ, τ, λ en los 3 escenarios.
- **Se cumple en 11 de 12 combinaciones. Única falta: σ² en σ0 = 0.05, ESS = 394.6** (por cadena 129 / 135 / 131). R-hat 1.002 (sup. 1.006). Decisión de los autores: aceptar la corrida y declararlo; la posterior de σ² está bien caracterizada (R-hat, coincidencia con la marginal).
- Historia: con n_iter = 10 000 el mismo parámetro tenía ESS 134 y R-hat sup. 1.18, y las 3 cadenas partían del mismo x = y. Se aumentaron iteraciones y se dispersaron los inicios; las estimaciones no cambiaron (σ² 2.811e-4 → 2.797e-4; MSE cambia < 0.015 dB en SNR).

| | ESS σ² | ESS μ | ESS τ | ESS λ | R-hat sup. máx. |
|:--|--:|--:|--:|--:|--:|
| σ0 = 0.05 | **394.6** | 84 870 | 14 790 | 3 861 | 1.006 |
| σ0 = 0.10 | 1 281 | 85 170 | 14 890 | 1 330 | 1.013 |
| σ0 = 0.20 | 1 724 | 83 850 | 14 680 | 793 | 1.003 |

- Aceptación MH: τ 0.31–0.44; λ 0.28–0.39.
- Geweke: 2 de 36 |z| > 1.96, ambos en λ con σ0 = 0.05 (cadena 2: −2.25; cadena 3: 3.00). Dictamen del auditor: fluctuación entre cadenas en sentidos opuestos, sin tendencia (medias por bloque 46.24–46.47, DE posterior 0.58); la cadena 3 parte de λ = 1000 con x suavizado y puede conservar un sesgo inicial residual ≤ 0.1 (≈ 0.2 DE). Mencionarlo como posible dependencia leve del inicio extremo, sin efecto en las estimaciones. Con 36 pruebas se esperan ~1.8 por azar.
- Causa de la mezcla lenta: σ² | x y λ | x están muy concentradas (CV ≈ 1 %) y σ² y λ están correlacionados en la posterior (0.38 / 0.82 / 0.66 en la moda), una cresta que el Gibbs componente a componente recorre despacio.

## 3. Resultados (3 cadenas × 29 000 iteraciones post-calentamiento)
| | σ0 = 0.05 | σ0 = 0.10 | σ0 = 0.20 |
|:--|:--|:--|:--|
| σ² media [IC 95 %] | 2.80e-4 [2.21e-4, 3.47e-4] | 5.03e-3 [4.54e-3, 5.52e-3] | 3.46e-2 [3.33e-2, 3.59e-2] |
| σ̂ = √E(σ²) vs σ0 | 0.0167 vs 0.05 | 0.0710 vs 0.10 | 0.1861 vs 0.20 |
| μ | 0.506 [−0.063, 1.078] | 0.505 [−0.042, 1.049] | 0.506 [−0.026, 1.032] |
| τ | 2.1e-3 [8.6e-5, 7.7e-3] | 2.4e-3 [9.4e-5, 8.7e-3] | 2.6e-3 [1.1e-4, 9.1e-3] |
| λ | 46.34 [45.21, 47.49] | 31.85 [30.00, 33.73] | 28.79 [26.21, 31.51] |
| MSE restaurada / MSE de y | 0.002318 / 0.002548 | 0.004698 / 0.010036 | 0.006034 / 0.040457 |
| SNR restaurada / SNR de y (dB) | 21.63 / 21.22 | 18.56 / 15.26 | 17.47 / 9.21 |
| Cobertura IC 95 % (12 píxeles) | 7/12 | 11/12 | 11/12 |

- La ganancia por dependencia espacial crece con el ruido: +0.41 dB, +3.30 dB, +8.26 dB. Responde directamente a la pregunta central del caso.
- μ y τ débilmente identificados (τ → 0, campo casi intrínseco): μ con IC ancho; no afectan a x̂. Reportarlo así, no como fallo.

## 4. Validación independiente con la posterior marginal (x integrado) — `42_verificar_marginal_gmrf.R`
- y | θ ~ N(μ1, Q⁻¹ + σ²I); log p(y | θ) con Woodbury y Cholesky disperso (verificado contra la normal densa: diferencia −5.3e-15). Usa solo y.
- Moda conjunta (optimizando log σ², log λ, log τ, μ) y marginales en grilla de (σ², λ) con τ, μ en la moda (**son marginales condicionales en τ, μ**; rotular así; ver pendiente).

| | σ² MCMC | σ² marginal | λ MCMC | λ marginal |
|:--|:--|:--|:--|:--|
| σ0 = 0.05 | 2.797e-4 | 2.806e-4 | 46.34 | 46.34 |
| σ0 = 0.10 | 5.034e-3 | 5.037e-3 | 31.85 | 31.86 |
| σ0 = 0.20 | 3.463e-2 | 3.463e-2 | 28.79 | 28.78 |

- Coinciden en media e IC hasta el tercer dígito; la posterior es unimodal. Con σ² fijado en σ0² la log-posterior baja 395 / 193 / 31.5 unidades (corrida previa): los datos descartan σ² = σ0². Figura: `figuras/gmrf_marginal.png`.
- Conclusión: **la subestimación de σ² es propiedad del modelo, no falla del MCMC.**

## 5. Subestimación de σ² (interpretar explícitamente; no se ajustó nada en función de esto)
Párrafo redactable (bayesian-theorist; ya confirmado por la validación marginal):
> La estimación posterior de la desviación del ruido es claramente inferior a la usada para contaminar cuando el ruido es débil (σ̂ ≈ 0.017 frente a σ0 = 0.05), y la discrepancia disminuye al aumentar σ0 (0.071 frente a 0.10 y 0.186 frente a 0.20). Este comportamiento es una propiedad del modelo y no un fallo del algoritmo: la verosimilitud marginal p(y | θ), en la que X se integra en forma cerrada, conduce a la misma conclusión. La previa GMRF con Laplaciana impone una única escala de suavidad. Como la condicional de λ (sección "Escala de grises", condicional completa de λ) es aproximadamente Gamma(a_λ + (P−1)/2, b_λ + ½xᵀLx) cuando τ → 0, λ se ajusta a la rugosidad promedio de la imagen, que en una imagen natural está dominada por los bordes. El campo resultante admite tanta variación local que, con ruido débil (σ0² comparable a la varianza previa de alta frecuencia, ≈ 1/(8λ)), parte del ruido se interpreta como textura de la imagen: la reconstrucción sigue a los datos, los residuos se reducen y la condicional Gamma Inversa de σ² se concentra en valores pequeños. En consecuencia, con σ0 = 0.05 la restauración apenas mejora el error de la imagen contaminada, mientras que con σ0 = 0.20 el ruido domina las altas frecuencias, queda bien identificado y la mejora es sustancial.

- Tabla de apoyo (bayesian-theorist): σ0² vs varianza previa de la frecuencia más alta 1/(8λ): 0.0025 vs 0.0027 (σ̂²/σ0² = 0.11); 0.010 vs 0.0039 (0.51); 0.040 vs 0.0043 (0.87).
- La cobertura 7/12 en σ0 = 0.05 es consecuencia directa: x̂ ≈ y y los IC son demasiado estrechos.
- Las afirmaciones mecanicistas (incrementos de colas pesadas por los bordes) son razonamiento cualitativo; lo verificado es la coincidencia MCMC–marginal.

## 6. Importancia de |Q| (pregunta del punto 1)
Párrafo redactable (bayesian-theorist):
> El determinante |Q| = Π_k(τ + λe_k), con e_k los valores propios de L, es la constante de normalización de la previa GMRF y depende de τ y λ. Es el único término que premia una mayor precisión: el factor |Q|^{1/2} crece con τ y λ, mientras que la forma cuadrática exp{−τ/2·Σ(x_i−μ)² − λ/2·xᵀLx} los penaliza. Del equilibrio entre ambos surge la información de los datos sobre la suavidad. Cuando τ → 0, ½log|Q| ≈ ((P−1)/2)·log λ + cte, de modo que la condicional de λ se comporta como una Gamma con forma a_λ + (P−1)/2, es decir, como si cada uno de los P − 1 modos no constantes aportara una observación. Si se omitiera log|Q| en la razón de Metropolis-Hastings, las condicionales serían Gamma con forma a_τ y a_λ: la cadena convergería a una distribución errónea que concentra τ y λ cerca de cero, el campo dejaría de suavizar y la reconstrucción coincidiría prácticamente con la imagen contaminada. Por otro lado, como log|Q| no se factoriza en τ y λ por separado, rompe la conjugación y obliga a usar MH (Rue y Held, 2005).

## 7. Influencia de τ y λ (punto 4) — solo ilustración
- Media condicional **plug-in** E(X | y, θ̂) (no E(X | y)) con λ ∈ {λ̂/10, λ̂, 10λ̂}, λ̂ ≈ 31.85, resto en medias posteriores (σ0 = 0.10): `figuras/gmrf_lambda_fijo.png`. En la corrida previa: λ = 3.2 / 31.9 / 319 → MSE 0.0089 / 0.0047 / 0.0037.
- **No se usó para elegir λ** (sería fuga). Interpretación: E(X | y, θ) depende de θ casi solo a través de λσ²; con σ̂² subestimado, un λ mayor compensa — indica que el par (σ̂², λ̂) suaviza de menos.

## 8. Referencias
Rue y Held (2005); Knorr-Held y Rue (2002) (bloque conjunto θ–x, solo como alternativa discutida); Liu y Sabatti (2000) si se menciona en la discusión comparada con el RGB.

## 5b. Prueba sintética (`41_sintetico_gmrf.R`; auditada y APROBADA CON OBSERVACIONES el 2026-11-28)
- **Diseño:**
  - x ~ N(μ0·1, Q⁻¹), con θ0 igual a las medias posteriores de `gmrf_sig10.rds` (τ0 = 0.00239, λ0 = 31.85, μ0 = 0.5054). θ0 se toma del ajuste a y, no de la imagen original.
  - Semilla de x 5000; ruido con σ0 = 0.05, 0.10 y 0.20 y semillas 5051, 5101 y 5201.
  - El mismo `mcmc_gmrf`, con las mismas previas, inicios y n_iter que la corrida principal.
  - Simulación por Cholesky con permutación, verificada con 400 réplicas frente a diag(Q⁻¹).
- **Resultados:**

| σ0 | σ̂ sintético / camera | IC σ² cubre σ0² (sint. / camera) | Cobertura IC 95 % por píxel (sint. / camera) | Borde (a) (sint. / camera) |
|:--|:--|:--|:--|:--|
| 0.05 | 0.0526 / 0.0167 | sí / no | 0.958 / 0.496 | 0.959 / 0.465 |
| 0.10 | 0.1010 / 0.0710 | sí / no | 0.947 / 0.896 | 0.942 / 0.752 |
| 0.20 | 0.2011 / 0.1861 | sí / no | 0.951 / 0.974 | 0.947 / 0.871 |

  - En el sintético, la cobertura de los niveles 0.50, 0.80 y 0.90 también es casi nominal.
  - λ0 queda cubierto en los 3 niveles, R-hat sup. ≤ 1.017 y ESS mín. 491. Los píxeles monitoreados se cubren en 11, 11 y 12 de 12.
- **τ y μ no se cubren:** τ posterior ≈ 0.087 [0.009, 0.21] frente a τ0 = 0.0024. Explicación del auditor, verificada con un cálculo espectral analítico que coincide con el MCMC:
  - Es **un solo evento**: los 3 niveles comparten x y los modos bajos están fijados por y.
  - Se debe a la **identificabilidad débil de τ**. Con μ desconocido y previa vaga, el modo constante casi no informa sobre τ. Lo determinan unos pocos modos no constantes de frecuencia más baja, que en esta realización tienen poca energía.
  - **No es culpa de la previa de τ:** con previa plana el resultado es igual.
  - La cobertura frecuentista del IC de τ es mala en este régimen: excluye τ0 en el 29.5 % de 200 réplicas analíticas.
  - La no cobertura de μ es consecuencia de τ grande, porque sd(μ | x, τ) ≈ 1/√(Pτ).
  - No afecta a σ², λ, X̂ ni a la cobertura por píxel.
- **Conclusión, con los matices del auditor:**
  - El código y la verosimilitud están validados.
  - La falta de calibración en camera apunta a la previa GMRF, por exclusión y por evidencia espectral directa: la energía de camera en los modos bajos (a, b ≤ 3, sin el constante) es 959, frente a ≈ 202 esperada bajo θ0, incluso con τ → 0.
  - Que el desajuste se concentre en los bordes es plausible, pero no está demostrado.
  - Solo se probó un θ0 y una realización de x.
- **No usar** "varianza espacial 0.033 frente a 0.059": esa comparación incluye el modo constante. Usar la energía en los modos bajos, o 0.026 frente a 0.034 sin el modo constante.
- Ojo: la cobertura de camera en σ0 = 0.20 es 0.974 (sobrecobertura), no baja. Lo que falla en camera es la calibración en general, en ambos sentidos según el nivel.

## 9. Pendientes
- `42_verificar_marginal_gmrf.R` (líneas ~58–61, 132): rotular la figura "x integrado; τ, μ en la moda" en lugar de "Marginal (x integrado)" y regenerarla.
- `metricas_mcmc` existe en `02_ising.R` y como respaldo condicional en `03_gmrf_grises.R` (mismo cuerpo); unificar en un archivo común si se desea.
- `output/sessionInfo.txt` lo reescribirá la corrida RGB: revisar al final que incluya coda.
- Píxeles con mayor incertidumbre posterior (pide la Discusión): analizar `figuras/gmrf_sd.png` (¿se concentran en bordes?).
