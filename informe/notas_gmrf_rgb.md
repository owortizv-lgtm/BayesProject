# Notas para el informe — GMRF multivariado RGB

Insumo para `latex-reporter`. **`bayesian-auditor` (2026-11-28): APROBADO CON OBSERVACIONES** para la corrida de 100k y también para la prolongación de σ0 = 0.20 a 300k (§2a). No encontró errores de código y las métricas recalculadas coinciden. Decisión de los autores: prolongar σ0 = 0.20; ahora se cumple el criterio. El informe debe recalcular los números desde los `.rds`.
Fuentes: `output/rgb_sig05.rds` y `output/rgb_sig10.rds` (100k), `output/rgb_sig20.rds` (300k), `output/rgb_sig20_n100k.rds` (respaldo), `output/rgb_marginal_sig20_n300k.rds`, `output/rgb_metricas.rds`, `output/rgb_marginal.rds`, `output/rgb_lambda_fijo.rds`, `output/incertidumbre.rds` (parte RGB), `output/rgb_*_n35k.rds` (corrida previa, solo historia y sensibilidad), `output/sessionInfo.txt`.

## 1. Configuración declarada
- Imagen `astronaut` 128×128 (P = 16 384), matriz P×3, orden por columnas. Y no se recorta en la inferencia ni en las métricas; solo al visualizar.
- Ruido: una realización por escenario, con las semillas declaradas 4051, 4101 y 4201 para σ0 = 0.05, 0.10 y 0.20.
- Previas, iguales en los 3 escenarios y sin usar σ0 ni la imagen original:
  - Σ ~ IW_3(5, 0.005·I).
  - μ ~ N_3(0.5·1, I).
  - Ω ~ W_3(4, I), en la parametrización de escala (E[Ω] = νS, como `rWishart`).
  - λ ~ G(1, 1e-4) (tasa). λ mide la suavidad relativa a Ω, sin un τ separado, por eso se esperan valores ≫ 1.
- Muestreo:
  - Lo que exige el enunciado: Gibbs por tablero de ajedrez (vectorizado en R) para X_i ~ N_3(μ_i*, Σ_i*); Gibbs para Σ (IW_3), μ (N_3) y Ω (W_3); MH en escala log para λ, con jacobiano.
  - Además, un **movimiento de escala exacto** (λ, Ω) → (λe^ε, e^{−ε}Ω) (Liu y Sabatti, 2000), aprobado por los autores. Hace falta porque λ y Ω solo se identifican a través de λΩ: la cresta λΩ ≈ constante hace que el Gibbs más el MH de λ se muevan muy lento.
  - Pasos adaptados solo durante el calentamiento.
- log|I_P + λL|: Cholesky disperso que reutiliza la factorización simbólica (`Matrix::update`). No hubo fallos de Cholesky.
- 3 cadenas (seeds 1–3) con inicios dispersos:
  - Σ ∈ {0.002, 0.02, 0.2}·I; Ω ∈ {0.01, 0.1, 1}·I; λ ∈ {100, 1e3, 1e4}; μ ∈ {0.2, 0.5, 0.8}·1.
  - X: cadena 1 X = Y; cadena 2 X = Y + N(0, 0.1²); cadena 3 la media condicional de Y (Σ = cov(Y), Ω = 0.01·I, μ = colMeans(Y), λ = 1000; solo usa Y).
- **n_iter = 100 000, burn = 2 000** (98 000 iteraciones por cadena después del burn).
  - Justificación: en la corrida previa (33 000 iteraciones después del burn), el ESS por iteración de Σ y λΩ exigía entre 2 y 2,5 veces más iteraciones. La justificación no usa X0.
  - Corrida en paralelo (9 tareas), 3,2–3,35 h por cadena, con checkpoints cada 10 000 iteraciones.
  - Los checkpoints se validaron con cortes simulados y con `kill -9` real: el resultado es `identical` al de una corrida sin cortes, porque se restaura el estado del RNG.
- Píxeles monitoreados: las 4 esquinas, el centro y 7 elegidos con la semilla 4242.
- SNR = 10·log10(Σ x0² / Σ (x̂ − x0)²) en dB, global y por canal (declararla). σ̂_k = √E[Σ_kk | y].

## 2a. ACTUALIZACIÓN: σ0 = 0.20 prolongado a 300 000 iteraciones (autores, 2026-11-28; auditado: APROBADO CON OBSERVACIONES)
- Con 100k el criterio fallaba en Σ (abajo). Se prolongó a 300 000 iteraciones sin cambiar nada más: el mismo burn, semillas, previas, inicios y criterio.
  - Las primeras 100 000 iteraciones son `identical` a las de la corrida anterior (`output/rgb_sig20_n100k.rds`).
  - sig05 y sig10 siguen con 100k (`n_iter` por escenario en `30_ejecutar.R`).
- **El criterio se cumple 15/15:**
  - Σ: ESS 2082–6897, R-hat sup. ≤ 1.0066.
  - λΩ: ESS 1443–2872, R-hat sup. ≤ 1.0013.
  - μ: ESS ≈ 894 000.
- **Geweke (ventanas 10 %/50 %): 18/45 con |z| > 1.96, todos en Σ** (cadena 1 de −6 a −9; cadena 2 de −3.4 a −5; cadena 3 de +2.4 a +3.5). λΩ da |z| ≤ 1.93. Dictamen del auditor: no hay falta de convergencia real. Se combinan tres causas:
  - (i) una excursión de la cadena 1 al inicio del periodo post-burn, de ≈ 1 DE durante ≈ 20 000 iteraciones, que cae en la ventana del 10 %;
  - (ii) la mezcla lenta de Σ, con fluctuaciones de 0.3–0.4 DE en las cadenas 2 y 3;
  - (iii) `spectrum0.ar` subestima la varianza entre 2 y 3 veces: con batch means, |z| ≈ 2–5.
- Reportar las ventanas de Geweke por defecto tal cual. Las variantes van solo como diagnóstico, no como criterio.
- **Sensibilidad del ESS:** con batch means y lotes de 10 000, Σ queda en 581–1401 y λΩ en 1242–1810, ambos > 400. El AR de coda sobreestima el ESS de Σ entre 2 y 4 veces. Con 100k, el ESS de s32 por batch means (lote 3000) habría sido 395, así que la prolongación también era necesaria con ese estimador.
- **Efecto en las conclusiones: ninguno material.**
  - Las medias de Σ cambian entre 0.10 y 0.15 DE; λΩ menos de 0.01 DE.
  - MSE global: 0.01305 → 0.012954. SNR: 13.62 → 13.65 dB.
  - λ: 2209 → 2218 [966, 4970].
- **Marginal (94):** con 300k BFGS converge (antes no) y la moda cae dentro de los IC 15/15.
  - **El informe debe usar `rgb_marginal.rds` para sig05 y sig10, y `rgb_marginal_sig20_n300k.rds` para sig20.** En `rgb_marginal.rds`, `$sig20` corresponde a la corrida de 100k.
- **Redacción sugerida por el auditor:** ver su reporte; resumida en los puntos anteriores.
- Aceptación: λ 0.30–0.41; escala 0.29–0.41.
- √E[Σ_kk] = 0.164 / 0.166 / 0.157 frente a 0.20; los IC excluyen el valor verdadero. La cobertura al 95 % por canal es R 0.799, G 0.567, B 0.698.

## 2. Criterio de convergencia (declarado antes de correr; corrida de 100k, historia)
- **Criterio:** ESS combinado ≥ 400 y cota superior del R-hat < 1.05. Se aplica a los 6 elementos de λΩ, los 6 de Σ y los 3 de μ, en los 3 escenarios. λ y Ω por separado solo se reportan, porque no están identificados por separado.
- **Resultado:** se cumple en 15/15 combinaciones en σ0 = 0.05 y 0.10. En **σ0 = 0.20, 9/15**: fallan los 6 elementos de Σ por la cota superior del R-hat (1.06–1.12; R-hat de punto 1.02–1.04), aunque el ESS es suficiente (682–2558).
  - **Diagnóstico del auditor: mezcla lenta, no modos distintos.**
    - Las medias por cadena se separan entre −0.22 y +0.20 DE posteriores, ≈ 1 % de cada elemento de Σ.
    - El PSRF multivariado de Σ es 1.046.
    - El ESS por cadena va de 143 a 1123.
    - La cadena 1 hace una excursión larga a la cola entre las iteraciones ≈ 11 800 y 31 400.
    - El R-hat depende de la ventana: con la primera mitad la cota superior es 1.15–1.37, con la segunda 1.01–1.03. Es solo un diagnóstico: elegir la ventana a posteriori no es válido.
    - En σ0 = 0.20, Geweke da 17 de 66 pruebas con |z| > 1.96, coherente con una mezcla lenta.
    - **No cambia las conclusiones:** las medias de X̂ por cadena difieren como máximo en 0.009 (mediana 0.0012) y las métricas no se mueven.
  - Sumar los ESS de las cadenas (como hace coda) sobrestima la información cuando las cadenas discrepan. Decirlo junto al criterio.
  - **Opciones (decide el autor):**
    - (a) Aceptar y declarar el incumplimiento con esta caracterización. Es lo mínimo que recomienda el auditor.
    - (b) Prolongar solo σ0 = 0.20 a ≈ 300 000 iteraciones con las mismas semillas, ≈ 7 h. Las primeras 100 000 iteraciones serían idénticas, así que es una prolongación pura que cumpliría el criterio sin modificarlo.
    - El auditor no recomienda pasar al R-hat de punto, porque sería cambiar el criterio después de ver los resultados.
- **Historia (n35k):** el criterio fallaba en los 3 escenarios (11, 12 y 3 de 15), con R-hat superior de Σ de hasta 1.65 en σ0 = 0.20. Las estimaciones puntuales y las métricas prácticamente no cambian entre n35k y 100k (el MSE con σ0 = 0.20 pasa de 0.013139 a 0.013054).

| | Σ: ESS (R-hat sup. máx.) | λΩ: ESS (R-hat sup. máx.) | μ: ESS | λ: ESS | Ω: ESS |
|:--|:--|:--|:--|:--|:--|
| σ0 = 0.05 | 746–2792 (1.032) | 5691–6259 (1.002) | ≈ 292 000 | 46 142 | 45 752–51 446 |
| σ0 = 0.10 | 981–3184 (1.007) | 1768–2990 (1.003) | — | 46 797 | 24 118–51 613 |
| σ0 = 0.20 | 682–2558 (**1.121**) | 488–983 (1.014) | — | 32 077 | 8 071–43 303 |

- **Aceptación**, en las 3 cadenas y los 3 escenarios: MH de λ 0.29–0.41; movimiento de escala 0.29–0.43.
- **Geweke (|z| > 2):**
  - σ0 = 0.20: la cadena 2 en Σ (z de −2.2 a −3.6), λ en la cadena 1 (z = −3.37) y lw11 en la cadena 1 (z = −3.18).
  - μ_R y μ_B en la cadena 3, con z de −2.3 a −2.6 en los 3 escenarios.
  - Interpretación pendiente del auditor.

## 3. Resultados (3 cadenas × 98 000 iteraciones después del burn)
| | σ0 = 0.05 | σ0 = 0.10 | σ0 = 0.20 |
|:--|:--|:--|:--|
| √Σ_RR, √Σ_GG, √Σ_BB | 0.0219, 0.0384, 0.0273 | 0.0715, 0.0813, 0.0708 | 0.1636, 0.1660, 0.1570 |
| ρ_RG, ρ_RB, ρ_GB (de Σ) | −0.59, 0.27, −0.79 | −0.52, −0.35, −0.58 | −0.41, −0.39, −0.51 |
| μ_R, μ_G, μ_B | 0.556, 0.416, 0.380 | 0.555, 0.417, 0.381 | 0.556, 0.417, 0.379 |
| diag λΩ | 108.1, 359.2, 178.9 | 88.0, 336.5, 166.1 | 68.4, 290.4, 138.2 |
| λΩ fuera de la diagonal (21, 31, 32) | −141.2, 52.4, −215.6 | −128.0, 55.3, −208.7 | −107.5, 46.8, −180.7 |
| λ [IC 95 %] | 6641 [2958, 14192] | 4520 [1977, 9879] | 2209 [962, 4958] |

**Interpretación**
- El ruido se subestima en σ0 = 0.05 (√Σ_kk entre 0.022 y 0.038, frente a 0.05) y se acerca a σ0 a medida que crece el ruido. Es la misma especificación incorrecta que en grises y en el Ising: el campo absorbe parte del ruido como textura, y parte de la textura fina de la imagen pasa al ruido. La marginal lo confirma (§5), así que es una propiedad del modelo y no un problema del MCMC.
- **Correlaciones negativas entre canales en Σ** (el ruido simulado es independiente, σ0²I_3): λΩ tiene correlaciones parciales fuertes entre canales, lo que penaliza las diferencias de luminancia. La dirección de luminancia queda absorbida por el campo y el residuo que se asigna a Σ queda concentrado en direcciones de contraste de color. Es cualitativo; la verificación con los autovectores de Σ frente a (λΩ)⁻¹ es opcional.
- λΩ disminuye con el ruido (se suaviza menos en términos de precisión condicional), igual que λ en grises.
- λ tiene una posterior amplia y asimétrica, pero no importa: lo identificado es λΩ.

## 4. Métricas (sin recortar; restaurada frente a Y)
| | MSE restaurada: global (R, G, B) | MSE de Y | SNR restaurada / SNR de Y (dB) | Ganancia |
|:--|:--|:--|:--|:--|
| σ0 = 0.05 | 0.001582 (0.001933, 0.001078, 0.001737) | 0.002478 | 22.78 / 20.84 | +1.94 |
| σ0 = 0.10 | 0.004313 (0.004465, 0.003807, 0.004668) | 0.010120 | 18.43 / 14.73 | +3.70 |
| σ0 = 0.20 | 0.013054 (0.012458, 0.012548, 0.014156) | 0.040193 | 13.62 / 8.74 | +4.88 |

- La ganancia crece con el ruido, como en grises (+0.41, +3.30 y +8.26 dB). En σ0 = 0.05 es mayor que en grises: el RGB usa la dependencia entre canales.
- **Plug-in con λ fijo** (`rgb_lambda_fijo`, σ0 = 0.10):
  - Media condicional E(X | y, θ̂) con Λ̂ = E[λΩ], λ̂ = E[λ] y Ω = Λ̂/λ̂, evaluada en λ̂/10, λ̂ y 10λ̂. MSE: 0.006526, 0.004311 y 0.003965.
  - El panel central reproduce el MSE de X̂ del MCMC (0.004313).
  - Corrección aplicada respecto de la versión anterior, que usaba λ̄·Ω̄, fuera de la cresta. El MSE con 10λ̂ es un poco menor, pero es solo ilustrativo: **no se usa para elegir nada**, porque usarlo así sería una fuga de la verdad.

## 5. MCMC frente a la verosimilitud marginal (`43_verificar_marginal_rgb.R`)
- **σ0 = 0.05 y 0.10:** BFGS converge. En la moda, todos los elementos de Σ, λΩ (diagonal y fuera de ella) y μ caen dentro del IC 95 % del MCMC.
  - La moda de λ (11 686 y 8 402) está dentro del IC, por encima de la media. Es esperable con una posterior asimétrica y una moda sin jacobiano.
- **σ0 = 0.20:** BFGS no converge (código 1, maxit = 25). La validación se limita a Σ, μ y λΩ, que caen dentro del IC 95 %. Declararlo.
- **Conclusión:** la subestimación del ruido y las correlaciones negativas de Σ también aparecen con X integrado, así que son una propiedad del modelo y no un artefacto del MCMC.

## 6. Incertidumbre (`40_incertidumbre.R`)
| | u media (DE posterior promedio de los 3 canales) | Spearman(u, \|error\|) | Cobertura IC 95 % | Cobertura borde / no borde |
|:--|:--|:--|:--|:--|
| σ0 = 0.05 | 0.0181 | 0.18 | 0.638 | 0.627 / 0.648 |
| σ0 = 0.10 | 0.0351 | 0.10 | 0.695 | 0.685 / 0.704 |
| σ0 = 0.20 | 0.0591 | 0.34 | 0.680 | 0.670 / 0.688 |

- u_borde / u_no_borde ≈ 1.00: igual que en grises, la DE posterior es casi uniforme y apenas anticipa el error.
- La cobertura de los IC por píxel queda muy por debajo del 95 %, y algo peor en los bordes. Es consecuencia de subestimar Σ y de que el campo suaviza los bordes (sesgo): los IC son demasiado estrechos y no están centrados en el valor verdadero.
- Contraste con el Ising, donde π_i sí concentra la incertidumbre en los bordes y predice el error.
- En la corrida previa, la cobertura de los 12 píxeles monitoreados fue de 16/36, 21/36 y 26/36; recalcularla con 100k desde `rgb_ic_pixeles`.

## 7. Figuras disponibles (`figuras/`)
- `rgb_comparacion.png`: original, contaminada y restaurada en los 3 niveles.
- `rgb_sd.png`: DE posterior.
- `rgb_ic_pixeles.png`: IC de los píxeles monitoreados.
- `rgb_trazas_sig{05,10,20}.png`: trazas.
- `rgb_cresta.png`: cresta λ–Ω, que justifica el movimiento de escala.
- `rgb_lambda_fijo.png`: plug-in.
- `incertidumbre_rgb.png`.
- `rgb_piloto_trazas.png`: solo para el apéndice.

## 8. Pendientes y opcionales
- Decisión de los autores sobre Σ en σ0 = 0.20: (a) declarar o (b) prolongar.
- Indicación del auditor para el informe:
  - Ningún IC 95 % de Σ cubre σ0²I_3, en ningún escenario (0 de 6 elementos en cada uno). Comparar σ̂ con σ0 explícitamente.
  - No presentar como calibrada la cobertura por píxel (64–70 %).
  - No proponer 10·λ̂.
- Opcional (menor): añadir a la firma del checkpoint el md5 de `05_gmrf_rgb.R` y c(M, N). Comprobar el valor de retorno de `file.rename`.
- Opcional: comparar los autovectores de Σ con (λΩ)⁻¹, y una prueba sintética con permutación de canales.
- `.gitignore`: `output/ckpt/` no queda cubierto por `output/*.rds` (hoy la carpeta no existe).
