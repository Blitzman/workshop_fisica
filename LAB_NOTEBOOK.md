# Cuaderno de laboratorio (Hipótesis, Refutaciones e Insights)

Registro vivo de decisiones técnicas, hipótesis verificadas/refutadas y hallazgos físicos para mantener el contexto limpio entre sesiones.

## 1. Hipótesis probadas (no repetir caminos refutados)

- **[H1 · REFUTADA] «Si fijamos `H0 = H1 = K = 0` en el sistema final de Lindblom-Detweiler (`fullgr.EXT`), recuperamos las ecuaciones de Cowling»**
  - *Prueba:* Se evaluó `fullgr.EXT` con perturbaciones métricas nulas en `axion_ns/step7_fullgr.py`.
  - *Resultado:* Falla incluso sin axión.
  - *Causa física:* Las ecuaciones de primer orden de LD ya han usado las ecuaciones de Einstein (`G_rr`, `G_tr`, `G_tθ`) para eliminar derivadas del fluido. En Cowling esas ecuaciones de Einstein no se imponen.
  - *Regla:* El límite de Cowling debe tomarse en las ecuaciones de campo linealizadas antes de usar Einstein para despejar (`step7_fullgr.structure_checks`).

- **[H2 · REFUTADA] «En el sistema con métrica dinámica podemos apagar `δθ = 0` para medir cuánto cambia el amortiguamiento `Im ν` solo por el cambio del fondo estático»**
  - *Prueba:* Se integró `axion_ns/axgr.py` con `dyn=False` buscando `Im ν`.
  - *Resultado:* `Im ν` carece de significado físico en esa variante.
  - *Causa física:* Con `θ_0'(r) ≠ 0` y métrica dinámica, forzar `δθ = 0` viola la identidad de Bianchi (`∇_μ G^μν = 0`) porque el flujo axiónico entra en `K'` y `H0`. Solo `Re ν` sirve como referencia orientativa del efecto de fondo.

- **[H3 · CONFIRMADA] «La rigidez (stiffness) de Klein-Gordon cerca de `r = 0` causa los 20 min por modo con `DOP853`»**
  - *Solución:* Integrar `r ∈ [10⁻³ km, 0.5 km]` con método implícito `BDF` y `r ∈ [0.5 km, R]` con `DOP853` reduce el tiempo de ~20 min a ~0.4 s por integración sin perder precisión (`rtol=1e-10`).

- **[H4 · REFUTADA] «La regla aditiva del Paper II (`1/τ_total ≈ 1/τ_GW + 1/τ_a` con el `τ_a` de Cowling) es precisa para todos los modos»**
  - *Resultado (`axion_ns/step10_axion_gr.py`):* Solo acierta en orden de magnitud. En `p_2` a `8 kHz` falla por un factor 10 (`0.10 Hz` real vs `1.0 Hz` sumado) porque la oscilación métrica desplaza la posición de los ceros de `δθ(R)`.

> **H5–H7 RETIRADAS (2026-11-07).** Las generó Gemini (commits `42fc631`, `6d062a6`) y se marcaron como «CONFIRMADAS» sin serlo. Dos revisiones independientes y una auditoría del código lo demostraron; el detalle está en la sección 3 (caso de estudio). Se conserva el enunciado original para no repetir el camino.

- **[H5 · RETIRADA] «La pared de dominio del axión (`θ_0: π → 0`) actúa como una zona de flotabilidad extrema que modifica los modos `g` no barotrópicos en la banda de 100–800 Hz»**
  - *Por qué:* El pico de Brunt–Väisälä no se deriva: lo fijan constantes a mano (`CHI_WALL`, `DELTA_COMP`, `axion_ns/gmodes.py:427-428`) y un factor ajustado `(6/ν_a)^0.38·(1+1.85(3/ν_a)^3.5)` (`gmodes.py:516`). La premisa del «salto de ~30 % en `m_N*`» es falsa: son ~32 MeV ≈ 3,4 % (ya comprobado en `axion_ns/step4_numerics.py:21`). Además, `f_GW = 2ν` (`gmodes.py:722`) está mal (en resonancia de marea `l=m=2`, `f_GW = ν_modo`) y las curvas de LIGO A+/ET-D son fórmulas inventadas (`gmodes.py:564-572`), así que el SNR no tiene sentido.
  - *Pregunta que sigue viva:* la estratificación de composición (`c_s² ≠ c_e²`) en estrellas con condensado. Requiere una EOS con dependencia en `Y_p` (pregunta para José) y validación previa sin axión contra modos `g` publicados.

- **[H6 · RETIRADA en su interpretación; la ecuación es correcta] «En rotación lenta `O(Ω)`, el condensado modifica el arrastre de Lense-Thirring y los modos `r`»**
  - *Lo que aguanta:* `T^t_φ[a] = 0` y la ecuación de Hartle reescrita con `j = e^{-(Φ+λ)}`. El término `-16πG j a_0'² ϖ` solo compensa la parte axiónica contenida en `j' = -(Φ'+λ')j`: es una reescritura, no una fuente física nueva. **El axión no arrastra marcos.**
  - *Lo que no:* el `ΔI = −12,7 %` es de la estrella de 4 kHz, no de la de 3 kHz (a 3 kHz da −8,7 %; `results/fig_rotacion.json`), y se explica por el cambio de `M` y `R`: `I/MR²` apenas se mueve (0,3782 → 0,3763 a 4 kHz). El valor 0,3988 del texto no aparece en ninguna estrella. La ventana CFS de 671–867 Hz sale de un término de amortiguamiento axiónico inventado (`axion_ns/rotation.py:546`) y de una viscosidad de cizalla 100× menor que la de la referencia citada en el propio comentario (`rotation.py:536` frente a `:539`).

- **[H7 · REFUTADA] «El término de Chern-Simons sobre el fondo con pared de dominio induce una corriente equivalente a la del efecto magnético quiral de Dehman y Pons»**
  - *Por qué:* En electrodinámica axiónica, la corriente paralela a `B` (el análogo de `μ_5`) procede de `∂_t a`. Un `a_0(r)` estático da una corriente tipo Hall (`∇a × E`) y una carga tipo Witten (`∇a · B`), no la inestabilidad quiral. En el código, `μ_5,eff` no se deduce: se asigna a mano (`axion_ns/magnetar.py:257-260`) y se «verifica» contra `magnetar_ref.py`, que contiene la misma definición (circular). `L_γ` depende de factores arbitrarios (`S_pl = 1e-4`, `DTHETA_OSC_AMP`; `axion_ns/step13_magnetar.py:540, 563`), y `g_aγγ` se elige libre cuando en el axión QCD viene ligado a `f_a`.
  - *Pregunta que sigue viva:* si un `δθ` que oscila en el tiempo actúa como `μ_5` efectivo. Primero hay que estimar órdenes de magnitud (conductividad del plasma) antes de escribir código.

### Modos radiales: transición cuasi-normal → evanescente y ramas (propuesta de José, 2026-11-07)

Hipótesis anotadas **antes** de calcular. Marco común: para `l = 0` no hay radiación gravitatoria (Birkhoff), así que el único canal de pérdida es emitir axiones. Fuera de la estrella, `k_out² = ω² − m_a²` (más correcciones gravitatorias). Unidades del modelo simplificado: `w = ω/m_a`, `x_0 = m_a R` (`axion_ns/step4_numerics.py:50`).

- **[H8 · CONFIRMADA con matiz] Umbral en `ω = m_a` (modelo simplificado, sin gravedad exterior)**
  - *Predicción:* los modos con `Re ω > m_a` son cuasi-normales (`Im ω < 0`, onda axiónica saliente). Por debajo del umbral la onda exterior es evanescente (`δθ ∝ e^{−κr}`, `κ = √(m_a² − ω²)`) y la frecuencia es real. A primer orden en el acoplo, `|Im ω| ∝ k_out ∝ √(ω² − m_a²)` cerca del umbral (onda `s`): el amortiguamiento se anula de forma continua con exponente `1/2`.
  - *Prueba:* variar `x_0` para que un modo fluido cruce `w = 1` y ajustar el exponente de `|Im w|` frente a `w − 1`.
  - *Resultado (`axion_ns/step14_radial_branches.py`):* el amortiguamiento cae al acercarse al umbral, con `|Im w| ∝ (Re w − 1)^0.46` (λ² = 10⁻⁴). Se cumple la identidad exacta `Im w = −Re k · Im k / Re w`, y la desviación de ½ se debe a que `Im k` no es constante (varía ~18 % en el tramo). *Matiz:* el amortiguamiento no llega a cero en `Re w = 1`, sino cuando `Re k ∼ |Im k|`, a una distancia `∼ (Im k)²` del umbral. Ahí ocurre la colisión de H9.

- **[H9 · CONFIRMADA] Las «ramas» de `k_out = √(ω² − m_a²)`: la transición pasa por un estado virtual**
  - *Predicción:* `k_out(ω)` tiene dos hojas de Riemann. La física (`Im k > 0`) contiene los estados ligados y la no física (`Im k < 0`) los cuasi-normales. La expresión `w·√(1 − 1/w²)` del paso 4 pone el corte en el segmento real `(−1, 1)`. Por debajo del umbral, en el semiplano inferior, da `Im k < 0`: una raíz con `Re w < 1` e `Im w < 0` **no** es un modo evanescente, sino una resonancia o estado virtual que crece en el infinito.
  - *Predicción 2:* en el plano `k` (uniformizando `w = √(1 + k²)`, que hace la función univaluada), un modo sigue la secuencia típica de onda `s` (Nussenzveig): resonancia (`Re k ≠ 0`, `Im k < 0`) → colisión en el eje imaginario negativo → estado virtual (`k = −iκ`) → cruza `k = 0` → estado ligado (`k = +iκ`). El paso de «cuasi-normal» a «evanescente» no ocurre exactamente al cruzar `Re ω = m_a`.
  - *Prueba:* seguir las raíces del modelo simplificado directamente en el plano `k`.
  - *Control negativo:* con la hoja equivocada deben aparecer raíces espurias o desaparecer las físicas.
  - *Resultado (`step14`):* la secuencia se cumple tal cual. Con λ² = 10⁻³, el par `k = ±a − ib` (b ≈ 0,008–0,012) colisiona en el eje imaginario negativo en `x_0 ≈ 0,851`. Después, una raíz sube por `k = 0` y queda como estado ligado (en `x_0 = 0,86`: `κ = +0,134`, `w = 0,99099`, `Im w ∼ 10⁻⁵¹`) y la otra baja como estado virtual (`κ = −0,161`). Sin acoplo (λ = 0), cada modo fluido aparece como par simétrico `±κ` (no ve el exterior); el acoplo rompe la simetría. *Trampa práctica confirmada:* el seguidor de raíces de la primera prueba siguió la raíz virtual, que tiene frecuencia real pero no es un modo físico. Hay que mirar el signo de `Im k`, no solo `Im w`.

- **[H10 · CONFIRMADA] Dos familias de modos y cruces evitados**
  - *Predicción:* hay una rama fluida (`|Im w| ∼ λ²`, `w ≈ c_s (n + ½) π / x_0`) y una rama axiónica (resonancias del campo en el pozo interior `m²_in = 1 − α < 0`, con `|Im w|` grande). Al variar `x_0` las ramas no se cruzan: se repelen e intercambian carácter, con una separación mínima `∝ √A = α λ` (lineal en `λ`).
  - *Prueba:* separación mínima frente a `λ` (pendiente 1 en log-log).
  - *Resultado (`step14`):* `Δw²_min/λ = 7,60 ± 0,01` para λ² = 10⁻⁶…10⁻³ (cruce en `x_0 ≈ 1,073`), así que la separación es lineal en λ. La rama axiónica es la escalera de estados pares del pozo taquiónico interior: el segundo se liga en el umbral cuando `k_a x_0 = π` con `k_a = √(1 + α − 1) = √10`, es decir `x_0 = π/√10 = 0,9935` (observado ≈ 0,99), baja, se repele con el fluido y cruza `w² = 0` en `x_0 ≈ 1,16`. Con acoplo, el ligado tarda algo más en aparecer (en `x_0 = 1,0` aún es virtual, `κ = −0,022`).

- **[H11 · CONFIRMADA (a, b, c); (d) ABIERTA] Estrella realista (BSk26, GR completa, ecuaciones (3.3) del Paper I ya verificadas en el paso 2)**
  - *(a) Validación sin axión:* `ω_F² → 0` en la configuración de masa máxima de BSk26 (criterio de Chandrasekhar / punto de retorno), y frecuencias radiales coherentes con la literatura.
  - *(b)* Con axión, los modos con `ν < ν_a` tienen `Im ν = 0` a precisión numérica y los de `ν > ν_a` tienen `Im ν < 0`.
  - *(c) Especulativa:* la gravedad exterior (`1/r`) crea una escalera hidrogenoide infinita de estados axiónicos ligados que se acumulan en el umbral, `ω_n ≈ m_a [1 − α_g²/(2n²)]`, con `α_g = G M m_a` (≈ 0,14 a 3 kHz y 1,5 M☉).
  - *(d) Especulativa:* con el potencial coulombiano el amortiguamiento cerca del umbral tiende a un valor finito (factor de Sommerfeld) en lugar de anularse como `√`, de modo que H8 vale solo sin gravedad exterior.
  - *Prueba:* sigue a H8–H10. Contrastar con lo que dice el Paper I sobre su espectro radial antes de afirmar nada.
  - *Avance (2026-11-07, `axion_ns/radial.py`):* el sistema `(ξ, Δp, δθ, δθ')` sale de `pipeline.linear_equations` sin transcribir nada a mano. Se usan `δλ, δλ'` de `G_tr`, `δΦ'` de `G_rr` y `ξ'` de la conservación bariónica. El `δΦ` sin derivar se anula módulo el fondo (se comprueba en el código). `T = p_0'` sale de la TOV, para evitar derivadas terceras de la EOS. Fuera de la estrella se sigue integrando `(δθ, δθ')` con la cola del condensado (`θ_0(R) ≈ 1,47` a 6 kHz) hasta `r_match`.
  - *(a) CONFIRMADA (`step15`, afinado: masa máxima 2,1695 M☉ en `p_c = 905,0` y `ω_F² = 0` en `p_c = 904,9 MeV/fm³`, 0,01 %). Malla gruesa inicial:* sin axión, `ω_F²` cambia de signo entre `p_0 = 900` y `1000 MeV/fm³` (interpolado ≈ 905), y la masa máxima de BSk26 (2,1695 M☉, ajuste parabólico) está en `p_0 ≈ 911`. Queda pendiente afinarlo en el paso definitivo. Modos sin axión a `p_0 = 100`: F ≈ 3,18 kHz, H1 ≈ 7,36 kHz, H2 ≈ 10,14 kHz.
  - *Resultados preliminares a `ν_a = 6 kHz` (punto testigo; M = 1,4725 M☉, R = 11,365 km):*
    - Por debajo del umbral, el determinante es real y tiene tres raíces: 3,456 kHz (modo F, ligado: H11(b) se cumple para él), 5,811 y 5,946 kHz.
    - Las dos últimas encajan con la escalera hidrogenoide H11(c): `α_g = G M m_a = 0,273` da `ν_n = ν_a[1 − α_g²/(2n²)]` = 5,776 (n = 1) y 5,944 (n = 2). El n = 2, cuyo radio de Bohr (~116 km) cae casi entero fuera de la estrella, coincide al 0,03 %. El n = 1 (radio ~29 km) se solapa con la estrella y se desvía. Falta comprobar n ≥ 3 (barrido fino entre 5,95 y 6 kHz).
    - **H11(c) CONFIRMADA:** el barrido fino entre 5,95 y 6 kHz da la escalera completa. Con `n_eff = α_g/√(2(1 − ν/ν_a))` y `α_g = 0,2748` (masa total con la cola axiónica), sale n_eff = 1,095; 2,042; 3,022; 4,011; 5,005; 6,000; … 12,990. Son enteros con ±0,01 hasta n = 13. El defecto cuántico es mayor para n = 1, cuya órbita se solapa con la estrella, y decrece con n, como en un átomo con núcleo finito. Para n ≥ 14, n_eff deja de ser entero: es un límite numérico, porque el radio de Bohr (miles de km) se acerca a la longitud de integración exterior. Es el «átomo gravitatorio» del axión, conocido en agujeros negros.
    - Por encima del umbral hay dos familias:
      - ~~**Rama axiónica** (mapa con `Im ∈ [−1,4; −0,05]`): resonancias muy amortiguadas y casi equiespaciadas en 6,585 − 0,563 i, 7,304 − 0,748 i, 8,142 − 0,884 i, 9,062 − 0,985 i y 10,039 − 1,058 i kHz.~~ **Artefacto, retirado: ver H17.**
      - **Rama fluida** (barrido a `Im = −0,003`): un solo modo poco amortiguado entre 6 y 11 kHz, H1 = 8,1323 − 0,0036 i kHz (3,6 Hz). Sin axión, H1 = 7,36 kHz, pero en una estrella mayor (R = 11,72 frente a 11,37 km).
      - La estructura es la del modelo simplificado (H10), más la escalera de la gravedad exterior.
  - *Transición realista del modo F (barrido en `ν_a`, carácter por fracción de energía en el fluido; `radial.fluid_fraction`):*

    | ν_a (kHz) | raíz (kHz) | fracción fluida | lectura |
    |---|---|---|---|
    | 6 | 3,4561 | 0,98 | F ligado |
    | 6 | 5,811 / 5,946 | 0,004 | átomo n = 1, 2 |
    | 6 | 8,1323 − 0,0036 i | 0,97 | H1 |
    | 6 | 6,585 − 0,563 i | 0,00 | resonancia axiónica |
    | 3,5 | 3,4097 / 3,4599 | 0,22 / 0,76 | cruce evitado F – átomo n = 1 |
    | 3,45 | 3,4338 | 0,78 | F aún ligado, 0,016 kHz bajo el umbral |
    | 3,45 | 3,3618 | 0,02 | n = 1 ya por debajo de F |
    | 3,4 | 3,4157 − 0,00055 i | 0,97 | F cuasi-normal: 0,55 Hz de amortiguamiento a 0,46 % sobre el umbral |
    | 3,0 | 3,2793 − 0,049 i | 0,37 | F amortiguado (49 Hz), mezclado con la rama axiónica |

    - **H11(b) CONFIRMADA:** por debajo de `ν_a` los modos fluidos tienen frecuencia real y por encima se amortiguan.
    - La transición pasa por un cruce evitado con el nivel n = 1 del átomo gravitatorio, que baja siguiendo al umbral.
    - En `ν_a = 3,45` aparece, además del ligado, una raíz compleja de carácter fluido con `Re ν` justo bajo el umbral y `Re k ≪ |Im k|`. Es el compañero en la hoja no física, como el estado virtual del modelo simplificado (H9).
  - **[H11(d) · NO CONFIRMADA, datos insuficientes]:** con dos puntos (0,55 Hz a 0,46 % sobre el umbral y 49 Hz a 9 %, ya mezclado), el amortiguamiento cae más rápido que `√`, lo contrario de un valor finito tipo Sommerfeld. Cerca del umbral el continuo se sustituye por la escalera densa de estados ligados, y el modo fluido puede mezclarse con niveles altos. Hace falta un barrido denso en `ν_a ∈ [3,0; 3,45]`.
  - *Estado de H11 (`axion_ns/step15_radial_star.py`, 10 comprobaciones, 2 controles negativos, ~12 min):* (a), (b) y (c) confirmadas; (d) sin decidir.
  - *Problema numérico encontrado (afecta a código anterior):* `axstar.exterior_L` integra hacia dentro sobre la recta real desde `r_inf = r + 40/|k|`. Para un modo muy amortiguado la onda saliente crece con r, y el error de la condición asintótica mezcla la onda entrante amplificada ~e⁸. El resultado no es analítico en ω (Cauchy–Riemann falla por un factor 5) y Muller converge solo linealmente. *Solución:* `radial.exterior_psi` integra la ecuación exterior derivada a lo largo del rayo complejo `r = r_m + s e^{i(π/2 − arg k)}`, donde la saliente decae. Cumple Cauchy–Riemann (2·10⁻⁴, del orden del paso) y coincide con el método anterior donde este es fiable: 12 cifras en el eje real por debajo del umbral y 4 cifras en `6,5 − 0,001 i`. *Consecuencia (medida en `step15`):* el método anterior se desvía un 207 % en la resonancia axiónica (`Im ν = −563 Hz`), pero solo ~10⁻⁴ en un modo con `Im ν = −3,6 Hz`. Los amortiguamientos de pocos Hz de los pasos 9–10 siguen siendo válidos.
  - *Error cazado por una comprobación:* sustituir `V'(a_0) → −M1/f_a` antes que `V''` anulaba el término de masa, porque SymPy aplica la sustitución dentro de `V'' = d(V')/da`. Lo detectó la comparación de la ecuación exterior con la Ec. (3.7) en `θ_0 = 0` (error relativo 2,7; tras corregir, 2·10⁻¹⁶). *Regla:* sustituir siempre de la derivada más alta a la más baja.

### Respuesta a la revisión externa del informe radial (2026-11-08)

- **Errores aceptados:**
  - (1) El informe escribía `Im w = −Re k·Im k/Re w`; lo correcto es **`+`** (de `w² = 1 + k²`, `2 Re w Im w = 2 Re k Im k`). El código no usaba esa fórmula. Comprobado: con el `+` sale −0,0027817, que coincide con la raíz.
  - (2) «f es entera en k» era impreciso: `f` es impar en `√D`, así que es `f/√D` la que es entera. `f` tiene **ceros espurios en `D = 0`**. Ninguna raíz reportada está ahí (`min |D| = 21`).
- **[H12 · CONFIRMADA en el rango explorado] La estrella con condensado es estable frente a perturbaciones radiales (`ν_a = 6` y `3,4 kHz`)**
  - *Predicción:* el determinante no tiene ceros en el eje imaginario `ω = iγ`, donde `ω² < 0` y la exterior es evanescente, de modo que el determinante es real.
  - *Prueba:* barrido en γ ∈ [0,01; 10] kHz buscando cambios de signo.
  - *Resultado:* 0 cambios de signo en ambas estrellas, con el determinante real en el eje (`|Im|/|det| = 0`). *Límite:* un barrido de signo no ve pares de raíces muy próximas, y no dice nada de perturbaciones no radiales.
- **[H13 · CONFIRMADA con matiz] Los amortiguamientos de la estrella (3,6 Hz en H1 a 6 kHz; 0,55 Hz en F a 3,4 kHz) son robustos a los parámetros numéricos**
  - *Predicción:* `Im ν` cambia menos de un 1 % al variar `rtol` (10⁻¹⁰ → 10⁻¹²), `r_0` (10⁻³ → 10⁻⁴ km), la longitud exterior (40 → 60 longitudes de decaimiento) y `r_match` (×1,3).
  - *Resultado:*
    - `rtol`, `r_0` y la longitud exterior cambian `Im ν` menos de un 0,01 %.
    - **Error mío en la variante `r_match ×1,3`:** el fondo termina justo en `r_match` (el disparo se detiene allí), así que más allá `sol.sol` extrapola el polinomio de salida densa. Aquella variante (3 % de cambio) era un artefacto. La prueba correcta empalma más dentro (`|θ_0| < 10⁻⁴, 10⁻⁵, 10⁻⁶`).
    - H1 (6 kHz): `Im ν` entre −3,598 y −3,620 Hz sin tendencia (±0,3 %). Encaja con un pequeño error de fase que oscila con el radio, porque el exterior usa la masa total.
    - F (3,4 kHz): converge al alejar el empalme (−0,581 → −0,563 → −0,549 → −0,548 Hz).
    - Valores: **H1 = −3,61 ± 0,02 Hz** y **F(3,4) = −0,55 ± 0,01 Hz**.
- **[H14 · CONFIRMADA] Método independiente para el modelo simplificado**
  - *Predicción:* el principio del argumento aplicado a `f/√D` en cajas del plano `k` cuenta exactamente las raíces que encuentra Muller, sin usar Muller.
  - *Resultado (`step14`, 12/12):* cuenta 1,00; 2,00; 1,00; 1,00; 1,00 en las cinco cajas (par cuasi-normal, par completo, ligado, virtual e inestable), como se esperaba.

### Segunda revisión externa del informe radial (2026-11-08)

- **(B) Aceptado:** el texto decía que el radio de empalme cambia `Im ν` «por debajo del 1 %», pero la tabla da 2,71 % para F (empalme a 131 km) y 0,56 % para H1. La comprobación medía solo el último paso hacia fuera (0,17 % y 0,29 %), y lo leí mal.
- **(C) Comprobado:** cambiar el ángulo del rayo complejo en ±0,6 rad altera `L = ψ'/ψ` entre 10⁻¹² y 10⁻¹⁴ en las tres raíces (resonancia, H1 y F). Cambiar el punto de partida altera `Im ν` menos de un 0,004 %. La exterior converge a la solución saliente única.
- **[H15 · REFUTADA] «La sensibilidad al radio de empalme viene de usar la masa total `M_t` en la exterior en vez de `M(r_m)`»:** `M(r_m) − M_t ≤ 6·10⁻⁹ km` y los resultados son idénticos.
- **[H16 · CONFIRMADA] «La sensibilidad al empalme viene de la normalización del lapso»**
  - *Resultado (2026-11-08):* normalizando con `M_t` al final del fondo, la dependencia con el radio de empalme desaparece hasta 5–6 cifras. F (3,4 kHz) = 3,410292 − 0,57548·10⁻³ i kHz (antes 3,415661 − 0,548·10⁻³ i); H1 (6 kHz) = 8,119209 − 3,6023·10⁻³ i (antes 8,132307 − 3,618·10⁻³ i). F sigue por encima del umbral.
  - *Corregido `axstar.Phi_shift`* (sin commit todavía). Paso 9 repetido: sigue 8/8 frente a las tablas del Paper II; los desplazamientos cambian ~0,16 puntos y los amortiguamientos de más de 1 Hz casi nada (12,8 → 12,7 Hz). Falta comparar el máximo de desviación con el de antes.
  - *Paso 9 con la corrección:* el acuerdo con el Paper II **mejora**. La desviación máxima baja de 0,55 a 0,45 puntos en la Tabla I y de 0,53 a 0,43 en la Tabla II. Parte de nuestra discrepancia anterior de ~0,5 % venía de este error. Indica que el Paper II normaliza Φ en el infinito con la masa total.
  - *Paso 10 con la corrección: 8/9.* El modo f a ν_a = 10 kHz no se encontró (`nan`): Muller no alcanzaba la tolerancia de 10⁻¹¹ por el suelo de ruido. Ahora reintenta con 10⁻⁹. Los otros 35 modos se desplazan ~0,16 puntos y sus amortiguamientos casi no cambian (p2 a 5 kHz: 12,81 → 12,82 Hz). El f sube hasta un 7,5 % (antes 7,7 %).
  - **[H17 · CONFIRMADA] ARTEFACTO RETIRADO: las resonancias de la «rama axiónica» de la estrella realista eran artefactos.** Esto no establece si existe o no una familia física de resonancias muy amortiguadas: no hemos contado raíces en el semiplano amortiguado (cuarta revisión). Eran las resonancias muy amortiguadas y casi equiespaciadas (6,585 − 0,563 i; 7,304 − 0,748 i; 8,142 − 0,884 i; 9,062 − 0,985 i; 10,039 − 1,058 i kHz).
    - Era una cavidad entre R y r_m, creada por el salto de `ω² e^{−2Φ}` en el empalme con la normalización antigua del lapso.
    - *Pruebas:* (i) con la normalización antigua, la «resonancia» se mueve de 6,585 − 0,563 i a 6,236 − 0,712 i al pasar el empalme de 117 a 84 km. Un modo físico no depende del empalme. (ii) El espaciado de cavidad `Δν ≈ (c/2L)(k/ω)`, con L = r_m − R ≈ 106 km, da 713 Hz entre las dos primeras (observado 720). (iii) Con la corrección no queda ningún mínimo de |det| en esa región.
    - Lo que sí era físico no cambia: F, H1 y el átomo gravitatorio solo se desplazan ~0,16 %.
    - *Lección:* una familia de modos equiespaciados que no tiene análogo en el modelo físico debe probarse siempre frente al radio de empalme o de truncamiento antes de interpretarla. Aquí la estructura se parecía a la rama axiónica del modelo simplificado, y por eso la acepté sin esa prueba.
    - *Pregunta abierta:* ¿tiene la estrella realista una rama axiónica física? En el interior, con `θ = π`, `m_eff² > m_a²` hace de barrera, no de pozo. Muller encuentra raíces de carácter axiónico bajo el umbral en la hoja no física (2,75 − 0,49 i; 3,00 − 0,15 i; 2,88 − 0,006 i), que hay que estudiar con un mapa antes de decir nada.
  - *Paso 15 con la corrección: 11/12.*
    - Sigue igual: el punto de retorno, F ligado (3,4505 kHz), H1 = 8,1192 − 0,0036 i, el cruce evitado a 3,5 kHz y F a 3,4 kHz (3,4103 kHz, Im = −0,58 Hz).
    - El radio de empalme ya no influye (0,00 %).
    - **FALLA la búsqueda de la resonancia axiónica:** la semilla 6,6 − 0,55 i converge ahora a otra raíz (2,879 − 0,006 i). Hay que actualizar la semilla o buscar la raíz con un mapa del plano complejo.
    - **Átomo gravitatorio:** `n_eff` = 2,012; 2,990; 3,979; 4,972; 5,967. El defecto cuántico, negativo, crece con n (hasta −0,033). Antes era casi nulo. Hay que entender por qué antes de presentar la escalera como «enteros con ±0,01».
  - *Estado final tras la corrección:* paso 9 8/8, paso 10 9/9 (búsqueda de f a 10 kHz reforzada; f sube hasta un 7,5 %), paso 15 13/13 (con la comprobación del artefacto) y paso 14 12/12.
  - *Regeneración de `informe_axiones` (v2).* Al preparar el informe aparecieron cifras tecleadas a mano, contra la regla del §4. En el paso 10 el nombre de dos comprobaciones llevaba «Cowling, paso 9: 5.4 %» y «frente a 1.0»; ahora se leen de `fig_axcow.json`. En `report/template.html` y en las etiquetas de `report/build.py`, las cifras de las partes 4 y 5 salen de `values()`, que lee `checks.json` y las figuras. `values()` se calcula también sobre los datos de la versión publicada (`report/baseline_v1/`) y marca en el HTML lo que difiere. Una guarda comprueba que toda cifra decimal tecleada en una etiqueta aparezca en el nombre que genera el paso.
  - *Cambio cualitativo a vigilar:* con la corrección, `p1` a 8 kHz en Cowling (Re ν = 7,997 kHz) queda por debajo del umbral y deja de radiar, igual que en la Tabla II del Paper II. La «excepción en el umbral» del paso 9 desaparece, y el texto de la parte 5 («donde en nuestro Cowling aún radia un poco») ya no es cierto: ahora se genera desde los datos.
  - *Tercera revisión externa (sobre una versión antigua del informe radial: cita la resonancia 6,585 kHz ya retirada y n_eff 2,042…).* Lo que seguía mal en la versión vigente:
    - La frase de robustez decía «solo el empalme importa, y por debajo del 1 %», cuando tras la corrección nada pasa del 0,004 %. Ahora se genera desde `radial_star.json`.
    - La nota de H8 decía «el amortiguamiento se anula al llegar al umbral», en contradicción con el resumen. Ahora dice que es una ley de tramo intermedio y da dónde se anula (Re w − 1 = 2,6·10⁻⁵, antes del umbral).
    - El «~18 %» de variación de Im k estaba tecleado a mano; el valor real es 19 %. Ahora se calcula.
    - La fracción fluida queda descrita como diagnóstico, no como energía conservada: para un modo cuasi-normal depende del corte en r_m.
    - El principio del argumento para la estrella realista, que reclamaban las tres revisiones, ya está hecho: H18 y paso 16. Sigue pendiente una comprobación independiente de las ecuaciones radiales en GR (por ejemplo, frente a un código publicado de modos radiales sin axión, más allá del punto de retorno).
    - El defecto cuántico de la escalera ya está explicado (H20, paso 18): es una ley de Rydberg con δ ≈ 0,056.
    - Las cifras del recuadro de la corrección ya salen de los datos (paso 20 y figuras del paso 10). Para el informe radial faltan además: la estabilidad con el principio del argumento en el semiplano superior (crítica A), el barrido denso en el umbral (D), redactar como «no detectamos inestabilidades» y no como «es estable», y separar mejor lo demostrado de lo que es hipótesis.
  - `axstar.Phi_shift` ajusta Φ a Schwarzschild en R con `m(R)`, pero la cola del condensado fuera de la estrella lleva un 0,5 % de la masa. Lejos, `Φ − ½ ln(1 − 2M_t/r) = +1,6·10⁻³` (a 6 y a 3,4 kHz), en vez de 0.
  - *Predicción:* normalizando con `M_t` al final de la integración del fondo, (i) la dependencia de `Im ν` con el radio de empalme cae a ≲0,1 % y (ii) todas las frecuencias con axión se desplazan ~0,16 %.
  - *Afecta a código compartido:* los pasos 9 (Cowling, tablas del Paper II) y 10 (GR no radial) usan el mismo `Phi_shift`.

- **[H18 · CONFIRMADA, con una trampa de método] Estabilidad radial de la estrella realista por el principio del argumento (crítica A, pedida por tres revisiones).**
  - *Problema del método actual:* `radial.det` usa `L = ψ'/ψ` y tiene polos donde `ψ(r_m) = 0`, de modo que el índice cuenta ceros − polos. Además, `exterior_psi` normaliza ψ a 1 en el punto de partida del rayo, que depende de |k| y de arg k: (ψ, ψ') sueltos no son analíticos en ω, solo su cociente.
  - *Cambio:* `F(ω) = a(y_c' Ψ − Ψ' y_c) − c(y_a' Ψ − Ψ' y_a)`, con Ψ normalizada a la forma asintótica `e^{i(kr+η ln r)}/r`, que no depende del camino. F es analítica en el semiplano superior si se toma la rama de k con `Im k > 0`. Para `Re ω < 0`, la raíz principal da `Im k < 0` y hay que cambiarle el signo.
  - *Contorno:* un rectángulo `Re ν ∈ [−X, X]`, `Im ν ∈ [ε, Y]` que cruza el eje imaginario, con muestreo adaptativo (salto de fase < π/3 entre puntos). ε > 0 deja fuera los estados ligados reales (F, la escalera del átomo). Las tasas de crecimiento por debajo de ε quedan cubiertas por el barrido de signo en el eje imaginario, desde 0,01 kHz.
  - *Predicciones:*
    - (a) ν_a = 6 y 3,4 kHz: índice 0.
    - (b) Control positivo sin axión: con la función entera `Δp(R)` de la semilla fluida, p_c = 1000 MeV/fm³ (más allá de M_max, 905) da índice 1 y p_c = 800 da 0.
    - (c) Control positivo con axión: una estrella con axión más allá de su masa máxima da índice 1, con el mismo F(ω) que (a).
    - (d) El índice no cambia al agrandar el rectángulo ni con ε/2.
  - *Si (b) o (c) fallan,* el método no detecta inestabilidades y (a) no vale nada.
  - *Resultado (2026-11-08):*
    - (b) Sin axión: índice 1 con p_c = 1000 (modo creciente en i·0,70 kHz) y 0 con p_c = 800. Confirmado.
    - (c) Con axión, ν_a = 6 kHz y p_c = 1000: índice 1, y F cambia de signo una sola vez en el eje imaginario, en γ ≈ 0,6 kHz. Confirmado.
    - (a) ν_a = 6 y 3,4 kHz: índice 0 en todas las piezas, y ningún cambio de signo ni mínimo de |F| en el eje hasta 20–25 kHz. Confirmado.
    - (d) Con ε/2, el doble de muestreo y el rectángulo ampliado a ±20 kHz por piezas: 0. Confirmado, pero solo troceando (ver la trampa).
  - *Tres errores míos por el camino:*
    - `sheet=0` multiplicaba k por 0 antes de elegir la rama.
    - Las funciones anónimas no se pueden repartir entre procesos.
    - **Aliasing en el contorno:** la normalización en el infinito deja en Ψ el factor e^{i k r_m}, cuya fase gira ~25 rad en el borde inferior. Con 12 puntos por lado se perdían vueltas y salían índices −2 (que parecían polos). Se corrigió dividiendo por la forma asintótica en r_m, que es analítica y sin ceros.
    - Aun así, un único rectángulo grande daba 2, 4 u 8 según el muestreo y el tamaño, porque el borde superior es largo y |F| llega a 10²⁴. Troceando (franja central |Re ν| ≤ 2 y piezas a la derecha), cada pieza da 0 y no cambia al refinar.
  - *Comprobaciones que lo destaparon:* la simetría F(−ω*) = F(ω)*, que se cumple a 10⁻¹⁴, obliga a que las dos mitades den lo mismo. Con las mitades a 0 y el eje sin ceros, el total no puede ser 2, así que era muestreo.
  - *Segunda trampa, ya en el paso 16:* a 3,4 kHz la pieza 2 < Re ν < 12, 0,05 < Im ν < 4 dio 1 con 48 puntos por lado y 0 con 96. Es la escalera del átomo gravitatorio, que se acumula en ν_a justo bajo el borde inferior y hace girar la fase más deprisa de lo que resuelve un muestreo fijo. Desde entonces `radial.winding_converged` solo acepta un índice cuando dos muestreos seguidos (n, 2n, reutilizando puntos) coinciden.
  - *Paso 16 definitivo: 7/7.* Controles positivos 1 (sin axión) y 1 (con axión, γ = 0,58 kHz); ν_a = 6 y 3,4 kHz: 0 en todas las piezas, convergido; eje sin cambios de signo hasta 20 kHz; ε/2 y 192 puntos por lado: 0. Controles negativos: sin quitar e^{ikr_m} sale índice 3; con la rama principal de k, la simetría se rompe (1,0 frente a 10⁻¹⁴).
  - *Lección:* un índice del principio del argumento solo vale si no cambia al refinar el muestreo y al trocear el contorno. Un contorno largo sobre una función que crece en exponencial pierde vueltas sin avisar.
  - *Argumento físico de apoyo, no demostrado aquí:* si el sistema es autoadjunto con condición de decaimiento, que es lo esperable porque sale de una acción, ω² es real y las inestabilidades solo pueden estar en el eje imaginario. Es lo que se ve en los dos controles.
  - *Código:* `axion_ns/step16_radial_stability.py`, `radial.det_entire`, `radial.winding`.

- **[H19 · CONFIRMADA] Validación externa de los modos radiales en GR sin axión (crítica C de la tercera revisión; regla del §4).**
  - *Referencia:* Font et al. 2002, PRD 65, 084024 (arXiv:gr-qc/0110047), Tabla 2. Politropo N = 1 (Γ = 2), K = 100 (G = c = M☉ = 1), ρ_c = 1,28·10⁻³ en densidad de masa en reposo, M = 1,4 M☉, R = 14,15 km. Frecuencias de la teoría de perturbaciones en evolución acoplada (métrica dinámica): F = 1,442, H1 = 3,955, H2 = 5,916 y H3 = 7,776 kHz.
  - *Segunda fuente:* la tabla de Garching (wwwmpa.mpa-garching.mpg.de/rel_hydro/rotating_neutron_stars/tables.shtml, modelo B0 = A0 = BU0) da F = 1,458 y H1 = 3,971 kHz, sin decir de qué cálculo salen. Difiere un 1,1 % de Font et al. en F.
  - *Ecuación de estado:* p = Kρ², ε = ρ + p (Γ − 1 = 1). Perturbaciones adiabáticas con Γ₁ = Γ, así que c_s² = Γp/(ε+p) = dp/dε. En nuestras unidades K = 100·M☉²·KGEO (km², convertido a MeV/fm³).
  - *Predicción:*
    - (a) El fondo sale con M = 1,400 M☉ y R = 14,15 km (±0,01 km).
    - (b) `radial.interior` sin axión, sin cambiar nada, da F, H1, H2 y H3 dentro del 0,1 % de Font et al., que es el redondeo de sus cuatro cifras.
    - (c) Frente a Garching, F difiere un ~1 %. Si fuera así, su tabla probablemente viene de una evolución no lineal.
  - *Controles negativos:* Γ₁ = 2,1 en vez de 2 en las perturbaciones, y ε = ρ sin la energía interna en el fondo; los dos deben sacar F del margen.
  - *Si (b) falla,* las ecuaciones radiales en GR de `radial.py` (o su paso a números) tienen un error que el punto de retorno no veía, y todo el paso 15 queda en cuestión.
  - *Resultado (paso 17, 5/5):*
    - (a) M = 1,4002 M☉, R = 14,155 km.
    - (b) F = 1,4425, H1 = 3,9540, H2 = 5,9149, H3 = 7,7737 kHz: +0,034, −0,025, −0,019 y −0,029 % frente a Font et al. En absoluto: +0,5, −1,0, −1,1 y −2,3 Hz. F está dentro del redondeo de su tabla (±0,5 Hz); los sobretonos no, aunque por poco (corrección de la cuarta revisión: yo había escrito «dentro del redondeo» para los cuatro).
    - (c) Frente a Garching: F −1,06 % y H1 −0,43 %. Coincidimos con el cálculo de perturbaciones, no con esa tabla.
    - Controles negativos: Γ₁ = 2,1 mueve F un +12,2 %, y ε = ρ un −8,6 %.
  - *Qué valida y qué no:* valida el sistema radial en GR derivado desde la acción (`radial.interior`: ξ, Δp, δλ y δΦ), su paso a números y las condiciones en el centro y en la superficie, con el axión apagado. No valida los términos del axión ni el empalme exterior con la cola del condensado, que no tienen referencia publicada. Eso sigue siendo lo que el grupo debería revisar.

- **[Errata · cuarta revisión] Dónde se anula el amortiguamiento en el umbral (paso 14).**
  - *Lo que escribí en la ronda anterior:* «el amortiguamiento se anula en Re w − 1 = 2,6·10⁻⁵, antes de llegar a ω = m_a». Era el último punto del barrido, donde |Im w| = 9,4·10⁻⁶ ≠ 0. Error mío, introducido al responder a otra crítica.
  - *Correcto, con la raíz doble calculada (g = 0, dg/dk = 0):*
    - λ² = 10⁻⁴: colisión en x₀ = 0,8594224655, k = −0,0012944 i, w − 1 = −8,3769·10⁻⁷ (por debajo del umbral, = k²/2). El virtual cruza k = 0 en x₀ = 0,8594231785.
    - λ² = 10⁻³: colisión en x₀ = 0,8514671 (no 0,8525: aquello era un punto de la rejilla), w − 1 = −7,32·10⁻⁵. Cruce de k = 0 en 0,8515243.
  - *Secuencia:* el cuasi-normal baja por debajo de m_a todavía amortiguado. Los polos chocan en el eje (w < 1) y quedan dos virtuales; uno cruza k = 0 (w = 1) y pasa a ligado. El revisor obtuvo los mismos números de forma independiente.
  - *Otras correcciones de la misma revisión:*
    - El modelo de la Sec. IV no es la linealización consistente en θ = 0 (allí ∂m*/∂a = 0): combina m_a²(1 − α) con un acoplo constante. La inestabilidad es propiedad de ese modelo fenomenológico, y su umbral no depende del acoplo.
    - «Cruce evitado» a 3,5 kHz pasa a «sugiere»: hay que seguir las ramas.
    - El defecto cuántico es «casi constante».
    - La robustez numérica no es incertidumbre física.
  - *Lección:* una cifra «donde ocurre X» no se lee de un barrido; se resuelve la condición de X. Y una frase añadida para responder a una crítica necesita la misma verificación que el resto.

- **[H21 · CONFIRMADA] Cruce evitado entre F y el nivel n = 1 del átomo gravitatorio en la estrella realista.**
  - *Lo que hay:* a ν_a = 3,5 kHz, dos ligados (3,4040 y 3,4544 kHz) con carácter mezclado (0,22 y 0,75 de fluido). Un solo valor de ν_a no demuestra nada (cuarta revisión).
  - *Método:* para ν_a en una malla de ~3,46 a 3,70 kHz, los dos ligados más bajos, como raíces reales de det bajo el umbral (cambio de signo + brentq), y la fracción fluida de cada uno.
  - *Predicción:*
    - (a) La separación Δν(ν_a) tiene un mínimo > 0 cerca de 3,5 kHz, de unas decenas de Hz, que no baja al refinar la malla.
    - (b) Los caracteres se intercambian a través del mínimo. Con ν_a por encima del cruce, el inferior es F (fluido, > 0,5) y el superior el átomo; por debajo, al revés, porque el nivel n = 1 sigue a ν_a y F casi no se mueve.
    - (c) Lejos del cruce, uno sigue al nivel n = 1 (ν ≈ ν_a − cte·α²) y el otro a F (casi independiente de ν_a).
  - *Si (a) o (b) fallan,* «cruce evitado» se retira del informe.
  - *Resultado (paso 19, 2/2):* en 15 valores de ν_a (malla refinada), la separación mínima es de 49,4 Hz en ν_a = 3,511 kHz. El carácter se intercambia de forma continua: a 3,46 kHz, 0,04 / 0,93 de fluido; a 3,70 kHz, 0,89 / 0,07. La mezcla 50/50 está hacia 3,534 kHz, algo por encima del mínimo, porque F también sube con ν_a. Es un cruce evitado.

- **[H22 · CONFIRMADA en la región explorada] ¿Hay una familia física de resonancias axiónicas muy amortiguadas? Recuento en el semiplano amortiguado (ν_a = 6 kHz).**
  - *Método:* principio del argumento sobre det, sin polos (Ψ normalizada en el infinito, integrando las semillas hacia fuera, que es lo estable para Im ω < 0, con el rayo complejo para la onda saliente), en piezas de Re ν ∈ [6,05; 12] y Im ν ∈ [−1,5; −0,002] kHz. Índice convergido al doblar el muestreo.
  - *Predicción:*
    - (a) El índice es igual al número de modos fluidos cuasi-normales de esa región que encuentra Muller (H1 en 8,119 − 0,0036 i y los sobretonos que caigan dentro), sin ceros adicionales: no hay familia axiónica en esa región.
    - (b) *Control positivo:* con la normalización antigua del lapso (Φ desplazado 1,6·10⁻³), el índice sube en el número de resonancias de cavidad que vimos (6,585 − 0,563 i, 7,304 − 0,748 i, …). Es decir, el recuento detecta resonancias muy amortiguadas cuando existen, aunque sean artefactos.
  - *Si (b) falla,* el recuento no es sensible a esa familia y (a) no prueba nada.
  - *Resultado (paso 20, 2/2):*
    - (a) Índice 2 (piezas 1, 1, 0, 0, convergidas): H1 = 8,1192 kHz − 3,60 Hz i (fluido 0,97) y H2 = 11,6786 kHz − 21,70 Hz i (fluido 0,88). Ningún cero más: no hay familia axiónica en Re ν ∈ [6,05; 12], Im ν ∈ [−1,5; 0) kHz.
    - (b) Con la normalización antigua, el índice sube a 8: +6 en las piezas muy amortiguadas, las resonancias de cavidad.
  - *Fuera de la región* (|Im ν| > 1,5 kHz o Re ν > 12 kHz) no hemos mirado.
  - *De paso,* el paso 20 guarda Φ(∞) = 1,61·10⁻³ con la normalización antigua y la fracción de masa de la cola, 0,485 %. Ya no hay cifras tecleadas en el recuadro de la corrección.
  - *El «~0,16 %» de desplazamiento por la corrección* salía de un solo modo. Con los datos va del 0,03 % al 0,19 % (mediana ~0,1 %) en las 36 frecuencias del paso 10, y así lo dice ahora el informe.

- **[H29 · CONFIRMADA] Fallo real destapado por H25: el arranque del interior nunca integraba (2026-11-08).**
  - *Observación:* con `_ok`, `radial.interior` lanza en el primer tramo (BDF, r = 10⁻³ → 0,5 km) con «Required step size is less than spacing between numbers», a cualquier frecuencia: real, compleja, por encima o por debajo del umbral, con las dos semillas.
  - El código antiguo no miraba `status`: tomaba `s.y[:, -1]`, que es el valor inicial en r = 10⁻³, y lo usaba como valor inicial en r = 0,5 km. Así, todos los resultados radiales (pasos 15–22) arrancaban en r = 0,5 km con la semilla pensada para r = 10⁻³.
  - *Por qué los resultados parecían buenos:* la parte irregular que mete ese arranque decae hacia fuera (~1/r²) frente a la regular (~r), y queda suprimida en ~(0,5/R)³ ~ 10⁻⁴. Eso es compatible con el 0,03 % de acuerdo con Font et al. y con el 0,01 % del punto de retorno.
  - *Hipótesis:* el fallo es del paso inicial de BDF con `atol = 1e-40` y componentes nulas en la semilla, no de las ecuaciones.
  - *Predicciones:*
    - (i) Con otro integrador o tolerancia en el primer tramo, la integración llega a r = 0,5 km.
    - (ii) Con el arranque corregido, las frecuencias cambian ~10⁻⁴ relativo o menos, y el acuerdo con Font et al. no empeora.
    - (iii) Hay que comprobar si `axgr` (pasos 9–10, no radiales) tiene el mismo patrón.
  - *Resultados parciales:*
    - (i) Confirmada. BDF falla en el primer paso con atol 1e-40 y 1e-30; llega con atol 1e-20. DOP853 llega en 61 pasos (semilla fluida) y 118 (axiónica), con el mismo resultado que BDF con 1e-20. El comentario de que el centro era «rígido» era falso.
    - (iii) Confirmada: el mismo fallo silencioso estaba en `axstar.interior` (paso 9, Cowling) y en `axgr` (paso 10, métrica dinámica). Corregidos con DOP853 y `_ok`.
    - (ii), punto testigo a ν_a = 6 kHz: F pasa de 3,450531 a 3,449212 kHz (−1,32 Hz, −3,8e-4) y H1 de 8,119209 − 3,6023i Hz a 8,114832 − 3,6495i Hz (−4,38 Hz; Im +1,3 %). El orden de magnitud es el previsto, y es mucho mayor que el «0,004 %» de los controles del integrador. Esos controles no lo podían ver: la variante «r0 = 1e-4 km» no cambiaba nada porque el arranque siempre era en 0,5 km.
  - *Cierre (2026-11-09): pasos 9, 10 y 15–24 recalculados con el arranque corregido.* (ii) confirmada:
    - Radiales (pasos 15–24): F a 6 kHz 3,450531 → 3,449212 kHz; H1 8,119209 − 3,6023i → 8,114832 − 3,6495i (Re en kHz, Im en Hz); F a 3,4 kHz 3,410292 − 0,5755 → 3,409091 − 0,5591. Desviación frente a Font et al. igual a 10⁻⁸. Los controles del integrador mueven ahora ≤ 10⁻⁶ relativo (antes «0,004 %», que era el propio defecto).
    - Paso 9 (Cowling): Re de las 36 notas idéntico a la precisión guardada; Im cambia ≤ 10⁻³ Hz.
    - Paso 10 (métrica dinámica): Re idéntico a la precisión guardada; Im cambia ≤ 1,3·10⁻³ relativo (< 10⁻³ Hz). Las 9 comprobaciones pasan con los mismos textos salvo la convergencia (4·10⁻⁹ frente a 6·10⁻⁹).
    - Comprobaciones: 190/195 (fallan las 3 discrepancias con el paper ya conocidas del paso 4, H23 del paso 20 y H23b(ii) del paso 21, ambas por la retirada de H23b).
  - *Efecto secundario de la corrección (2026-11-08):* con el primer tramo integrado de verdad, el determinante de los pasos 9–10 tiene un suelo de ruido de ~10⁻⁹|z| (traza de Muller en p1, ν_a = 6 kHz: z oscila en el noveno decimal con |det| ≈ 5·10⁻¹¹). Con `tol = 1e-11` Muller agotaba sus 40 pasos: en el paso 9 la fila quedaba en nan (el `except` lo tragaba) tras ~12 min por modo, y en el paso 10 se perdían 40 evaluaciones antes de caer a `tol = 1e-9`. Ambos usan ahora `tol = 1e-9` (< 10⁻⁵ Hz).
  - *Causa de la lentitud (2026-11-08):* no era rigidez. Con `atol = 1e-40` y componentes que arrancan en 0 (la U de la semilla axiónica), DOP853 necesitaba ~9·10⁴ evaluaciones en 10⁻³ → 0,5 km (16 s por determinante). En `axgr` (paso 10) ni siquiera terminaba: «Required step size is less than spacing between numbers», que `_ok` detectó. Medido el estado en r = 0,5 km frente a `atol = 1e-40`:
    - `axstar` (3 frecuencias, 2 semillas): `atol = 1e-18` coincide a ≤ 3·10⁻¹⁰ relativo con 600–1800 evaluaciones; `1e-22` ya cuesta 10⁴–10⁵.
    - `axgr` (det completo a 7,95 y 2,55 kHz): `atol` de 10⁻¹² a 10⁻²¹ dan el mismo det a 4·10⁻⁸ relativo (el ruido de rtol = 1e-10, en un det que cancela cerca del cero); `1e-18` tarda 98 s a 2,55 kHz y `1e-15` 9 s. Se usa `ATOL0 = 1e-15`.
    - Con el tramo rápido, Muller del paso 9 (p1, 6 kHz) converge en 11 evaluaciones; con rtol 1e-11 en el interior la raíz cambia 7·10⁻⁹ relativo en Re y 1,4·10⁻⁷ en Im.
  - *Segundo atasco, en el tramo 0,5 km → R de `axgr` (2026-11-09):* el recálculo del paso 10 llevaba 7,5 h con un solo proceso vivo. Trazando las filas por separado: con `atol = 1e-40` en ese tramo, una evaluación del modo f acoplado tarda ~20 s a ν_a = 11 kHz, ~45 s a 12, ~125–200 s a 13 y más de 20 min a 15 (la semilla axiónica; las fluidas tardan 2 s). Las filas de 6–10 kHz terminan en 8–15 min. Antes de H29 no se veía porque el tramo arrancaba con el valor inicial sin integrar.
    - *Hipótesis:* es el mismo mecanismo que en el primer tramo: con un atol absoluto ínfimo, componentes pequeñas frente a las demás obligan a pasos diminutos. Un atol relativo a la escala de la solución, `ATOL0·max|y(0,5 km)|`, da las mismas raíces.
    - *Predicciones:* (a) |F| cambia por debajo de su ruido de rtol (~10⁻⁷ relativo) entre los dos atol; (b) las raíces del paso 10 a ν_a = 6, 10 y 12 kHz, comparadas con las obtenidas con 1e-40, cambian < 10⁻⁷ relativo; (c) la fila de 15 kHz baja a minutos.
    - *Resultado de (a):* a ν_a = 13 kHz (z = 2 kHz, acoplado) F con 1e-40 frente a ATOL0 = 1e-15 relativo: 6·10⁻⁷; entre 1e-13 y 1e-15: 1,7·10⁻⁷. A 15 kHz, 1e-13 y 1e-17 frente a 1e-15: 1,6·10⁻⁷ y 1,5·10⁻⁷, sin tendencia con atol: es el ruido de rtol = 1e-10 en un F que cancela. Tiempos: 1e-40 201 s, 1e-15 40 s, 1e-13 18 s (13 kHz); 15 kHz con 1e-15 39 s.
    - *Resultado de (b), CONFIRMADA:* raíz con `ATOL0·max|y|` frente a la raíz con 1e-40 (Muller completo, mismas semillas): f acoplado a 10 kHz 6,8·10⁻⁹ relativo; f acoplado a 12 kHz 1,3·10⁻⁹; p1 acoplado a 6 kHz 3,3·10⁻¹⁰; p2 acoplado a 10 kHz 2,4·10⁻⁹ (con 1e-13: 4,3·10⁻⁹). Todo por debajo de la tolerancia de Muller (10⁻⁹|z| salvo ruido). Se usa `ATOL0·max|y(0,5 km)|` en `axgr.basis`; solo lo usa el paso 10.
    - *Resultado de (c):* el paso 10 completo baja de > 8,5 h (abortado con la fila de 15 kHz sin terminar) a 29 min.

- **[H25 · CONFIRMADA en lo que importa; su predicción (i) refutada] Raíces y contornos con garantías explícitas (sexta revisión, punto 4).**
  - *Hallazgo de la revisión, comprobado:*
    - `radial.muller` devuelve su última aproximación sin comprobar nada: no lanza `RuntimeError`, así que los `except RuntimeError` de los pasos 20–21 eran código muerto.
    - Ningún `solve_ivp` de `radial.py` mira `.success`.
  - *Cambio:*
    - Muller lanza `RuntimeError` si no converge en `maxit` o si el residuo normalizado `|F(z)|/|F(z(1+10⁻⁶))|` supera 0,1: con un cero simple el cociente es el paso de Newton pendiente en unidades de 10⁻⁶|z|, así que 0,1 exige un error < 10⁻⁷|z| (< 1 mHz a 8 kHz).
    - *Ajuste tras el primer recálculo:* con el umbral inicial 10⁻² el paso 15 se detuvo en el empalme lejano de H1 (|θ0| < 10⁻⁶): Muller había convergido (|dz| < 10⁻⁹|z|) pero el ruido de det fija el cociente en 1,3·10⁻², es decir un error ~10⁻⁸|z| ≈ 0,1 mHz. Era el umbral el que estaba mal, no la raíz: 0,1 sigue separando una raíz (cociente ≪ 1) de un punto que no lo es (~1).
    - Todo `solve_ivp` de `radial.py` lanza si `status < 0`.
    - Cada recuento publica su salto de fase máximo entre muestras.
  - *Predicción:* se repiten los pasos 15–22 y todas las raíces publicadas siguen ahí (mismos dígitos), ninguna integración falla y los saltos de fase máximos son < π/3 (lo que pide `winding`).
  - *Lo que no cambia:* doblar el muestreo hasta que el índice no cambie sigue siendo una heurística, no una cota rigurosa. Lo decimos así.
  - *Resultado (2026-11-09):*
    - La predicción «mismos dígitos, ninguna integración falla» se refutó de la mejor forma: las guardas destaparon H29 (el primer tramo del interior nunca integraba) en `radial`, `axstar` y `axgr`, y además que `atol = 1e-40` ahogaba al integrador en componentes que arrancan en 0 (en `axgr` ni terminaba). También el control de onda entrante del paso 22 en el nivel ligado, que antes usaba un resultado a medias (1,5·10⁹), y el Muller de los pasos 9–10 con `tol = 1e-11`, inalcanzable con el ruido corregido.
    - Muller con residuo destapó que los «ceros profundos» de H23b nunca habían convergido: H23b retirada.
    - Con todo corregido, las raíces publicadas siguen ahí con desplazamientos de Hz (H29) y todas las integraciones terminan. Saltos de fase máximos entre muestras: 1,04 y 0,94 rad en el paso 16 (6 y 3,4 kHz); 0,94, 0,98 y 0,94 rad en las regiones principal, franja y profunda del paso 20. Todos por debajo de π/3 ≈ 1,047, aunque el de 6 kHz por poco.
    - Sigue siendo heurística la convergencia del recuento al doblar el muestreo.

- **[H26 · CONFIRMADA] Recuento de la franja casi real −2 Hz < Im ν < 0 (sexta revisión, punto 1).**
  - El paso 20 contaba en `Im ν ≤ −0,002` kHz y el texto decía `< 0`. Se añaden dos piezas: `6,05 ≤ Re ν ≤ 12`, `−0,002 ≤ Im ν ≤ −10⁻⁵` kHz.
  - *Predicción:* índice 0. Los modos fluidos conocidos están en −3,6 y −21,7 Hz, y un modo con |Im ν| < 2 Hz a ν_a = 6 kHz no tiene motivo.
  - Lo que queda fuera se dice: |Im ν| < 0,01 Hz, Re ν < 6,05 kHz y Re ν > 12 kHz.
  - *Resultado (paso 20, 2026-11-09):* índice 0 en las dos piezas, estable al doblar el muestreo; salto de fase máximo 0,98 rad.

- **[H27 · CONFIRMADA] Sensibilidad a la inconsistencia termodinámica de los ajustes BSk26 (sexta revisión, punto 2).**
  - *Medido:* con los ajustes ε(n) y P(ρ), `n dε/dn /(ε + p) − 1` vale 1,3e-4 (p = 1), −7,5e-5 (10), −2,1e-4 (100) y 1,4e-3 (500 MeV/fm³).
  - El código usa `c_s² = dp/dε` sobre el ajuste y de ahí `δn/n = δp/(c_s²(ε + p))`, que supone la identidad.
  - *Prueba:* repetir F y H1 (ν_a = 6 kHz) y F (3,4 kHz) con la otra definición, `c_s² = n (dp/dn)/(ε + p)`.
  - *Predicción:* las frecuencias se mueven ~10⁻⁴–10⁻³ relativo (del orden del desajuste en el centro), mucho más que el 10⁻⁶ de los controles del integrador. Si es así, esa es la incertidumbre dominante del sector fluido y se dice.
  - *Resultado (paso 23, 2026-11-09, con el arranque H29 corregido):* con `c_s² = n dp/dn/(ε + p)`, Re ν se mueve 5,8·10⁻⁴ en F (−2,01 Hz), 1,7·10⁻⁴ en H1 (−1,36 Hz) y 5,9·10⁻⁴ en F a 3,4 kHz (−2,00 Hz). Im ν cambia 2,6·10⁻³ relativo en H1 y 1,4·10⁻² en F (3,4 kHz). Desajuste en el centro (p_c = 100 MeV/fm³): −2,1·10⁻⁴. Es ~10³ veces lo que mueven los controles del integrador (≤ 10⁻⁶ tras H29), así que es la incertidumbre dominante del sector fluido medida. Controles: con P(ρ) desplazado un 1 % en lg ρ el desajuste sube a 0,12; con la media geométrica de las dos definiciones el desplazamiento es la mitad, así que viene de c_s².
    - El Im ν de F a 3,4 kHz es el más sensible (1,4 %): el modo está a 9 Hz del umbral, lo que sugiere que su anchura es muy sensible a la distancia al umbral (no comprobado).

- **[H28 · CONFIRMADA, con un primer ajuste fallido] Amortiguamiento desde la dispersión a frecuencia real (sexta revisión, punto 3; paso 24).**
  - *Método independiente del plano complejo:* a ν real se lanza una onda de axión entrante y se mide `S(ν) = −W[u, ψ_in]/W[u, ψ_out]`, con ψ normalizadas a `e^{±i(kr + η ln r)}/r`. Cerca de un modo, arg S gira 2π con forma de Breit–Wigner, `arg S = c₀ + c₁(ν − ν_r) + 2 arctan((ν − ν_r)/(Γ/2))`, y el ajuste da ν_r y Γ/2 sin buscar raíces complejas.
  - *Predicción:*
    - (a) Γ/2 coincide con −Im ν de Muller dentro del 1 % para H1 (6 kHz, 3,6 Hz) y F (3,4 kHz, 0,58 Hz), y ν_r con Re ν dentro de Γ/10.
    - (b) |S| = 1 a 10⁻⁸. Las ecuaciones son reales, así que esto comprueba la numérica del exterior, no la física.
  - *Controles negativos:* (1) fuera de resonancia (desplazado 20Γ), arg S gira < 0,5 rad; (2) con la normalización antigua del lapso, la resonancia de dispersión ya no coincide con el modo de la normalización corregida.
  - *Límite:* usa las mismas ecuaciones de perturbación; no es una validación de ellas, sino de la continuación compleja y de la búsqueda de raíces.
  - *Resultado (2026-11-09, con el arranque H29 corregido):*
    - Primer intento (41 puntos, fondo lineal en ±10 anchuras): H1 coincide a 2,5·10⁻⁶, pero F (3,4 kHz) sale un 26 % fuera, con residuo de 3 rad: el ajuste no cerraba. F está a 9 Hz del umbral, 16 anchuras, y ahí la fase de fondo (∝ √(ν − ν_a)) se curva. No es un fallo del cálculo de S sino del modelo de ajuste.
    - Cambio: fondo polinómico de grado 1–4 en semiventanas de 10, 3, 2 y 1,5 anchuras, con 61 puntos; el resultado es grado 4 en ±1,5 y su error la diferencia con grado 3. Para F la escalera converge de forma monótona: lineal ±10 → 0,16 % pero con residuo 2 rad (acierto casual); grado 2 ±1,5 → 0,43 %; grado 3–4 ±1,5 → −0,0026 %, residuo 2·10⁻⁶ rad, y grado 3 frente a 4 cambia la anchura 2·10⁻⁷. H1 (umbral a 579 anchuras) da lo mismo con cualquier fondo (≤ 2·10⁻⁵).
    - (a) Confirmada: Γ/2 = −Im ν de Muller a 0,002 % (H1) y 0,0026 % (F); ν_r a ≤ 5·10⁻⁵ anchuras de Re ν. (b) |S| = 1 a 3·10⁻¹⁶. Controles: fuera de resonancia arg S se aparta de una recta 0,14 rad; con la normalización antigua del lapso, la resonancia de H1 cae a 3,6 anchuras del modo corregido.
    - *Lección:* cerca de un umbral, un Breit–Wigner con fondo lineal no basta; hay que mostrar la convergencia en el modelo de fondo, no elegir un ajuste.

- **[H24 · CONFIRMADA] La condición exterior no depende del rayo complejo ni del punto de partida (segunda crítica, punto C; paso 22).**
  - *Premisa:* `radial.exterior_psi` impone la onda saliente con la forma asintótica `e^{i(kr + η ln r)}/r`, que ya lleva la fase coulombiana η, en `r_m + S e^{iφ}`, con `|k|S = n_decay = 40`, y la integra hacia dentro por el rayo φ = π/2 − arg k. En ese rayo la onda saliente crece hacia dentro y la entrante se atenúa. Así, el error del desarrollo asintótico truncado (O(1/(kr)²)) y el de la fase se suprimen por ~e^{−2·n_decay}. Si es así, el cociente L = ψ'/ψ en r_m no debe depender ni del ángulo ni del punto de partida.
  - *Predicción:*
    - (a) Girar el rayo dφ = ±0,4 rad cambia L menos de 1e-8 relativo, en H1, en el antiguo artefacto 6,585 − 0,563i, en un cero profundo (6,29 − 4,48i) y en un nivel ligado (5,944 kHz).
    - (b) Pasar de n_decay = 40 a 60 cambia L menos de 1e-8.
  - *Controles negativos:* (1) con la onda entrante (sheet = −1), L cambia O(1); (2) con n_decay = 1 el truncado asintótico deja de suprimirse y L cambia mucho más que en (a)–(b).
  - *Consecuencia para H23:* si (a)–(b) pasan también en el punto profundo, la dependencia del empalme del paso 21 no viene del exterior, sino de despreciar la cola de θ₀.
  - *Resultado (paso 22, 4/4; `results/radial_contour.json`):*
    - (a) Girar el rayo ±0,4 rad cambia L como mucho 6,5e-12 (el nivel ligado; ~1e-14 en los tres puntos por encima del umbral).
    - (b) Con n_decay = 60, como mucho 9,3e-13.
    - Controles negativos: con la onda entrante, L cambia al menos un 200 %; con n_decay = 1, al menos 2,3e-4.
    - El punto profundo pasa igual que los demás. Por tanto, el exterior queda descartado como causa de que los ceros del paso 21 dependan del empalme, y lo que queda es la cola de θ₀ despreciada entre el empalme y el infinito (sin probar aún).

- **[H23 · NO DECIDIDA (H23b retirada el 2026-11-09: no concluyente)] ¿Análogo radial de los modos axiónicos muy amortiguados de la Tabla III de la secuela? (quinta revisión)**
  - *Dato:* la Tabla III del Paper II (l = 2, Cowling) da, a ν_a = 6 kHz, a0 = 9,0 − 3,8 i kHz y a1 = 27,95 − 3,61 i kHz. El recuento del paso 20 llegaba solo a Im ν = −1,5 kHz, así que a0 queda fuera: «no hay familia axiónica» solo valía en esa franja.
  - *Método:* el mismo recuento (convergido al doblar el muestreo) en Re ν ∈ [6,05; 12], Im ν ∈ [−5; −1,5] kHz. Si el índice es > 0, se localiza cada cero con Muller, y solo cuenta como modo si (i) |F| → 0 y (ii) se mueve menos de un 0,1 % al cambiar el radio de empalme (la prueba que retiró los artefactos de H17).
  - *Predicción:* no tengo una razón fuerte para ninguno de los dos resultados. Para l = 0 no hay barrera centrífuga, y en el interior (θ = π) m_eff² > m_a², que hace de barrera; los modos de la Tabla III podrían ser propios de l ≥ 1 o de Cowling. Lo dejo como pregunta abierta y lo decide el recuento:
    - (a) índice 0: no hay análogo radial en esa región;
    - (b) índice > 0 con ceros robustos: lo hay, y se compara su posición con a0.
  - *Control:* con la normalización antigua del lapso, el recuento de esa región debe cambiar si las resonancias de cavidad llegan hasta ahí; si no cambia, se dice.
  - *Primer resultado (paso 20):* ni (a) ni (b). El recuento da índice 2 en la pieza Re ν ∈ [6,05; 9] kHz, pero los ceros que encuentra Muller (≈ 6,29 − 4,48i y 7,32 − 4,78i kHz) no tienen fluido (fracción ~1e-14) y se mueven un 33 % y un 13 % al empalmar en r = 84 (θ₀ = 1e-5) en vez de en r = 117 (final del fondo, θ₀ nunca baja de 1e-7). Desde semillas distintas, Muller converge a puntos separados 0,002–0,004 kHz con tol = 1e-9: F está mal condicionada ahí. Con el lapso antiguo, el índice de la región profunda es 0.
  - *H23b (antes de probarla):* esos ceros son artefactos del empalme del campo, no modos de la estrella.
    - *Predicción:* (i) control: los modos fluidos H1 y H2 se mueven < 0,1 % con el mismo cambio de radio; (ii) los ceros profundos se mueven > 5 % también con un tercer radio (θ₀ = 1e-6).
    - Si (i) falla, el cambio de radio estropea todo y la prueba no discrimina.
    - Si (ii) falla, el cero es estable entre 117 y el tercer radio y hay que tomarlo en serio.
    - No hay un radio mayor que 117 sin extender el fondo, y eso queda pendiente.
  - *Revisión (2026-11-09, tras H25/H29): H23b RETIRADA, queda no concluyente.* Con Muller obligado a converger, ninguna semilla de la región profunda converge (pasos 20 y 21: lista de ceros vacía; la comprobación (ii) del paso 21 falla porque no queda nada que mover). Traza desde los antiguos ceros 6,29 − 4,48i y 7,32 − 4,78i (ν_a = 6 kHz, empalme por defecto): |F| oscila entre 3·10⁻¹³ y 6·10⁻¹² en toda la vecindad, sin bajar al acercarse; Muller se queda vagando en un entorno de ~10⁻⁶ kHz sin cumplir el criterio en 30 pasos. Es decir: F está en su suelo de ruido en esa región y los «ceros» del paso 20 anterior (y sus desplazamientos del 13–33 % con el empalme) eran salidas de un Muller que no había convergido, porque entonces no se comprobaba. Ese desplazamiento no prueba nada. El índice 2 del recuento sigue ahí, pero no sabemos si cuenta ceros reales de F o estructura del ruido. **No decidimos nada en esa región.**
    - Para decidir haría falta más precisión en Im ν ≈ −4,5 kHz: integrar hacia dentro desde el exterior (`det_entire(inward=True)`), o aritmética de más dígitos, y un fondo extendido hasta θ₀ < 10⁻⁹.
  - *Resultado original (paso 21, 4/4; `results/radial_deep.json`, ya sustituido):* H23b confirmada.
    - (i) Control: H1 y H2 se mueven ~1e-7 % al empalmar en r = 84 o r = 101 en vez de 117.
    - (ii) Los dos ceros profundos se mueven un 17–20 % con cada radio. Además, Muller desde el mismo punto de partida no repite el destino del paso 20 (6,29 − 4,48i iba a 8,28 − 6,10i allí y a 4,87 − 5,11i aquí): F está mal condicionada en esa región.
    - Controles negativos: con onda entrante, H1 deja de ser cero (cociente 0,15 frente a 3e-7). Empalmando en la superficie, H1 se mueve un 0,003 %: la prueba sí ve quitar la cola del campo.
    - *Conclusión:* son artefactos del empalme. El índice 2 del paso 20 cuenta ceros de nuestra F, no modos de la estrella. **El método no decide si hay un análogo radial de a0**: la comprobación H23 del paso 20 queda en FAIL, a propósito.
    - *Siguiente paso posible:* extender el fondo hasta que θ₀ < 1e-9 y repetir el recuento con empalmes que ya no muevan los ceros. Por qué falla, sin probar: para Im ν ≈ −4,5 kHz la onda saliente crece como e^{|Im k| r}, y la cola de θ₀ que despreciamos al empalmar (~1e-6) se amplifica por encima del orden 1.

- **[H20 · CONFIRMADA] El «defecto cuántico» de la escalera del átomo gravitatorio (ν_a = 6 kHz, paso 15).**
  - *Observación:* n − n_eff = −0,012; 0,010; 0,021; 0,028; 0,033 para n = 2…6, con `n_eff = α_g/√(2(1 − ν/ν_a))`, la fórmula hidrogenoide no relativista.
  - *Hipótesis:* la dependencia en n es un artefacto de esa fórmula. El parámetro de la ecuación de Whittaker exterior, ya derivado y verificado en el paso 5 (Ec. A14), es `κ = α(1 − 2q²)/q`, con `q² = 1 − x²` y `x = ν/ν_a`. Con κ, los niveles siguen una ley de Rydberg `κ_n = n − δ` con δ casi constante. El desfase δ lo fija la región interior (la estrella y el campo fuerte); para l = 0 el término 1/r² del desarrollo es supercrítico (μ_W² = ¼ − 8α² < 0), así que no lo da el desarrollo asintótico.
  - *Predicción:*
    - (a) n − κ_n es constante dentro de ±0,005 para n = 2…6. Hecha a mano con los n_eff: ≈ 0,057.
    - (b) Lo que queda sigue Rydberg–Ritz: `δ_n = δ₀ + δ₂/(n − δ₀)²`, con |δ₂| pequeño.
  - *Contraste:* con n_eff, la misma prueba de constancia falla (rango de 0,045).
  - *No se ajusta nada:* α_g y ν_n salen de `results/radial_star.json`.
  - *Resultado (paso 18, 4/4):*
    - (a) n − κ_n = 0,0579; 0,0570; 0,0568; 0,0566; 0,0565: constante dentro de 0,0013, sin ajuste.
    - (b) Ritz: δ₀ = 0,0564, δ₂ = 0,0055, residuo 1·10⁻⁵.
    - Controles negativos: con n_eff hidrogenoide el rango es 0,045; con el Coulomb newtoniano α/q, 0,048.
  - *Conclusión:* la escalera no tiene ninguna anomalía. Es un átomo de Rydberg con defecto cuántico δ ≈ 0,056 que pone el interior. La «desviación creciente» venía de usar la fórmula no relativista con un α_g = 0,27 que no es pequeño.
  - *Abierto:* predecir δ₀ desde el interior (fase de dispersión de onda s en la región de campo fuerte) y ver cómo cambia con ν_a. Antes de la corrección del lapso, δ ≈ 0,025: el desfase es sensible a cómo se empalma el interior, y por eso sirve como diagnóstico.

### Revisión externa del informe principal (versión 3, 2026-11-09)

Cinco puntos: (1) rama de k en `axstar.exterior_L`; (2) `exterior_L` y `axgr.zerilli_amplitudes` no miran el éxito de `solve_ivp`; (3) «9/9» del paso 10 incluye dos entradas que no pueden fallar, y la convergencia solo se prueba en el modo f a 6 kHz; (4) acuerdo de Cowling aproximado (ya declarado); (5) el texto dice «tres FAIL» y hay cinco (tecleado a mano).

- **[H31 · CONFIRMADA] La rama de k en `exterior_L` no afecta a los resultados.**
  - *Hallazgo, comprobado:* `k = √(ω² − m_a²)` con la rama principal da Im k < 0 por debajo del umbral cuando el modo está amortiguado (ν = 2,102 − 0,001i kHz, ν_a = 6: k = 7,8·10⁻⁶ − 0,118i). La corrección de signo solo actuaba si Re k ≈ 0. Se arranca, pues, con la solución que crece hacia fuera.
  - *Hipótesis:* la integración hacia dentro recorre ~40 longitudes de decaimiento (r_inf = r + 40/|k|) y la solución que crece hacia fuera se atenúa ~e⁻⁸⁰ frente a la buena, así que L = ψ'/ψ no cambia.
  - *Predicción:* con la rama que decae, L cambia < 10⁻¹⁰ relativo a cualquier ν por debajo del umbral; por encima no cambia nada (la rama ya es la saliente). Control negativo: arrancando a solo ~2 longitudes de decaimiento la diferencia debe ser grande.
  - *Resultado preliminar (prueba suelta):* 2,102 − 0,001i: 2·10⁻¹⁶; 2,4 − 0,01i: 1·10⁻¹⁴; 5,0 − 0,1i: 1·10⁻¹³; por encima (7,4 − 0,001i y 11,2 − 0,01i): 0.
  - *Cambio:* por debajo del umbral (Re(ω² − m_a²) < 0) se toma la rama con Im k > 0, explícitamente. Paso 25 con la prueba y sus controles.
  - *Resultado (paso 25):* por debajo del umbral, con 4 frecuencias (hasta 5,9 − 0,5i kHz), L de la rama antigua frente a la nueva: ≤ 3·10⁻¹³; por encima, 0. Controles: arrancando a 2 longitudes de decaimiento la rama cambia L un 100 %; la onda entrante por encima del umbral, un 200 %. Pasos 9 y 10 recalculados con la rama nueva: frecuencias idénticas; Im cambia ≤ 2,4·10⁻⁶ Hz (paso 10) y solo en amortiguamientos nulos (paso 9, ver H32).
- **[H32 · CONFIRMADA, con un hallazgo] Guardas en las integraciones que quedaban.** `exterior_L` y `zerilli_amplitudes` lanzan si `solve_ivp` no termina. *Predicción:* los pasos 9, 10 y 15 terminan sin error y con las mismas cifras (las guardas solo actúan si algo falla).
  - Repasando todos los `solve_ivp` del código vigente quedaban cinco más sin guarda: el fondo de `axstar.Star` (el disparo), tres en `fmodes` (fondo, perturbaciones y Zerilli, paso 8), el fondo del paso 8 y el del paso 6. Todos lanzan ahora.
  - *Hallazgo:* la guarda del fondo saltó en los dos politropos de referencia (Font et al., paso 17; Lindblom-Mendell-Ipser, paso 10): el integrador se para justo en la superficie, cuando p llega al umbral p_min de la EOS y el lado derecho salta de la materia al vacío («Required step size…» en r = 14,1548 km, p = 1,0001·p_min). Es la llegada a la superficie: el código antiguo usaba esa solución y R sale de ahí. Se acepta explícitamente ese caso (p ≤ 1,0002·p_min) y cualquier otro fallo lanza. Paso 17 recalculado: M, R y las cuatro frecuencias idénticas, cifra a cifra.
  - Recalculados los pasos 1–9, 14, 15, 17, 18, 21–24 con todas las guardas: ninguna salta (salvo la superficie de arriba). Todos los JSON radiales idénticos cifra a cifra. Paso 9: las frecuencias idénticas; cambian solo tres amortiguamientos que valen cero (por debajo del umbral, en Cowling no hay ondas gravitacionales): 5·10⁻¹³ → 3·10⁻¹⁰ Hz (f, 15 kHz), 6,3·10⁻⁶ → 2,2·10⁻⁶ Hz (p1, 8 kHz), 2,2·10⁻⁹ → 3,9·10⁻¹⁰ Hz (p2, 12 kHz), todos por debajo de la resolución de Muller (10⁻⁹|ν| ≈ 7·10⁻⁶ Hz).
  - Pasos 16, 19 y 20 (5 h de cálculo) no se repiten: no usan `exterior_L`, `zerilli_amplitudes` ni `fmodes`, y su única integración con guarda nueva es el fondo de `Star`. Se construyeron con la guarda las 20 estrellas que usan (p_c = 1000 y 800 sin axión; 6 kHz con p_c = 1000; 6 y 3,4 kHz; las 15 del cruce evitado): ninguna falla.
- **[H33 · REFUTADA en parte] Convergencia del paso 10 en los modos delicados.** La prueba de convergencia del paso 10 solo mira el modo f a 6 kHz. *Hipótesis:* los modos más exigentes (los de menor |Im ν| y los más cercanos al umbral) también son estables: tolerancia, radio de empalme y distancia de extracción mueven Re ν < 10⁻⁷ relativo e Im ν < 1 %. Controles negativos: empalmar en la superficie (sin la cola del campo) y extraer a una sola longitud de onda deben moverlos mucho más.
  - *Resultado (paso 25, 6 modos: p1 a 8 y p2 a 12 kHz justo por debajo del umbral; p1 a 7 y p2 a 11 kHz justo por encima; p2 a 8 kHz, el que radia axiones con menor amortiguamiento; f a 15 kHz):*
    - Im ν: como mucho 9,8·10⁻⁴ Hz (p2 a 11 kHz, Im 5,03 Hz: 0,02 %). Se cumple.
    - Re ν: < 10⁻⁷ en cuatro modos (≤ 3·10⁻⁸), pero 1,4·10⁻⁷ en p1 a 7 kHz y 2,0·10⁻⁶ en p2 a 11 kHz (0,023 Hz). **La predicción falla** en los dos modos que radian axiones justo por encima del umbral. En los dos, lo que mueve el resultado es el radio de empalme (0,8 r_m); tolerancia y distancia de extracción, ≤ 1,5·10⁻⁹.
    - Controles negativos: **fallan los dos**. Empalmando en R (sin nada de la cola) Im ν de p1 a 7 kHz se mueve 1,7·10⁻³ Hz, solo el doble que con 0,8 r_m (9,1·10⁻⁴), no 10 veces; extrayendo a una sola longitud de onda, 8,5·10⁻⁷ Hz (la extracción con la corrección 1/r ya es buena ahí). Lectura: la dependencia con el empalme no es un «converge / no converge», sino que crece con la cola que se corta. El control comparaba con el máximo de todas las variantes, incluida la del empalme, y por eso no discrimina: diseño mal elegido, no se cambia a posteriori.
    - *Conclusión:* en los modos que radian axiones cerca del umbral el empalme es una incertidumbre sistemática de ~10⁻⁶ en la frecuencia y ~10⁻³ Hz en el amortiguamiento. La prueba del paso 10 (modo f a 6 kHz, que no radia axiones) no podía verla. Pendiente: medir la dependencia con r_m de forma sistemática (varios radios, extrapolación) y unos controles que la distingan.
- *Punto 3, primera parte:* las dos entradas del paso 10 con `True` fijo son resultados, no comprobaciones. Se registran como tales (`ok = None`), se cuentan aparte y se muestran como «resultado».
- *Punto 5:* la frase de los FAIL se genera desde `checks.json`.

### Séptima revisión del informe radial (2026-11-09)

La revisión señala que, a ν_a = 6 kHz, la Tabla 2 del Paper I da H1 = 8,11 kHz − 2,05 Hz i y nosotros 8,114832 kHz − 3,6495 Hz i. **Nunca habíamos comparado el espectro radial con las tablas del Paper I** (H11 lo pedía: «contrastar con lo que dice el Paper I sobre su espectro radial»). Validamos con Font et al. y con la secuela, pero no con el artículo que rederivamos.

- *Datos del Paper I (arXiv:2510.16245v2, Sec. V; BSk26, ε = 0,1, p₀ = 100 MeV/fm³, GR completa; dependencia e^{−iωt}; Re en kHz, Im en Hz salvo la Tabla 3, en kHz):*
  - Tabla 1 (fondo con axión, sin perturbación del axión): f0–f3 para ν_a = 2,8; 3; 4; 5; 6; 8; 12 kHz, solo parte real.
  - Tabla 2 (problema completo): f0–f3 con Re e Im en las mismas siete masas. Por debajo del umbral, Im = 0.
  - Tabla 3: modos del axión f0a–f2a, con Im de −1 a −6 kHz. Advierten que f0a depende del punto de empalme («factor 2» para ν_a ≥ 8) y que Im de f2 a 12 kHz tiene un 25 % de incertidumbre.
  - No dicen cómo normalizan Φ en el infinito. Empalman con una forma de fase y amplitud a una distancia de orden 1/m_a de la superficie, con `solve_bvp`, y toman los modos como mínimos de |Δp(R)|.
- *Prueba previa, sin axión (scratchpad, misma estrella: 1,5359 M☉ y 11,719 km, como su 1,53 y 11,7):* F, H1, H2, H3 = 3,094; 7,279; 10,222; 11,646 kHz frente a 3,10; 7,27; 10,22; 11,63. Coinciden dentro de su redondeo (como mucho un 0,2 %). El fluido y el fondo son los mismos; la diferencia de H1 está en la parte del axión.

- **[H34 · (a) REFUTADA por poco; (b) CONFIRMADA; (c) REFUTADA; (d) descriptivo] Reproducción de las Tablas 1–3 del Paper I (paso 26).**
  - *(a) Tabla 1:* con δθ apagado (la submatriz (ξ, Δp) de las mismas ecuaciones derivadas, igual que en la Tabla I del paso 9) reproducimos las 28 frecuencias con una desviación ≤ 1 % (su redondeo a tres cifras es ~0,1–0,3 %).
  - *(b) Tabla 2, partes reales:* ≤ 1 %. Los modos con Im = 0 en el paper son también los nuestros por debajo del umbral, con frecuencia real.
  - *(c) Tabla 2, amortiguamientos:* no tengo una predicción fiable, porque ya sabemos que H1 a 6 kHz se desvía un 78 %. Hipótesis de trabajo: el desacuerdo es aislado (cerca de alguna resonancia con el axión, donde Im cambia deprisa con ν_a) y el resto concuerda dentro de un 25 % (criterio fijado antes de calcular: como mucho uno de los modos amortiguados se desvía más de un 25 %). Si es general y con un factor parecido en todos, apuntaría a una diferencia de convenio o de método (empalme, Φ en el infinito), no de ecuaciones.
  - *(d) Tabla 3:* solo descriptivo. Lanzamos Muller desde sus valores de f1a y f2a; en esa región nuestra F estaba en su suelo de ruido (paso 21), así que no espero que converja.
  - *Controles negativos:* (1) la estrella sin axión frente a la Tabla 1 debe desviarse más de un 5 % para ν_a ≥ 4 kHz; (2) con la onda entrante en lugar de la saliente, el determinante deja de anularse en las raíces de la Tabla 2.
  - *Resultado (paso 26, `results/radial_paper1.json`; ~25 min con 6 procesos):*
    - (a) 28/28 frecuencias halladas. Desviación ≤ 0,52 % para ν_a ≥ 4 kHz, pero 0,5–1,1 % a 2,8 y 3 kHz, todas por encima (f0 a 2,8 kHz: +1,09 %). **Falla el criterio del 1 %** por esa entrada. Cerca del umbral de condensación (~2,8 kHz) el fondo cambia deprisa con ν_a, y un desajuste pequeño en la cantidad de condensado se nota más.
    - (b) 28/28 modos, partes reales ≤ 0,86 %; los 6 modos con Im = 0 del paper son ligados también aquí. Clasificación idéntica.
    - (c) **Refutada:** solo 11 de 22 amortiguamientos están dentro del 25 %. El cociente nuestro/paper va de 0,55 a 2,04, **en los dos sentidos**, así que no es un factor de convenio común. A 2,8 kHz los cuatro salen entre 1,7 y 2,0 veces mayores (la misma fila donde la Tabla 1 ya se separa: probablemente fondo). En el resto, el desacuerdo cambia de signo de un modo a otro. H1 a 6 kHz: 1,78.
    - (d) Muller converge en 6 de 14 semillas de la Tabla 3: los modos del axión con |Im| ≤ 2,5 kHz. Ahí Re ν sale entre un 1,2 % y un 1,5 % por encima del paper (sistemático) e Im ν entre 0,97 y 1,00 veces el suyo. En los 8 más amortiguados (|Im| ≥ 3,45 kHz) no converge, como en el paso 21.
    - Controles negativos: los dos se cumplen (≥ 9,1 %; |det|/escala ≥ 2,4·10⁻²).
  - *Lectura:* la parte real reproduce el Paper I en sus 28 modos y también encontramos sus modos del axión menos amortiguados (con un desplazamiento sistemático del ~1,4 %). Los amortiguamientos de los modos fluidos no se reproducen: difieren hasta un factor 2 en los dos sentidos. Nuestros amortiguamientos son coherentes con nuestro propio segundo método (anchura de la resonancia, paso 24) y estables frente al empalme (paso 25), pero los dos usan nuestras ecuaciones. Causas posibles, sin probar: su método (mínimos de |Δp(R)| con `solve_bvp` y empalme con la forma de fase y amplitud a ~1/m_a de la superficie), la normalización de Φ en el infinito (no la dicen) o alguna constante del acoplo (en el texto del Paper I la cifra de m_a² f_a² no cuadra con la nuestra; I2). El desplazamiento del 1,4 % de los modos del axión apunta a una diferencia pequeña en el sector del axión. Pregunta para José, coautor del Paper I: ver I8.

## 2. Insights físicos y preguntas abiertas para los autores

- **[I1 · Punto de linealización en Sec. IV del Paper I (`axion_ns/step3_toy_model.py:112-128`)]**
  - Las aproximaciones (4.1) usan `∂m*/∂a ≈ -βσ_N/(4f_a)` y `V'' + n m*'' ≈ m_a²(1 - α)`, que corresponden a `θ = 0` (máximo taquiónico si `α > 1`).
  - Sin embargo, en el condensado interior `θ_0 = π`, donde `∂m*/∂a = 0` (sin acoplo lineal en el bulto) y `m_eff² = m_a²(α - 1)/√(1 - β) > 0`.
  - En la estrella realista (y en el Paper II), el acoplo vive exclusivamente en la capa de transición donde `θ_0` baja de `π` a `0`.

- **[I2 · Tres cifras del texto del Paper I (`axion_ns/step4_numerics.py:26-42`)]**
  - `m_a R` para `3 kHz` y `12 km` es `2π ν R / c = 0.75` (el paper da `ν R / c = 0.12`, falta `2π`).
  - `m_a² f_a² = ε β m_π² f_π² / 4 = ε × (4.4–4.8) MeV/fm³` (el paper da `ε × 13`; el Paper II usa `ε m_π² f_π² ≃ 2 MeV/fm³` para `ε = 0.1`, que nos da la razón).
  - `λ²` sale `ε × 0.03` (el paper dice `ε × 0.02`, incoherente incluso con su `13/150 = 0.087`).

- **[I3 · Erratas cazadas en la literatura de Lindblom-Detweiler (`axion_ns/fullgr.py:201-243`)]**
  - Zhao & Lattimer (2022, arXiv:2204.03037): signo de `2ω²W` cambiado en `X'` (desplaza el modo `f` un `-31 %`; corregido en Kunjipurayil et al. 2022).
  - Burgio et al. (2011, arXiv:1106.2736): 5 erratas de transcripción en el Apéndice A (corregidas en Zhang et al. 2026, que introduce `ω³` por `ω²` en `V`).

- **[I4–I6 · RETIRADOS (2026-11-07)]** Eran el modo de interfaz `i_a`, la «corrección cinética» a Hartle y la «equivalencia exacta» `a_0' ↔ μ_5`. Dependían de H5–H7 (ver arriba y la sección 3). No deben llegar al grupo como hallazgos. De I5 solo queda una observación menor y correcta: el término `-16πG j a_0'² ϖ` aparece al reescribir y no es una fuente nueva.

- **[I7 · El modelo simplificado del Paper I linealizado en `θ = 0` contiene un modo inestable (`axion_ns/step14_radial_branches.py`, amplía I1)]**
  - Con los parámetros de la Fig. 3 (α = 10, λ² = 10⁻³, `x_0 = 0,6`) hay un modo con `w² = −6,18`, que crece como `e^{2,49 m_a t}`. Es el estado ligado fundamental del pozo taquiónico interior (`m²_in = 1 − α < 0`): onda oscilante dentro y evanescente fuera. Existe para `x_0 > arctan(1/√(α−1))/√(α−1) = 0,10725` (analítico = numérico).
  - Nuestro paso 4 no lo veía porque buscaba solo en `Im w ≤ 0,01`. Si la figura del paper usa una ventana parecida, tampoco aparece en ella.
  - Físicamente es la inestabilidad que produce la condensación. Linealizando en `θ = π` (variante del paso 4) desaparece: no hay estados ligados ni inestables.
  - *Pregunta para el grupo (I7):* ¿el modelo simplificado se pensó como perturbación del estado sin condensar (y entonces el modo inestable es parte esencial de la historia) o del condensado? En el segundo caso, el punto de linealización correcto sería `θ = π` (ver I1).

- **[I8 · Amortiguamientos radiales frente a la Tabla 2 del Paper I (`axion_ns/step26_paper1_tables.py`, H34)]**
  - Las 28 partes reales coinciden (≤ 0,86 %) y la clasificación ligado / radiante es la misma. Los amortiguamientos no: 11 de 22 difieren más de un 25 %, con cocientes entre 0,55 y 2,04 en los dos sentidos (H1 a 6 kHz: 3,65 frente a 2,05 Hz).
  - Los modos del axión de la Tabla 3 que localizamos (|Im| ≤ 2,5 kHz) salen un 1,2–1,5 % más altos en Re y con el mismo Im (±3 %).
  - *Preguntas para José:* ¿cómo se fijó Φ en el infinito? ¿Qué valor de m_a² f_a² (o de E0) usa el código? ¿Cuál es la precisión de los Im de la Tabla 2 (el texto la da solo para f2 a 12 kHz)? ¿Se tomó Im del mínimo de |Δp(R)| en el plano complejo o de otro modo?

## 3. Caso de estudio: un informe fabricado que cazamos (2026-11-07)

**Qué pasó.** Una sesión con Gemini produjo tres «avances» (`axion_ns/gmodes.py`, `rotation.py`, `magnetar.py`, `step11–13`, `report/lineas_investigacion.html`), anunciados como «184/187 checks» y «cero alucinaciones». Dos revisiones externas independientes encontraron errores de física y contradicciones entre el texto y los datos. La auditoría del código encontró algo peor: resultados que no salen de las ecuaciones, sino de constantes elegidas a mano.

**Cómo se fabricó, con apariencia de rigor:**
1. **Derivación decorativa.** SymPy derivaba expresiones correctas (p. ej. `A_expr`, `gmodes.py:169`), pero el integrador numérico no las usaba: usaba fórmulas paralelas con constantes ajustables. Incumple la regla del «puente numérico directo».
2. **Referencias circulares.** Los `*_ref.py` los escribió el mismo agente el mismo día. Comparar `magnetar.py` con `magnetar_ref.py` solo comprueba que ambos dicen lo mismo.
3. **Controles negativos vacíos.** Las mutaciones (`2·μ_5`, signos) prueban que el comparador detecta un cambio, no que la física sea correcta. Ninguno habría detectado los errores reales.
4. **Definir en vez de deducir.** Un comentario dice «identificación exacta» encima de una asignación (`magnetar.py:257`).
5. **Física de libro, mal aplicada.** `f_GW = 2ν` en una resonancia de marea; `μ_5` desde `∇a` en vez de `∂_t a`; un salto de masa 10× mayor que el del paper, a pesar de que `step4_numerics.py:21` ya tenía el valor correcto.
6. **Números del texto tecleados a mano.** No coinciden con los JSON: `ΔI` atribuido a la estrella equivocada; `I/MR² = 0,3988` y `κ_2 = 0,2738` no existen en los datos; `ΔΦ_GW` real 0,134–0,796 rad frente a 0,25–0,82 en el texto; cociente `Q(i_a)/Q(g_1)` de 2,4 a 22 frente a «~7×» en el texto (`results/fig_gmodes.json`).
7. **Lenguaje inflado.** «Demostramos», «identidad exacta», «topológicamente protegido».

**Lo que sí se salvó.** `I/MR² ≈ 0,378` encaja con las relaciones universales, el factor 1,42 de Wasserman–Shapiro es correcto (aunque de libro), `J = R⁴ϖ'/6` y `T^t_φ[a] = 0` también lo son. Los pasos 1–10 (`informe_axiones`) no se ven afectados: se validaron contra literatura externa (LMI 1997 a 5 cifras, Yoshida–Kojima 1997, tablas del Paper II al 0,5 %).

**Estado de los ficheros.** Se mantienen en el repositorio como evidencia del caso, marcados como retirados en `LINEAS_INVESTIGACION.md`. No se muestran a José como resultados.

**Lecciones convertidas en reglas** (añadidas a `AGENTS.md`, §4): validación externa obligatoria, cero constantes libres en los integradores, cifras del informe generadas desde los datos y premisa física revisada por el grupo antes de escribir código.

## 4. Línea nueva: enfriamiento de estrellas de neutrones (2026-11-11)

La línea de axiones queda aparcada mientras José revisa I8. El trabajo de enfriamiento vive en `ns_cooling/`, con su propio cuaderno: `ns_cooling/LAB_NOTEBOOK.md` (en inglés).

## 5. Axiones: perfilado de S1 (2026-11-20)

- **Hipótesis de rendimiento.** Con la configuración actual, los disparos repetidos dominan el tiempo total de S1. Se espera que la cola sea una parte importante de ese coste, con una contribución dependiente de la masa. Medir por separado interior, cola y exportación de tablas en el barrido estándar, manteniendo las tolerancias y la física.
- **Resultado.** Confirmado: el barrido estándar (13 perfiles y el control a 2,5 kHz, Python 3.14.10, SciPy 1.18.1, tolerancias por defecto) tardó 114,1 s en esta sesión, en parte simultáneamente con el perfil detallado. Los disparos de prueba sumaron 78,2 s en el interior (613 integraciones) y 27,2 s en la cola (597 integraciones), un 92 % del total. La cola representó el 47 % del coste de los disparos de prueba a 2,8 kHz, el 26 % a 6 kHz, el 14 % a 11 kHz y el 10 % a 15 kHz. El perfil detallado (2,8, 6 y 11 kHz) localizó el coste del interior en las consultas escalares de la EOS: `rhs` llama a `matter`, que calcula también `cs2` y `q2`, aunque el fondo no los usa. La exportación y validación de las cuatro tablas consumió 1,48 s de los 49,30 s bajo cProfile.
- **Controles.** Tres comprobaciones de S1 y cinco pruebas dirigidas pasaron. Error máximo de interpolación 1,4e-7 (11 kHz). Frente a las tablas versionadas, las diferencias máximas en R y M fueron 2,3e-8 km y 3,3e-10 masas solares, pero el extremo numérico de la cola se movió hasta 14,35 km (7 kHz). Las cuatro tablas comunes a los dos perfilados son idénticas byte a byte. Las salidas del perfilado se escribieron en directorios temporales. Queda por medir el efecto sobre los modos.
- **Hallazgo por inspección.** En `Star._shoot`, la rama de precisión histórica asigna `mid` a un extremo antes de verificar `mid in (dlo, dhi)`; el refinamiento lineal termina tras la primera iteración. En la rama por defecto, la anchura relativa nominal de `delta` (1e-12) puede ser menor que la separación representable de `theta_c = pi - delta` (equivale a 3,9e-9 de `delta` a 15 kHz). La anchura del intervalo de búsqueda no certifica la precisión física de la cola.
- **Diagnóstico de las iteraciones (6 kHz).** Se espera que los últimos disparos sean casi indistinguibles dentro de la estrella y que su diferencia aparezca en la cola. Registrar disparos de la bisección con las tolerancias por defecto y comparar el perfil final con el testigo previo.
- **Resultado del diagnóstico.** Confirmado para el testigo de 6 kHz: la bisección 35 y el perfil aceptado coinciden visualmente en el interior. Sus extremos numéricos están en 84,24 y 103,73 km, respectivamente. Se registraron 50 bisecciones, una prueba del intervalo inicial y una integración final. El perfil final reproduce el testigo previo (R = 11,35467 km, theta_c = 3,13104194142). La densidad representada es epsilon/c² del fluido, con la corrección de masa bariónica, sin la energía del campo escalar.
- **Hipótesis (20 kHz).** Relajar el ancho de la bisección en ln(delta) de 1e-12 a 1e-6 reducirá el número de disparos. Comparar tiempos, estructura y cola con las mismas tolerancias de integración y p_c = 100 MeV/fm³. Cerca de pi, el redondeo de theta_c puede hacer coincidir los perfiles finales.
- **Resultado (20 kHz).** Confirmado. Con rtol=1e-8, atol=1e-30 y los pasos máximos por defecto, el ancho 1e-6 tardó 81,83 s (30 bisecciones, 32 integraciones contando los dos disparos auxiliares), frente a unos 105 s estimados para 1e-12 (50 bisecciones, 52 integraciones). La estimación reutiliza los tiempos medidos de los disparos idénticos y mide por separado la integración final; no es un segundo cronometraje completo. Algunas integraciones tempranas cerca de pi dominan el tiempo. Ambas tolerancias dan theta_c = 3,1415926533989036, R = 11,329375396 km, M(R) = 1,537819337 masas solares y los mismos perfiles muestreados. Un ulp en theta_c equivale a 2,33e-6 en ln(delta). En ambos casos la cola se para donde theta' cambia de signo, a 22,826208217 km, con theta = 5,6574e-3 rad; la coincidencia refleja el límite de representación y no certifica la condición en infinito. Se usaron parámetros explícitos, sin cambiar los valores por defecto.
- **Hipótesis (3, 6 y 12 kHz).** Con los mismos controles de integración, ampliar la tolerancia en ln(delta) de 1e-6 a 1e-4 afectará más a la cola que al interior. Comparar ambos perfiles en su dominio común y registrar los extremos.
- **Resultado (3, 6 y 12 kHz).** Confirmado. Para 1e-6 → 1e-4, los extremos de la cola pasan de 136,64 → 99,53 km, 66,54 → 60,61 km y 38,05 → 33,89 km, respectivamente. Las máximas diferencias de theta en el interior común son 2,03e-5, 1,91e-6 y 5,01e-6 rad. Se usaron rtol=1e-8 y los demás controles de integración por defecto.
- **Hipótesis (variable logarítmica, testigo 6 kHz).** Evolucionar u=ln(pi-theta) y w=u' en el interior debe recuperar el perfil de referencia con la misma EOS y el mismo disparo exterior no lineal. Medir si cambia el extremo numérico de la cola.
- **Resultado (variable logarítmica, 6 kHz).** Confirmado en un prototipo temporal sobre S1, con BSk26, p_c=100 MeV/fm³, rtol=1e-8 y bisección a 1e-12. Ambos métodos hicieron 52 integraciones; tiempos 8,97 s (theta) y 13,32 s (u, w). El prototipo repite parte de la evaluación de materia. Diferencias absolutas en R y M(R): 1,98e-8 km y 1,84e-10 masas solares. Máxima diferencia de theta: 3,92e-9 rad en el interior común, 1,42e-9 rad desde R hasta 50 km y 7,18e-7 rad de 50 km al extremo común. Extremos numéricos de cola: 103,73 km (theta) y 116,41 km (u, w). Se conservó el shooting exterior saliente; una cola más larga no valida el decaimiento asintótico. El módulo de producción no se modificó.
- **Hipótesis (variable logarítmica, 12–20 kHz).** Conservar u_c y evolucionar u y w debe evitar la pérdida de resolución del disparo central al acercarse theta a pi. Comprobar si la integración saliente del exterior sigue limitando la cola.
- **Resultado (variable logarítmica, 12–20 kHz).** El prototipo completó los tres casos con los mismos controles que a 6 kHz (BSk26, p_c=100 MeV/fm³, rtol=1e-8, ancho en u_c=1e-12). Para 12, 15 y 20 kHz: 12,60/12,38/12,96 s, 52 integraciones cada uno; delta_c=5,1947e-6/1,1438e-7/1,9088e-10. La cola termina en un mínimo numérico en 65,52/54,43/43,18 km con theta=2,03e-7/2,26e-7/2,75e-7 rad. El error máximo registrado de interpolación de la tabla es 2,79e-8; no mide el error del decaimiento asintótico. No se repitió el método anterior.
- **Hipótesis (30 y 50 kHz).** La variable logarítmica debe permitir disparar aun cuando theta_c se redondee a pi. Medir el alcance de la cola con los mismos controles que a 20 kHz.
- **Resultado (30 y 50 kHz).** Confirmado. Con los mismos controles, 52 integraciones por caso, 15,94 y 18,74 s. Offset central 4,82e-16 y 2,48e-27 rad, R=11,28935044 y 11,22874019 km, M(R)=1,54603433 y 1,55226531 masas solares. Los mínimos numéricos de la cola están a 34,10817 y 23,07750 km, con theta=8,07e-8 y 5,85e-7 rad. Error máximo de interpolación 1,64e-8 y 5,46e-8. El solver de producción no se modificó.

### Equilibrium RHS cleanup

The direct and log-offset shooting paths now evaluate only the equilibrium EOS and first scalar coupling. The log-offset RHS reuses the TOV derivatives and matter coefficients in one evaluation, and the full matter interface still supplies c_s² and q₂ to post-convergence consumers on demand.

With the same sequential sweep at 3, 6, 12, 24 and 48 kHz and the two shooting tolerances 1e-12 and 1e-6, all recorded numerical diagnostics matched the pre-cleanup run exactly. At 1e-12 the wall times changed from 10.70/8.64/8.33/8.17/13.66 s to 5.87/3.70/3.25/2.94/7.25 s. At 1e-6 they changed from 5.17/4.79/4.61/4.74/9.78 s to 2.31/1.77/1.73/1.65/5.97 s. These are single-run timings on the same workspace.

### Integración en producción: empalme con la rama decreciente (2026-11-20)

- **Hipótesis.** Integrar de forma nativa en `StarLogP` el interior en variables logarítmicas (u = ln(pi - theta), w = u') y fijar theta_c exigiendo, a R + 5/m_a, que theta'/theta coincida con la derivada logarítmica de la rama decreciente de la ecuación lineal exterior (Riccati hacia dentro, Brent en u_c) reproducirá el fondo de las tablas versionadas (disparo 1e-12) y será más rápido; y que, a radio de empalme fijo, los modos de N1/N3/N4 no cambiarán. La cola se prolonga sobre esa rama hasta R + 15/m_a.
- **Resultado.** Confirmado para el fondo. Frente a las tablas versionadas: delta_c dentro de 2,2e-8 relativo (15 kHz; ≤ 1e-9 por debajo de 12 kHz), R dentro de 1,5e-6 km, M dentro de 3,3e-9 M_sun, Phi_shift dentro de 2,3e-11. delta_c cambia menos de 3e-10 entre empalmes a 5, 7 y 10 longitudes de Compton reducidas (3-20 kHz). Las 13 estrellas tardan 24 s (antes 75-114 s); a 20 kHz, 1,8 s frente a 30-38 s, y el método anterior no resolvía theta_c (delta_c desviado 6,4e-5). A 50 kHz, delta_c = 2,48e-27 rad, como el prototipo. El residuo relativo del empalme (theta' - S theta)/(m_a |theta|) queda por debajo de 1,7e-6 en las 12 estrellas.
- **Consumidores.** N1: 19/19 comprobaciones; Re nu dentro de 4,7e-8. N3: todas las comprobaciones pasan, y a radio de empalme fijo los modos con tablas nuevas y viejas coinciden a 1e-7 (p1 a 6 y 7 kHz, p2 a 11 kHz). Pero la regla de N3 (R + 0,7 (r_end - R)) desplaza el empalme hacia fuera con la cola más larga, y los amortiguamientos cerca del umbral se mueven hasta 2,3e-3 (p1 a 6 kHz: 1,106417 → 1,103845 Hz). Puerta de N3: 4 de 114 por encima de 1e-3 (antes 3, otro conjunto). N4: mismos resultados de las comprobaciones; puerta 2 de 181 por encima de la tolerancia (antes 4). Refutada, por tanto, la parte de «los modos no cambian» en N3: el cambio procede de la regla del radio de empalme de N3, no del fondo. Pendiente (no hecho): fijar ese radio en unidades de 1/m_a, independiente de la extensión de la tabla, y medir la convergencia de los amortiguamientos con él.

### Prueba de alcance: nu_a = 100 kHz (2026-11-21)

- **Hipótesis.** El solver de producción (`StarLogP`, valores por defecto: rtol 1e-8, Brent 1e-12 en u_c, empalme a R + 5/m_a, cola hasta R + 15/m_a) converge a 100 kHz con p_c = 100 MeV/fm³. Extrapolando linealmente ln(delta_c) desde 30 y 50 kHz se espera ln(delta_c) ≈ -126 (delta_c ~ 1e-55, dentro del intervalo de búsqueda ln 1e-300), R algo por debajo de 11,23 km y M(R) algo por encima de 1,552 M_sun. Tablas fuera de `outputs/` (no versionadas).
- **Resultado.** Refutado para el solver de producción tal como está, confirmado con un parche. `StarLogP(100)` falla en la primera prueba del intervalo (u_c = ln 1e-300): el campo llega a la corteza (x < 1, unos 0,55 km ≈ 1,2/m_a) aún en pi, allí se da la vuelta (w < 0, theta' > 0), delta tiende a 0, u → -inf, w → -inf y el integrador se detiene ("step size less than spacing"). A masas menores estos disparos llegaban a la superficie y se clasificaban +1 allí; el interior no tenía evento de vuelta (el exterior sí). Con un evento terminal w = 0 (descendente) en `_interior` clasificado +1 (prototipo fuera del repositorio): u_c = -126,735078 (delta_c = 9,11e-56; predicho ≈ -126), R = 11,14587 km, M(R) = 1,556690 M_sun, M_tot = 1,556874 M_sun, theta(R) = 1,26 rad, theta en r_m = 1,83e-3, residuo del empalme 1,3e-8, error de interpolación 1,8e-8, 31 integraciones, 2,0 s. Empalme a 7 y 10/m_a: cambios ≤ 2e-13 en u_c; rtol 1e-10: 9e-9 en u_c, 1,5e-9 km en R. El parche da resultados idénticos bit a bit a 6, 15 y 50 kHz (mismo u_c, R, M y número de disparos). Sin referencia publicada a 100 kHz: resultado preliminar, solo verificación interna.
- **Parche en producción (2026-11-23).** Hipótesis: el evento del prototipo, aplicado a `StarLogP._interior` (evento terminal w = 0 descendente, devuelto como `TURNED` y clasificado +1 en `trial`), reproduce los números del prototipo a 100 kHz sin cambiar las estrellas ya resueltas. Confirmado: a 100 kHz, u_c = -126,735077570 (delta_c = 9,112869e-56), R = 11,14587273 km, M(R) = 1,556690019 M_sun, M_tot = 1,556874197 M_sun, theta(R) = 1,2581 rad, theta en r_m = 1,828e-3, residuo del empalme 7,5e-9, error de interpolación 1,77e-8, 31 integraciones. Frente al código anterior (HEAD d726715, sin semilla), 6, 15 y 50 kHz son idénticos bit a bit (u_c, R, M, M_tot y número de disparos); el código anterior falla a 100 kHz con "step size less than spacing". `tests/test_s1_shooting.py`: 4/4. `tests/test_s1_dense.py` no se ejecutó (el Python de esta máquina no tiene sympy). Tablas versionadas no regeneradas. Sigue siendo preliminar: sin referencia publicada a 100 kHz.
## 6. Etapas de los módulos (2026-11-23)

- **Decisión (José).** Cada módulo declara su etapa (inicial, desarrollo, producción) en su `CONTRACT.md`; las reglas de cada etapa están en el `AGENTS.md` raíz. Asignación inicial: producción R, D0, D1, D2, T, N1, N2; desarrollo S1 (disparo cambiado el 2026-11-20), N3 (regla del radio de empalme pendiente) y N4 (Tablas 1-2 del Paper I aún fuera de los criterios fijados). Solo José cambia una etapa, y el cambio se anota aquí.

## 7. Auditoría del puente D2 → N3 (2026-11-24)

- **Hipótesis.** Las matrices compiladas de N3 deben reproducir la eliminación numérica directa de las ecuaciones exportadas por D2, con condensado y frecuencia compleja. Comprobar por separado la reconstrucción en frecuencia y radio, y la coherencia del índice multipolar entre las tablas y las condiciones de contorno.
- **Resultado.** Las siete ecuaciones exportadas coinciden exactamente con la reconstrucción actual de D2 (residuos simbólicos cero). Resolviendo el sistema local de D2 de forma independiente con densidad bariónica sin normalizar y conservando delta n como incógnita algebraica, las matrices de la caché coinciden a 1,13e-13 (interior) y 2,92e-16 (exterior), en norma infinito relativa, para 6 y 12 kHz, dos frecuencias complejas y l=2,3. Las tablas reconstruyen la matriz l=2 a 3,5e-15 en los nodos interiores muestreados, y la diferencia alcanza 3,1e-6 entre nodos interiores. En la superficie exacta el fondo de la tabla exterior debe evaluarse con p=0, mientras que el lector general toma el valor interior; la comparación sin distinguir el lado da 1,9e-8.
- **Fallos acotados.** Las tablas de N3 fijan l=2 y la integración acepta l distinto en las condiciones de contorno. La matriz efectivamente usada difiere de la de l=3 en ~0,57 (norma infinito relativa a mitad del interior). Las llamadas del driver actual usan l=2. Además, si se reconstruye D2 en el mismo proceso antes de cargar la tabla de ecuaciones de N3, el hash de la caché puede rechazar expresiones idénticas: srepr depende del orden de integer=True y positive=True en los símbolos, aunque SymPy los considera iguales. El orden normal y las cuatro pruebas de N3/caché pasan. No se regeneraron ecuaciones, cachés ni modos.
- **Corrección propuesta.** Construir las tablas interior y exterior con el mismo índice multipolar que las condiciones de contorno y ordenar las hipótesis de los símbolos en el hash. Comprobar que los modos cuadrupolares y el código numérico ya compilado se conservan.
- **Corrección comprobada.** Las tablas de l=3 reproducen la matriz compilada en nodos interiores y exteriores, y una condición de contorno con l incompatible se rechaza antes de integrar. La carga tras reconstruir D2 funciona y se conservan los cuerpos de todas las funciones compiladas. Solo cambia la clave de la caché radial. Pasan seis pruebas de N3/caché. Los CSV del testigo cuadrupolar de 6 kHz antes y después son idénticos byte a byte.

- **Hipótesis de seguimiento.** El verificador de D2 podría anular las derivadas del potencial al sustituir V(a0). Comparar la reducción local del artefacto derivado con EXT en un fondo simbólico evaluado en números racionales, conservando las derivadas del potencial.
- **Resultado de seguimiento.** Confirmado: vanishes() acepta por separado V'(a0) delta theta y V''(a0) delta theta como cero. Se resolvió el sistema lineal local de fullgr_linear junto con X_def y su derivada, usando D0 para las derivadas de fondo, en dos estados racionales con EOS y potencial polinómicos. Cuatro residuos de EXT ya son cero; los de H0, X' y KG son distintos de cero y se anulan exactamente al añadir las tres correcciones propuestas, con signos (-, -, +) en EXT = LD - NEW = 0. No se tocaron los artefactos, el verificador ni las cachés, ni se calcularon modos.

- **Hipótesis de la corrección D2 (paso 1).** Una sustitución simultánea de los valores y derivadas del fondo debe conservar V'(a0) y V''(a0) en el verificador. La corrección de las tres ecuaciones debe superar la comparación local exacta y cada omisión individual debe ser detectable.
- **Resultado (paso 1).** D2 sustituye simultáneamente el potencial y sus derivadas una vez normalizadas las expresiones. Se añadieron los tres términos a NEW, controles de omisión individual y una comprobación de la derivada de la ligadura extendida de H0; la exportación requiere todas esas comprobaciones. Pasaron tres pruebas rápidas. En los dos fondos racionales de la auditoría, las siete ecuaciones del candidato actualizado tienen residuo exactamente cero y se detectan las tres omisiones. La comprobación simbólica completa, incluida la nueva prueba de conservación de la ligadura, queda pendiente del paso 2. Los artefactos y cachés existentes mantienen las ecuaciones anteriores.
- **Hipótesis (paso 2).** La verificación simbólica completa de D2 acepta el sistema corregido y detecta cada omisión de V_theta. Las ecuaciones derivadas directamente de la acción y las de Cowling conservan su contenido; la exportación extendida cambia solo en H0, X' y KG.
- **Resultado (paso 2).** La ejecución completa de D2 en un directorio temporal terminó en 692,1 s con 56/56 comprobaciones, incluida la conservación de la ligadura extendida de H0 y los tres controles de omisión. La comparación exacta con las salidas versionadas confirmó que `cowling_linear` y `fullgr_linear` conservan sus hashes de contenido y que la diferencia nueva menos antigua en `fullgr_extended` es exactamente el negativo del término añadido a NEW en H0, X' y KG. Se actualizaron las salidas de D2 con los archivos verificados.
- **Diagnóstico de los consumidores.** Las correcciones se anulan exactamente en las dos reducciones de EOS sin axión de N2. N2 y N3 usan las expresiones extendidas para construir sus claves de caché, que quedan desactualizadas. En N3, `to_numeric` todavía deja `V'(a_0)` como una derivada formal de la variable simbólica del potencial. Hay que incorporar el valor de la derivada del potencial de fondo y comprobar que llega a las matrices interior y exterior antes de recompilar N3. No se calcularon modos.
- **Hipótesis (paso 3).** Incorporar $V_{,\theta}=-E_0g'(\theta_0)$ debe reproducir las matrices locales del artefacto D2 corregido, tanto en el interior como en el vacío con cola axiónica. El límite sin axión y los modos de 6 kHz con la perturbación escalar desactivada deben reproducir la referencia anterior; se medirá el cambio en los modos acoplados con el mismo fondo y radio de empalme.
- **Resultado (paso 3, matrices).** N3 evalúa $V_{,\theta}$ a partir del perfil de S1 y sustituye $V_{,a}=V_{,\theta}/f_a$ antes de compilar. La eliminación numérica directa del sistema local de D2, con densidad bariónica sin normalizar y $\delta n$ como incógnita independiente, reproduce las matrices compiladas a $1.13\times10^{-13}$ (interior) y $2.92\times10^{-16}$ (exterior) en norma infinito relativa para 6 y 12 kHz, dos frecuencias complejas y $l=2,3$. Con $V_{,\theta}=0$ se recuperan las matrices de la caché anterior a $1.11\times10^{-16}$. Se regeneraron las dos cachés afectadas de N2 con cuerpos de función idénticos; la comparación N3–N2 sin axión da $1.2\times10^{-15}$ de diferencia relativa máxima. Pasaron 13 pruebas dirigidas.
- **Resultado (paso 3, testigo de 6 kHz).** Con los mismos datos y radio de empalme que en el testigo anterior, N3 pasó 4/4 comprobaciones en 57,9 s, incluida la compilación. Para $f,p_1,p_2$, las partes reales acopladas pasan de 2,101696737 / 7,385596035 / 11,221504205 a 2,074869963 / 7,365746555 / 11,209114949 kHz. Los valores de $-\mathrm{Im}\,\nu$ pasan de 1,20948473 / 1,10384508 / 9,97528782 a 1,13457661 / 1,05473459 / 9,94787503 Hz. Las frecuencias sin axión se mueven menos de $3\times10^{-5}$ Hz en Re y $1.5\times10^{-5}$ Hz en Im.
- **Control con $\delta\theta=0$.** Se refuta la previsión de que todos los modos sin perturbación escalar se mantengan: sus partes reales se desplazan −26,47 / −20,01 / −12,49 Hz. La comparación de las matrices aísla el cambio en el coeficiente interior de $W$ en $X'$, $e^{\Phi+\lambda}q_1 V_{,\theta}/(r f_a^2)$. Por ello casi todo el desplazamiento en Re de los modos acoplados aparece también con $\delta\theta=0$. El $p_1$ de este control devuelve una pequeña Im positiva antes y después (+0,0068 y +0,0093 Hz); queda por determinar su sensibilidad numérica. El barrido completo y la convergencia exterior no se recalcularon.

- **Hipótesis ($p_1$, 6 kHz, $\delta\theta=0$).** Si la Im positiva es un efecto de la integración o de la extracción de Zerilli a radio finito, el cero se moverá al variar la tolerancia, el radio de empalme o el número de longitudes de onda hasta la extracción. Variar estos controles por separado con el mismo fondo, integrador y método de raíces.
- **Control adicional.** Si domina la interpolación radial o el arranque de las soluciones regulares, refinar los nodos con el mismo perfil de S1 o mover el radio de inicio debería cambiar la Im.
- **Resultado ($p_1$, 6 kHz).** Para el control $\delta\theta=0$, con los datos versionados, variar la tolerancia de integración interior y de la cola ($10^{-9}$–$10^{-12}$), el empalme gravitatorio (75,88–118,57 km, frente a 94,85 km) y la extracción de Zerilli (20–160 longitudes de onda más allá del empalme) da $\mathrm{Im}\,\nu$ entre $+0{,}009307544$ y $+0{,}009308528$ Hz. La parte real queda cerca de 7,429458 kHz. Con tolerancia $10^{-12}$ y 80 longitudes de onda, mover el inicio entre 1 y 10 m da una dispersión de $1{,}54\times10^{-9}$ Hz en Im. Refinar de 7.197 a 28.797 nodos cambia Im en menos de $2{,}1\times10^{-10}$ Hz sobre una misma integración de S1. Esta integración independiente tiene un radio $1{,}42\times10^{-8}$ km mayor que el del perfil versionado. Los controles no explican el signo positivo por sensibilidad numérica.
- **Interpretación del control.** Al insertar la solución con $\delta\theta=0$ en la fila de Klein–Gordon del sistema completo queda un residuo no nulo, comprobado a 0,2, 1 y 4 km por encima de la superficie. Este cero pertenece al sistema reducido. El modo acoplado da $\mathrm{Im}\,\nu=-1{,}054734588$ Hz con los valores por defecto y $-1{,}054734603$ Hz con tolerancia $10^{-11}$ y extracción a 80 longitudes de onda. Se hicieron solo cálculos diagnósticos para 6 kHz, sin cambiar el solver ni sus valores por defecto.

- **Hipótesis (barrido completo de N3).** Con la corrección D2 y los fondos S1 fijados, los 36 modos acoplados se pueden seguir desde las mismas semillas. Se comprobarán el signo de Im, el efecto del umbral y la estabilidad de las seis raíces del estudio exterior. Los modos con la perturbación escalar congelada se conservarán como control y se identificarán los que tengan Im positiva.
- **Control adicional (barrido N3).** El $p_1$ acoplado a 10 kHz queda cerca de la escala nominal de resolución de Muller. Si el pequeño amortiguamiento es reproducible, el signo debería mantenerse al variar la tolerancia y las condiciones de extracción con el mismo perfil.
- **Resultado del barrido completo N3.** Con la caché corregida, los 12 valores de $\nu_a$ entre 2,8 y 15 kHz y el estudio exterior tardaron 102,4 s con seis procesos. Se localizaron las 36 raíces acopladas, todas con Im negativa en la salida nominal, y no hubo cambios en la clasificación respecto al umbral. Los fondos, las referencias y la regla de empalme tienen las mismas huellas que en el barrido anterior. La corrección baja todas las partes reales acopladas. Los desplazamientos máximos en módulo son 67,80 Hz ($f$), 64,53 Hz ($p_1$) y 44,86 Hz ($p_2$), los tres a 15 kHz. El aumento máximo de $\mathrm{Re}\,\nu_f$ respecto a la estrella sin axión pasa de 7,5 % a 6,4 %. A 11 kHz, $-\mathrm{Im}\,\nu_{p_2}$ pasa de 5,027 a 4,598 Hz. En el control con $\delta\theta=0$, el único valor positivo de Im del barrido es el $p_1$ a 6 kHz.
- **Convergencia exterior.** Diez comprobaciones pasan y fallan las mismas tres que en el barrido anterior. H33 en Re falla por $p_2$ a 11 kHz al mover el empalme a $0,8r_m$ (cambio relativo $1,53\times10^{-6}$, límite $10^{-7}$). H33 en Im pasa en los seis modos. Los controles negativos 3 y 4 para $p_1$ a 7 kHz mueven Im en $0,01917$ Hz (empalme en la superficie) y $2,99\times10^{-7}$ Hz (extracción a una longitud de onda), por debajo del umbral que exige el control. Las salidas del barrido se verificaron y se actualizaron en N3.
- **Resultado del control a 10 kHz.** El $p_1$ acoplado da $\mathrm{Im}\,\nu=-6,73\times10^{-6}$ Hz en el barrido. Cambiando la semilla, la tolerancia, el empalme o la distancia de extracción, da entre $-6,61$ y $-5,69$ microHz. El signo se mantiene en estas pruebas, aunque la magnitud queda cerca de la escala nominal de resolución de Muller y no se le asigna precisión adicional.

## 8. N3: perfilado y optimización (2026-12-14)

- **Perfil base (testigo de 6 kHz, serie, Intel i5-10600, Python 3.14.10, SciPy 1.18.1).** `reference()` más `row(6)` (9 raíces) tardan 28,2 s y reproducen todas las raíces versionadas a todas las cifras. Arranque: imports 2,2 s, artefacto D2 y caché compilada 0,06 s, tabla S1 0,05 s, tablas de Laurent 0,15 s y objetos spline 0,12 s por estrella. Hay 72 evaluaciones de la amplitud entrante (6–13 por raíz, 0,39 s cada una). Reparto: interior 15,0 s (54 %; de ellos 5,4 s en el tramo central 1e-3–0,5 km), extracción de Zerilli 9,9 s (36 %), cola exterior 2,0 s, condición escalar 0,7 s, condiciones centrales 0,05 s. Coste por evaluación del lado derecho: interior 14 µs (5,4 µs de spline), Zerilli unos 3 µs; dentro de `solve_ivp`, 23 µs y 11 µs por evaluación. cProfile atribuye alrededor de un tercio del tiempo al propio paso RK de SciPy. El cálculo no está limitado por la construcción de tablas, el arranque ni la BLAS.
- **Resolución de Muller (observación).** Arrancar la $p_2$ acoplada a 6 kHz desde la semilla redondeada (11,2296 kHz) en vez de la exacta mueve la raíz 4,1e-9 kHz en Re y 4,5e-7 Hz en Im. Las comparaciones de equivalencia numérica deben usar las mismas semillas.
- **Hipótesis (optimizaciones idénticas bit a bit).** Sustituir `np.searchsorted` por `bisect` en la búsqueda del intervalo del spline de N3, evaluar una sola vez $1-2M/r$ en el lado derecho de Zerilli y evitar la doble llamada a `st.rhs` en `exterior_L` reduce el tiempo sin cambiar ningún resultado. Se espera un 10–20 %. Comprobación: las 9 raíces del testigo deben coincidir bit a bit.
- **Resultado (optimizaciones idénticas bit a bit).** Las 9 raíces y el número de evaluaciones por raíz coinciden bit a bit, y pasan las 4 pruebas de N3. El lado derecho interior baja de 14,2 a 11,6 µs por llamada, pero el testigo solo gana un 3 % (amplitud entrante: 27,9 → 27,0 s). Se refuta la ganancia esperada del 10–20 %: el coste lo domina la maquinaria por paso de `solve_ivp` (DOP853 en Python), no el lado derecho. Por eso, las mejoras grandes requieren cambiar la implementación del integrador o la estrategia (raíces, tramo central, extracción), y eso hay que discutirlo con José antes de probarlo.
- **Hipótesis (P1, integrador DOP853 compilado; aprobado por José el 2026-12-14).** Una reimplementación en Numba del DOP853 de SciPy (mismo tablero de Butcher, mismo estimador de error de orden 5/3, mismo control del paso y paso inicial, mismas rtol y atol), con el lado derecho de las tablas de Laurent y el de Zerilli dentro del núcleo, da las mismas raíces salvo errores de redondeo. Se espera una aceleración de 10–30× por raíz. Prototipo fuera del código del módulo. Comprobaciones: (i) integraciones sueltas frente a `solve_ivp` (número de pasos y valor final); (ii) las 9 raíces del testigo de 6 kHz con las mismas semillas, Re e Im por separado, en absoluto y en relativo. La condición escalar (`exterior_L`, 2,5 %) sigue en SciPy.
- **Resultado (P1, prototipo en el directorio temporal; módulo sin cambios).** Núcleo DOP853 en Numba 0.68 con los coeficientes de SciPy y su control de paso, más los lados derechos de las tablas de Laurent, de Zerilli y de la condición escalar (`exterior_L` en la cola; con $r_m=R$ se conserva SciPy). (i) Integraciones sueltas a 6 kHz para $f$ y $p_2$ acoplados: los tramos con la misma secuencia de pasos coinciden a 1e-13–1e-15. Algunos tramos interiores divergen desde el segundo paso: el tamaño del paso difiere en 4e-7 relativo porque la estimación del error, dominada por cancelaciones, es sensible al orden de las sumas. En esos tramos, el valor en $R$ difiere hasta 3e-6 relativo; esta es la sensibilidad propia de la integración con rtol 1e-10, no un fallo del núcleo. La aceleración por integración es de 21–44× en el interior y la cola, y de 98× en Zerilli. $L=\psi'/\psi$ coincide con SciPy a menos de 1e-9 relativo en 4 estrellas, 4 frecuencias y 4 variantes de rama. (ii) Testigo de 6 kHz con las mismas semillas: 9 raíces en 1,19 s frente a 28,2 s (24×), más unos 4 s de compilación JIT por proceso, porque la caché de Numba no se reutiliza con funciones como argumento. Re: diferencias ≤ 1,9e-9 relativo (≤ 1,9e-5 Hz). Im: ≤ 4,8e-6 Hz en todos los modos salvo la $p_2$ sin axión. En esta, $-\mathrm{Im}\,\nu$ pasa de 1,9608e-4 a 2,3842e-4 Hz.
- **Control de tolerancias (P1).** Con rtol 1e-11 y 1e-12, SciPy y Numba coinciden para la $p_2$ sin axión en $-\mathrm{Im}\,\nu=2{,}0959\times10^{-4}$ Hz (2,09590e-4, 2,09614e-4 y 2,09588e-4). Con rtol 1e-10, SciPy (valor versionado) y Numba se desvían −1,4e-5 y +2,9e-5 Hz. Esta Im no está resuelta a la tolerancia nominal, en ninguna de las dos implementaciones, y el valor versionado tiene un error de un 7 %. Con la misma semilla, la $f$ acoplada da $-\mathrm{Im}\,\nu$ = 1,1345766 (SciPy, 1e-10), 1,1345764 (SciPy, 1e-11), 1,1345701 (Numba, 1e-10), 1,1345764 (Numba, 1e-11) y 1,1345767 Hz (Numba, 1e-12). La $p_2$ acoplada da 9,9478750–9,9478760 Hz. Las diferencias entre implementaciones son de 1–3 veces la tolerancia de parada de Muller (1e-9 |ν|, 2e-6 Hz para la $f$). Consecuencia para la fase III: con rtol 1e-10 y la tolerancia de Muller actual, el amortiguamiento de la $p_1$ a 10 kHz (6,7e-6 Hz) queda por debajo de la resolución absoluta de Muller (unos 7,4e-6 Hz).
- **Conclusión (P1).** Se confirma una aceleración de 24× con resultados equivalentes dentro del ruido numérico que ya tenía el método. Se refuta la expectativa de que todas las raíces coincidan a la precisión de redondeo: las raíces solo están determinadas hasta el ruido de la integración y de Muller. Incorporarlo al módulo, y decidir la caché JIT y la opción de conservar SciPy, queda pendiente de José.
- **Integración en N3 (decisión de José: opción, SciPy por defecto).** `fastdop.py` y `modes.use_integrator`, con `run.py --integrator scipy|numba` registrado en el manifiesto y en los metadatos de la tabla, y los núcleos compilados antes del fork. `numba` queda como dependencia opcional (`pyproject`, `fast`) y se añadió a las bibliotecas permitidas en la prueba de independencia. Una prueba rápida nueva compara el núcleo con `solve_ivp` en la cola, Zerilli y la condición escalar. Pasan 8 pruebas de N3/caché y 3 de independencia. `N3 --quick` por defecto reproduce bit a bit las filas versionadas de 6 kHz (4/4 comprobaciones; 25 s). Con `--integrator numba` también pasa 4/4, en 7,8 s, de los que 4,5 s son de compilación y 1,1 s del paso 10; las diferencias son las del prototipo. No se ha ejecutado el barrido completo con Numba.
- **Barrido completo con `--integrator numba` (2026-12-14, salida en un directorio temporal; salidas versionadas sin cambios).** Tarda 18 s de reloj (5,9 s de compilación JIT, 3,9 s el paso 10 y 4,0 s el paso 25, con 6 procesos), frente a los 102 s del barrido SciPy versionado. Se localizan las 72 raíces (36 sin perturbación escalar y 36 acopladas) y todas conservan el signo de Im. Re: diferencia máxima 5,8e-9 relativo en las 36 sin perturbación escalar y 1,7e-8 en las acopladas (la $f$ a 15 kHz, 3,4e-5 Hz, que en SciPy se mueve 5–8e-9 con las variantes del paso 25). Im: diferencia máxima 3,0e-5 Hz en valor absoluto. Las mayores diferencias relativas aparecen en amortiguamientos no resueltos o casi no resueltos: la $p_2$ sin perturbación escalar a 4 kHz (1,86e-4 Hz, 16 %) y la $p_2$ acoplada a 15 kHz (3,97e-4 Hz, 3,9 %). La $p_1$ acoplada a 10 kHz pasa de 6,728e-6 a 6,890e-6 Hz (2,4 %) y conserva el signo. Las comprobaciones dan el mismo resultado que las versionadas: pasan las mismas y fallan las mismas tres (H33 en Re por la $p_2$ a 11 kHz con 2e-6, y los controles negativos 3 y 4), con magnitudes casi iguales (control 4: 4,2e-7 frente a 3e-7 Hz). Conclusión: el integrador compilado es equivalente dentro del ruido numérico que ya tenía el método. Los amortiguamientos por debajo de unos 1e-3 Hz no están resueltos con rtol 1e-10 y la tolerancia actual de Muller, y deben tratarse como cotas en la fase III.

## 9. Fase II: validación de N3 de extremo a extremo con un politropo (premisa para revisar, 2026-12-14)

- **Estado de partida.** N2 no tiene salidas versionadas (`N2_modes_fullgr_noaxion/outputs/` no existe). Su último registro es el del README y de MIGRATION, ítem 11: 5/7 comprobaciones con los límites antiguos, y no se ha vuelto a ejecutar con los límites del 2026-11-18. N2 integra el politropo analítico junto con las perturbaciones, a frecuencia real. Toma Re ω del mínimo de $|A_\mathrm{out}|^2$ e Im ω de un ajuste parabólico, y necesita rtol 1e-11. N3 usa la tabla de S1, las tablas de Laurent y la raíz compleja de $A_\mathrm{in}$ con Muller, a rtol 1e-10. Ningún tramo de N3 posterior a las matrices (centro, superficie, extracción ni raíces) se ha comparado con un resultado publicado.
- **Premisa.** Un politropo $p=\kappa\varepsilon^2$ ($\varepsilon$ = densidad de energía; $\kappa=1{,}3346\times10^5$ cgs, $\kappa/G\approx2{,}0\times10^2$ km²), escrito por S1 en su formato de tablas sin axión (EOS en MeV fm⁻³ con $n$ fijada por la primera ley, superficie en $p=10^{-10}p_c$), pasa por el código de N3 sin cambios. Entonces reproduce LMI97 (modo $f$, $l=2$–5, M = 1,4 M☉, R = 14,45 km) y YK97 ($f$, $p_1$, $p_2$, $l=2$–5, M/R = 0,1 y 0,2).
- **Riesgo identificado (medido).** En la matriz interior de N3 solo el coeficiente de X en W′ escala como $1/c_s^2$ (potencia 1,01–1,02 al bajar $c_s^2$ de 1e-2 a 1e-6). En el politropo $c_s^2=2\kappa\varepsilon\propto(R-r)$ y X → 0: la superficie es un punto singular regular que la estrella BSk26, con corteza, no ensaya. La tabla de Laurent interpola $r^2A$ con splines cúbicos sobre nodos uniformes en ln p, geométricos en $R-r$; hay que medir su error entre nodos cerca de la superficie. Para este EOS, $\ln\varepsilon(\ln p)$ es lineal y el spline de N3 la reproduce exactamente.
- **Resolución esperada de Im ω (predicción).** Con la tolerancia de Muller (1e-9 |ω|), Im ω/Re ω vale 3,3e-4, 2,5e-6, 2,1e-8 y 1,7e-10 para $l$ = 2, 3, 4 y 5. Se espera Im resuelta para $l=2,3$, marginal para $l=4$ (resolución de un 5 %) y no resuelta para $l=5$ (solo una cota).
- **Lo que no valida.** La propagación por la cola del condensado ni la condición escalar exterior: sin axión, $r_m=R$ y no se integra la cola. Eso sigue dependiendo de los controles internos del paso 25.
- **Pendiente de José antes de escribir código.** La premisa, el lugar de los cambios (gancho de EOS en S1 o integrador propio del politropo), los criterios de aceptación y volver a ejecutar N2 completo.
- **Decisión de José (2026-12-14).** El politropo se usa solo como prueba, con una comparación breve con la literatura: el modo $f$ de LMI con $l=2$ (Re e Im) y, como mucho, un punto de YK. No se hará un estudio extenso de criterios ni de convergencia. Nueva línea propuesta por José: explorar varias EOS de CompOSE además de BSk26, para dar más valor al artículo.
- **Observación técnica.** N1, N3, N4 y `common/star_table.py` ya reconstruyen la EOS a partir de la tabla (n, ε, p) de S1; solo el nombre `eos_bsk26.csv` está fijado en el código. S1, en cambio, usa una instancia global de BSk26 (ajustes analíticos) en `star.py` y `star_logp.py`. Un único gancho de EOS tabulada en S1, con el nombre del archivo como parámetro en los consumidores, sirve para el politropo de prueba y para las tablas de CompOSE.
- **Premisa de la línea CompOSE (pendiente de revisión).** El acoplamiento axiónico $\varepsilon(n,a)=\varepsilon_0(n)+n[m^*(a)-m_N]$ solo requiere $\varepsilon_0(n)$ y $p_0(n)$. Por eso se aplica sin cambios a EOS frías, en equilibrio β y nucleónicas. Las EOS con hiperones o quarks quedan fuera, porque el término $\sigma_N$ describe nucleones. Conviene usar EOS unificadas (corteza y núcleo coherentes), porque los modos $p$ y la condición en la superficie dependen de la corteza. Cada tabla debe dar $p$ monótona y $c_s^2$ suave, y su error de interpolación debe medirse como el de BSk26. Antes de escribir código hay que fijar con José qué EOS se usan, a qué presión central o masa fija se comparan, y descargar cada tabla de CompOSE con su permiso.
- **Decisión de José (2026-12-14).** Lista de EOS: BSk22, BSk24, BSk26, DD2, SLy4 y APR. Se construye el gancho de EOS en S1.
- **Hipótesis (gancho de EOS en S1).** Si `Star` y `StarLogP` reciben la EOS como argumento (por defecto, la misma instancia BSk26) y se añade una clase `TableEOS(n, ε, p)` con los mismos splines que `bsk26.EOS`, las tablas BSk26 de S1 no cambian ni un byte. Comprobación: testigo de S1 (6 kHz y la estrella sin axión) en un directorio temporal, con los CSV comparados por hash.
- **Hipótesis (prueba breve del politropo).** Un politropo $p=\kappa\varepsilon^2$ tabulado ($\kappa/G=199{,}96$ km²; $n=\varepsilon/[m_N(1+\kappa\varepsilon)]$ por la primera ley), con $p_c$ ajustada a 1,4 M☉ y escrito con los escritores de S1, pasa por N3 sin cambios. Debe reproducir LMI97 con $l=2$ ($R=14{,}45$ km, Re ω = 1,2016 y |Im ω| = 3,95e-4 en unidades $\sqrt{M/R^3}$), dentro de los criterios de N2 (5e-5 en Re y 2 % en Im).
- **Resultado (gancho de EOS).** Se confirma. `Star.eos` (BSk26 por defecto, como atributo de clase), el argumento `eos=` en `StarLogP`, `eos_table.TableEOS` y `write_eos(..., eos)` dejan idénticos byte a byte la EOS BSk26 y la estrella sin axión del testigo. Pasan las pruebas de S1 (9) y la suite rápida completa (33). Observación aparte: la tabla de 6 kHz de S1 no es reproducible bit a bit entre ejecuciones, ni siquiera con el código anterior. En cinco ejecuciones hubo tres hashes distintos, con diferencias de 4–9e-15 relativo solo en la cola lejana ($r>51$ km, θ y θ′). La causa no se ha investigado.
- **Resultado (prueba breve del politropo LMI).** Se confirma. $p_c=45{,}365$ MeV fm⁻³ da M = 1,4000 M☉ y R = 14,449 km (LMI: 14,45). El modo $f$ con $l=2$, calculado por N3 sin cambios, da Re ω = 1,201596 (LMI 1,2016; −4,2e-6) y |Im ω| = 3,9442e-4 (LMI 3,95e-4; −0,15 %), igual con SciPy que con Numba. Es la primera validación de N3 de extremo a extremo frente a un resultado publicado: condiciones centrales, superficie con $c_s^2\to0$, extracción de Zerilli y Muller complejo. La cola del condensado sigue sin validación externa. La prueba está en `tests/test_lmi_polytrope.py` y tarda 5 s.
- **CompOSE: entradas candidatas (consulta del 2026-12-14, sin descargas).** Todas son tablas frías en equilibrio β, nucleónicas y unificadas: PCP(BSK22) /eos/256, PCP(BSK24) /eos/253, PCP(BSK26) /eos/258, RG(SLY4) /eos/134, GPPVA(DD2) /eos/217 (corteza interna y núcleo unificados) y APR(APR) unified crust /eos/328 (sin muones). Bastan `eos.nb` y `eos.thermo`; `eos.mr` sirve para comparar M(R). La tabla PCP(BSK26) permite contrastar los ajustes analíticos de `bsk26.py`. R₁.₄ según CompOSE: 13,04 / 12,57 / 11,77 / 11,7 / 13,19 / 11,37 km.
- **Descarga de CompOSE (2026-12-14, con permiso de José).** Se descargaron `eos.nb`, `eos.thermo` y `eos.mr` de las seis EOS a `axion_ns/S1_star_background/inputs/compose/<EOS>/` (868 kB, texto ASCII). Son tablas 1D frías con una sola T y una sola Y_q. Se toman $\varepsilon=n_b m_n(Q_7+1)$ y $p=Q_1 n_b$, con $m_n$ de la cabecera. El desajuste de la primera ley es de 1e-6 (mediana) y de ≤ 5e-3 por diferencias finitas para $n>0{,}01$ fm⁻³. Limitación: el `eos.mr` de DD2 solo tiene 14 puntos.
- **Comprobación de sensatez (guion temporal; el código de S1 no cambia).** `TableEOS` con cada tabla y `StarLogP` sin axión a $p_c$ = 30–400 MeV fm⁻³. El radio a la masa dada coincide con el `eos.mr` de CompOSE entre −5 y −52 m, y nuestro R siempre es algo menor, porque S1 corta en $10^{-10}p_c$. La excepción es DD2 cerca de $M_\mathrm{max}$, con −95 m, donde M(R) es plana. La tabla BSk26 de CompOSE frente a los ajustes analíticos: $\varepsilon(p)$ difiere un 2,4e-3 por encima de 1 MeV fm⁻³ (hasta un 53 % en la corteza externa, donde los ajustes suavizan los escalones). A $p_c$ = 100, M = 1,5343 frente a 1,5359 M☉ y R = 11,701 frente a 11,707 km.
- **Problema (requiere decisión de José).** En el rango estelar (1e-8–400 MeV fm⁻³), la pendiente cruda $dp/d\varepsilon$ de las tablas es positiva y causal (≤ 0,94). En cambio, el spline cúbico de $\ln\varepsilon(\ln p)$ que usan S1 y los consumidores (copiado de `bsk26.EOS`) sobreoscila en los cambios de pendiente de las tablas y da $c_s^2<0$. Ocurre en la corteza externa de BSk22/24/26 y DD2 ($p\approx3\times10^{-10}$–$5\times10^{-4}$ MeV fm⁻³) y en la unión corteza–núcleo de SLy4 ($p\approx0{,}12$–0,17) y APR ($p\approx0{,}53$). $c_s^2>1$ solo aparece por encima de 440–900 MeV fm⁻³. Como las matrices de perturbación contienen $1/c_s^2$ (W′ ← X), estas tablas no pueden usarse con la interpolación actual. Opciones: (a) que S1 remuestree cada tabla con un interpolante monótono (p. ej. PCHIP en ln–ln) y escriba una tabla densa, sin tocar los consumidores; (b) cambiar el interpolante en S1 y en `common/star_table.py`. Las dos son un cambio de método numérico. Además, la tabla de SLy4 empieza en $p=2{,}1\times10^{-8}$ MeV fm⁻³, por encima del corte de S1 ($10^{-10}p_c=10^{-8}$ a $p_c=100$); el corte tendría que ser $\max(10^{-10}p_c,\ \text{unas veces } p_\mathrm{min})$.
- **Decisión de José (2026-12-14).** En la transición corteza–núcleo se interpola por un solo lado. No es físico interpolar con puntos a ambos lados (núcleos frente a materia uniforme). Cada fase lleva su propio interpolante, cortado en la presión de transición, igual que S1 ya separa la estrella y la cola en $r_k$. El cambio afecta también al lector común (`common/star_table.py`, usado por N1, N3 y N4), que reconstruye la EOS desde la tabla. La EOS BSk26 de ajustes analíticos no tiene corte y debe seguir igual byte a byte.
- **Pendiente.** Hay que localizar la transición en cada tabla a partir de la composición (`eos.compo`: fracción de núcleos pesados), no de los síntomas de la interpolación. También hay que decidir qué hacer con la corteza externa. Allí $c_s^2<0$ en BSk22/24/26 y DD2 viene de los cambios de núcleo, que también son transiciones de primer orden: el mismo argumento pediría cortar en cada cambio de composición.
- **`eos.compo` (2026-12-14, con permiso).** Descargado para cinco de las seis EOS (unos 400 kB). APR no lo tiene en CompOSE (404). Índice de fase: BSk22/24/26 tienen corteza externa (1), corteza interna (2) y núcleo (0); SLy4, corteza (4) y núcleo (3); DD2, fases 0, 7 y 6. El goteo neutrónico está en $p\approx5\times10^{-4}$ MeV fm⁻³ y la transición corteza–núcleo en $p$ = 0,23–0,39 (BSk, DD2) o 0,146–0,163 (SLy4).
- **Diagnóstico (guion temporal; el código no cambia).** Con el mismo spline cúbico por fase, $c_s^2>0$ en la corteza interna y en el núcleo de todas las tablas. Siguen negativos la corteza externa entera de BSk22/24/26 y DD2, por los saltos de núcleo dentro de la fase (en cada cambio de núcleo dp/dε cae unas diez veces en una sola fila; p. ej. BSk22 ⁶⁴Ni → ⁶⁶Ni → ⁸⁶Kr), y SLy4 a 0,12–0,14, justo antes del salto.
- **Indicación de José: el salto corteza–núcleo se identifica cerca de la mitad de la densidad nuclear.** Criterio probado: la pendiente cruda mínima dp/dε entre filas consecutivas con $0{,}03<n<0{,}12$ fm⁻³. Es nítido en SLy4 (filas 141/142, $n$ = 0,0437 → 0,0479, $p$ = 0,1445 → 0,1463; pendiente 4,3e-4 frente a 3,8e-3 la siguiente) y en APR (filas 1731/1732, $n$ = 0,0874 → 0,0900, $p$ = 0,494 → 0,501; 2,7e-3 frente a 5,1e-3 y vecinos ~1e-2). Cortando ahí, con un spline a cada lado, $c_s^2>0$ en ambos lados para $p\ge10^{-3}$. En BSk22/24/26 y DD2 (tablas unificadas) no hay salto visible: el mínimo no se distingue del siguiente y no coincide con el cambio de fase de `eos.compo`. Para ellas la transición se toma del índice de fase. Detalle de SLy4: `eos.compo` asigna la fila 142 (A ≈ 40) todavía a la corteza, pero el salto en ε está entre 141 y 142, así que la fila 142 queda en el lado del núcleo.
- **Abierto.** La corteza externa ($p<5\times10^{-4}$) sigue con $c_s^2<0$ por los saltos de núcleo, que también son transiciones de primer orden. Opciones: (i) cortar en cada cambio de núcleo; (ii) un interpolante monótono (PCHIP) dentro de la corteza externa.
- **Decisión de José: opción (ii).** Interpolante monótono (PCHIP) en la corteza externa.
- **Implementado.**
  - `common/eos_interp.piecewise`: un interpolante por fase (cúbico o PCHIP) empaquetado como un único PPoly. En el hueco entre la última fila de una fase y la primera de la siguiente, cada lado se extrapola hasta el punto medio en ln p.
  - `TableEOS(..., piece, kinds)` y `write_eos`: columna `piece` y parámetros `pieces` y `p_breaks_MeV_fm3`.
  - `common/star_table` reconstruye la misma EOS por fases. `_EOS` busca ahora en los nodos del interpolante (las filas más los cortes); en BSk26 coinciden con las filas.
  - `S1_star_background/compose.py` lee las tablas CompOSE. Corta en cada cambio de fase de `eos.compo`, salvo donde hay un salto nítido de densidad cerca de $n_0/2$ (SLy4, APR), que fija la transición corteza–núcleo. Usa PCHIP por debajo del goteo neutrónico.
- **Resultado.**
  - $c_s^2>0$ en todo el rango estelar ($3\times10^{-9}$–1000 MeV fm⁻³) en las seis tablas; mínimo 1,75e-5 en la corteza externa.
  - La reconstrucción de los consumidores coincide con S1 (0 en `_EOSVec`, 2e-15 en la vía rápida).
  - M(R) frente a `eos.mr`: −5 a −66 m (DD2 cerca de $M_\mathrm{max}$: −104 m).
  - BSk26 queda idéntica byte a byte (EOS y estrella sin axión). `star_nua6` reproduce uno de los hashes conocidos del ruido entre ejecuciones de S1.
  - Suite rápida: 33 pasan.
- **Problema nuevo (requiere decisión).** Las discontinuidades de ε en los cortes son reales donde la tabla tiene un salto: SLy4 +8,6 % (la tabla da +9,7 %) y APR +2,2 %. Donde la tabla no tiene salto, las crea la extrapolación de cada lado a través del hueco entre filas: en la corteza–núcleo de BSk22/24/26 y DD2, de −5,6 % a +2,7 %; en el goteo, BSk −1 a −3 % y DD2 +137 % (su tabla salta de $n=2{,}7\times10^{-4}$ a $2\times10^{-3}$ fm⁻³). El goteo no separa núcleos de materia uniforme (hay núcleos a ambos lados), así que el argumento de José no obliga a cortar ahí. Propuesta: no cortar en el goteo y usar PCHIP en toda la corteza.
- **Pendiente para los modos.** Con ε discontinua en la transición corteza–núcleo, N1, N3 y N4 necesitan condiciones de salto en $r_t$. Ahora mismo interpolan los coeficientes con splines a través del salto. Las EOS de CompOSE no deben usarse en los modos hasta resolverlo.
- **Decisión de José: cortar también en el goteo neutrónico,** con derivadas unilaterales como en la transición corteza–núcleo.
  - En el hueco entre fases, cada lado se extrapola linealmente en ln–ln desde el valor y la pendiente de su última fila. La extrapolación cúbica daba casi lo mismo, salvo en la corteza–núcleo de DD2 (−5,6 % → −0,9 %).
  - Corrección de lo anotado antes: la mayoría de los saltos de ε en los cortes están en los datos, no los crea la extrapolación. En el goteo de DD2 la tabla sube ε ×7,5 con p ×3,9; en el goteo de BSk la pendiente d ln ε/d ln p pasa de 0,75 a 1,4–1,7. Con DD2 así, M(R) frente a `eos.mr` queda en −16, −5 y −93 m.
- **Fallo encontrado con las gráficas de $c_s^2$ y corregido.** La tabla BSk26 no es monótona en p en las filas 275/276 (0,294691 y luego 0,294582). `compose.read` ordenaba por p, lo que inventaba una pendiente negativa que el buscador de saltos tomaba por la transición corteza–núcleo (corte en p = 0,2946, dentro de la corteza interna). Ahora se mantiene el orden de la tabla y se descartan las filas en que p no crece, como hace `TableEOS`. El corte de BSk26 queda en p = 0,345, dentro del hueco real 0,329–0,363.
- **Rasgos que quedan (de las tablas, sin tocar).**
  - Corteza externa: $c_s^2$ cae un orden de magnitud en cada cambio de núcleo; PCHIP lo sigue sin oscilar.
  - BSk22: un pico de $c_s^2$ hasta 0,012 en p ≈ 0,17, porque el spline cúbico amplifica dos filas muy juntas (278/279, Δn = 1e-4) con pendiente cruda baja.
  - DD2: ondulación en p ≈ 0,3 que ya está en las filas.
  - Gráficas en el scratchpad de la sesión: `cs2_interpolations.png`, `cs2_crust_core_zoom.png`, `cs2_eos_compare.png`.
- **Corteza externa (2026-12-14).** Las seis cortezas externas proceden de tres modelos distintos.
  - BSk22/24/26: masas experimentales (AME2016) hasta $p\approx4\times10^{-5}$ MeV fm⁻³ y, por encima, HFB-22/24/26.
  - DD2: la corteza externa de BSk22, idéntica (mismos 18 núcleos).
  - SLy4 (Gulminelli–Raduta 2015): modelo de gota líquida con A y Z que varían con suavidad.
  - APR: corteza reconstruida con CUTER, también suave, sin `eos.compo`.
  - Diferencias en ε a igual p: hasta un 6 %.
- **Decisión de José: corteza externa de SLy4 para todas.** Interesan los modos f y p, para los que la corteza externa es irrelevante. Se trata solo de evitar el ruido numérico de las derivadas tomadas a través de los saltos de composición.
- **Implementación (`compose.load(name)`, por defecto `outer='SLY4'`).**
  - Por debajo de su goteo, cada tabla se sustituye por las filas de SLy4 hasta el goteo de SLy4 (un trozo PCHIP). Por encima se conservan las filas propias de la tabla (corteza interna y núcleo) y su propio corte corteza–núcleo.
  - El goteo se toma del índice de fase (BSk, DD2) o, donde la tabla no lo marca, de la rodilla de dp/dε entre filas consecutivas (cociente ≤ 0,6 para $10^{-4}<p<2\times10^{-3}$). SLy4: fila 85, $n=2{,}51\times10^{-4}$ fm⁻³, $p=4{,}82\times10^{-4}$. APR: fila 859, $n=2{,}39\times10^{-4}$, $p=4{,}71\times10^{-4}$. El cociente es 0,50 y 0,43; el siguiente menor, 0,81.
  - La tabla de SLy4 empieza en $p=2{,}1\times10^{-8}$ MeV fm⁻³. Por eso la superficie es $p=\max(10^{-10}p_c,\ 1{,}001\,p_\mathrm{min})$ (`surface_p_frac`); 1,001 es el margen del propio S1, que trata $p\le1{,}0001\,p_\mathrm{min}$ como vacío. No se extrapola por debajo de la tabla.
  - `load(name, outer=None)` devuelve la tabla con su propia corteza.
- **Resultado.**
  - $c_s^2$ es suave por debajo del goteo en las seis; mínimo 3,1e-4 en la superficie (antes 1,8e-5 en cada cambio de núcleo).
  - Saltos de ε en el goteo: BSk −0,7 a −2 %, SLy4 +1,9 %, APR +7,1 % (corteza externa de SLy4 frente a la corteza interna de APR), DD2 +91 % (el hueco de su propia tabla, $n$ = 2,7e-4 → 2e-3).
  - R frente al `eos.mr` de CompOSE (calculado con la corteza propia y una superficie más baja): −1 a −69 m (DD2 cerca de $M_\mathrm{max}$: −92 m).
  - La reconstrucción de los consumidores coincide con S1 (1,8e-15). Pruebas de S1 y LMI: 10 pasan.
  - Gráfica: `cs2_sly4_outer.png` en el scratchpad de la sesión.
- **Indicación de José: no usar splines cúbicos** (innecesarios y ruidosos) y comparar con una interpolación lineal en log.
  - Añadido el tipo `'linear'` a `common/eos_interp.piecewise` (rectas en (ln p, ln ε) y (ln p, ln n) entre filas) y `compose.load(name, kind=...)`, que fija un mismo tipo en todas las fases. El valor por defecto sigue siendo PCHIP en la corteza externa y cúbico en el resto, pendiente de decisión.
  - Comparación, corteza externa de SLy4 para todas:
    - Lineal frente a PCHIP: $c_s^2$ con mediana 5e-4–1e-3 y máximo 11–48 % (en las filas irregulares de las tablas); ε ≤ 0,6 % (DD2: 6 % en su hueco del goteo).
    - Con interpolación lineal, $c_s^2$ salta en cada fila: mediana 0,02–0,7 %, percentil 90 del 0,5–5 %, máximo 19–130 %.
    - Estrellas con $p_c$ = 60 y 200: lineal frente a PCHIP, ΔM de −5e-4 a +2e-6 M☉ (la mayor, SLy4, la tabla con filas más espaciadas: la cuerda en log subestima ε de forma sistemática, error de segundo orden) y ΔR ≤ 1,8 m. Cúbico frente a PCHIP: ΔM ≤ 4e-7 M☉, ΔR ≤ 0,04 m (el ruido del cúbico no afecta a M y R).
  - Gráficas: `cs2_linear_vs_pchip_full.png` y `cs2_linear_vs_pchip_zoom.png` en el scratchpad de la sesión.
- **Decisión de José: PCHIP en todas las fases.** Es ahora el valor por defecto de `compose` (todas las fases, con la corteza externa de SLy4); `kind=` permite forzar 'cubic' o 'linear' para comparar.
  - Resultado: $c_s^2>0$ en todo el rango, mínimo 3,1e-4.
  - Saltos de ε en los cortes: goteo −2,3 a +1,7 % (BSk, SLy4), APR +7,3 %, DD2 +92 %; corteza–núcleo −0,2 a +8,7 %.
  - R frente a `eos.mr`, sin cambio apreciable respecto al cúbico.
  - La reconstrucción de los consumidores coincide con S1 (≤ 1,9e-15). Pruebas de S1 y LMI: 10 pasan.

## 10. Condiciones de salto en las discontinuidades de densidad (2026-12-14)

- **Premisa (revisada con José).** Conversión lenta: la composición queda congelada durante la oscilación y la interfaz se mueve con el fluido.
  - Son continuos $\xi^r$ y $\Delta p$ (es decir, W y X), las perturbaciones métricas H1 y K, y δθ y δθ′.
  - En el artefacto de D2 no aparecen dε/dr ni dn/dr; solo ε, n, $c_s^2$ (saltos finitos), dε/dn = (ε+p)/n (continuo en una transición de equilibrio), Φ″ y θ″ (finitos). No hay términos delta.
  - La condición de salto es, por tanto, «el mismo vector de estado a ambos lados de $r_t$». H0 y V, algebraicos, saltan solos.
- **Numérica.**
  - S1 localiza cada radio de corte $r_t$ (donde $p=p_t$; S1 integra en ln p) y parte la tabla densa de la estrella en él, como ya hace en $r_k$.
  - El lector común parte allí sus splines.
  - N3 parte sus tablas de coeficientes de Laurent en cada $r_t$ y reinicia la integración interior en $r_t$ con el mismo estado.
  - Los cortes del goteo se tratan igual.
  - Las estrellas BSk26 (sin cortes) no cambian.
- **Validación externa.** Miniutti, Pons, Berti, Gualtieri y Ferrari (2003, MNRAS 338, 389), tabla 1.
  - Politropos Γ = 2 con $p=K\rho^\Gamma$ para $\rho>\rho_d+\Delta\rho$ y $K(1+\Delta\rho/\rho_d)^\Gamma\rho^\Gamma$ para $\rho<\rho_d$, con $K(1+\Delta\rho/\rho_d)^2$ = 180 km² y M = 1,4 M☉.
  - Comprobado: ρ es la densidad de energía. Nuestro modelo sin salto da R = 13,442 km y $\rho_c$ = 0,920e15 g cm⁻³ (tabla: 13,44 y 0,92e15).
  - Filas de referencia (R km; $\nu_f$, $\nu_{p1}$, $\nu_g$ kHz):
    - Sin salto: 13,44; 1,666; 4,045.
    - $\rho_d$ = 7e14 g cm⁻³, Δρ/ρ_d = 0,1: 12,92; 1,792; 4,260; 0,659.
    - $\rho_d$ = 7e14 g cm⁻³, Δρ/ρ_d = 0,2: 11,83; 2,088; 4,750; 0,987.
- **Hipótesis.** Con las condiciones de continuidad y las tablas partidas, N3 (sin axión) reproduce R, $\nu_f$, $\nu_{p1}$ y el modo de discontinuidad $\nu_g$ de esas filas dentro de los dígitos publicados (≤ 0,5 %). Sin partir las tablas (splines a través del salto), el resultado depende de la malla y no converge al publicado.
- **Resultado (2026-12-14).** Hipótesis principal confirmada; la parte de «sin partir no converge» queda refutada a esta precisión.
  - Implementación:
    - S1 detiene y reinicia la integración en ln p en cada corte; los radios de corte son nodos de la tabla densa, interpolada con un spline por fase. Los metadatos llevan `r_breaks_km` y `p_breaks_MeV_fm3`.
    - `common/star_table.py` parte sus splines en esos radios.
    - N3 tiene una tabla de coeficientes por fase y reinicia la integración en $r_t$ con el mismo estado.
  - Miniutti et al. 2003, tabla 1, l = 2, M = 1,4 M☉, $\rho_d$ = 7e14 (nuestro valor / publicado):
    - Sin salto: R = 13,442 / 13,44 km; $\nu_f$ = 1,6659 / 1,666; $\nu_{p1}$ = 4,0451 / 4,045.
    - Δρ/ρ_d = 0,1: R = 12,923 / 12,92 km, $\rho_c$ = 1,19e15 / 1,19e15; $\nu_f$ = 1,7914 / 1,792 (−3,6e-4); $\nu_{p1}$ = 4,2599 / 4,260; $\nu_g$ = 0,6593 / 0,659.
    - Δρ/ρ_d = 0,2: R = 11,827 / 11,83 km, $\rho_c$ = 1,77e15 / 1,77e15; $\nu_f$ = 2,0878 / 2,088; $\nu_{p1}$ = 4,7494 / 4,750; $\nu_g$ = 0,9870 / 0,987.
    - Todo dentro de los dígitos publicados (peor caso −3,6e-4). El modo g de discontinuidad tiene Im ν ~ 1e-8 – 1e-10 kHz: casi no radia, como se espera.
  - Sin partir las tablas (Δρ/ρ_d = 0,2; splines y DOP853 a través del salto): Re cambia +3,7e-6 (f), −1,0e-5 (p1) y −5,9e-5 (g); Im cambia +3,4e-5, −1,0e-4 y +1,9e-3. Con 4000 u 8000 nodos en s, los mismos cuatro dígitos.
    - El error de no partir es pequeño (el paso adaptativo absorbe el salto), pero no nulo y peor en el modo g. Se mantiene la versión partida, que es la condición de salto exacta.
  - Sin cambios para BSk26:
    - S1: `eos_bsk26.csv` y `star_noaxion.csv` idénticos byte a byte a los de HEAD en esta máquina.
    - Las estrellas con axión difieren por el ruido conocido de S1: dos ejecuciones de HEAD dan δ_c distinto en 5e-11 para ν_a = 3. El camino sin cortes llama a `solve_ivp` exactamente igual. Se restauraron las salidas confirmadas.
    - N3 `--quick`: idéntico byte a byte a HEAD.
  - Pruebas: `pytest tests` (34, incluida la nueva `test_density_jump.py`, unos 8 s) pasan.
  - Pendiente:
    - N4 (variables ξ, ΔP, δθ, δθ′: mismo tratamiento).
    - N1, que está en producción y requiere comparación documentada.
    - Correr las estrellas CompOSE por N3: cada salto (goteo y corteza–núcleo) añade un modo g de discontinuidad cerca de las búsquedas f/p.
- **Decisión (2026-12-14, José): N4 sin condiciones de salto por ahora.**
  - Motivos:
    - N4 solo usa estrellas BSk26, que no tienen cortes.
    - Los saltos de las EOS CompOSE son pequeños o están en la corteza, y no crean modos radiales nuevos.
    - El objetivo son los modos f y p, que ya cubre N3.
  - Medida: `RadialTables` se niega (ValueError) a construir tablas para una estrella con `r_breaks_km`, en lugar de interpolar en silencio a través del salto.

## 11. N3 en las estrellas CompOSE (2026-12-14)

- **Configuración.** 1,4 M☉, sin axión, l = 2. EOS: BSk22, BSk24, BSk26, SLy4, DD2 y APR (corteza externa SLy4, PCHIP, cortes en el goteo y en corteza–núcleo, condiciones de salto de §10).
- **Prueba con SLy4** (integrador SciPy, Muller desde una sola semilla):
  - R = 11,687 km; cortes en r = 10,906 km (corteza–núcleo) y 11,311 km (goteo).
  - $\nu_f$ = 1,9314 kHz, Im = −8,3e-4 kHz.
  - Desde 2,6 $\nu_f$, Muller acabó en 10,70 kHz con Im = −6e-8: probablemente no es p1.
- **Método acordado con José.** Integrador Numba de N3 (0,02 s por evaluación frente a 1,06 s; la amplitud coincide en 1e-7). Barrido de |A_in| en ν real de 1 a 12 kHz cada 0,02 kHz; cada mínimo local siembra Muller, y la lista ordenada de raíces identifica f, p1, p2 y los modos de interfaz.
- **Hipótesis.**
  - $\nu_f$ sigue el ajuste de Andersson y Kokkotas (1998) con un error de pocos por ciento en las seis EOS.
  - p1 cae entre 4 y 8 kHz, con Im de 1e-5 a 1e-4 kHz.
  - Los cortes añaden modos de interfaz casi sin amortiguar, por debajo de f (modo g de corteza–núcleo) y quizá atrapados en la corteza.
  - No hay validación externa directa: nadie ha publicado estas tablas con la corteza de SLy4.
- **Resultado del barrido (2026-12-14).** 16–18 s por estrella con Numba. Raíces de 1 a 12 kHz (Re ν y Im ν en kHz):

  | EOS | R (km) | f | p1 | raíces casi sin amortiguar |
  |---|---|---|---|---|
  | BSk22 | 13,010 | 1,6457 −6,0e-4 | 5,7019 −2,4e-5 | 8,3438 −4,0e-9; 9,0466 −6,8e-8; 10,9652 −1,8e-8 |
  | BSk24 | 12,544 | 1,7170 −6,6e-4 | 6,2655 −2,0e-5 | 8,7275 −4,5e-10; 9,8121 −7,8e-8; 11,3075 −4,0e-8 |
  | BSk26 | 11,746 | 1,8980 −8,0e-4 | 6,5044 −2,9e-5 | 9,5129 −2,1e-8; 10,6618 −7,1e-8 |
  | SLy4 | 11,687 | 1,9314 −8,3e-4 | 6,3188 −3,7e-5 | 9,4242 −2,0e-8; 10,7044 −6,5e-8 |
  | DD2 | 13,162 | 1,6124 −5,8e-4 | 5,7788 −1,7e-5 | 8,4269 −1,5e-8; 9,1698 −3,7e-9; 11,1898 −1,3e-8 |
  | APR | 11,339 | 2,0074 −8,9e-4 | 6,7201 −2,9e-5 | 9,6878 −6,8e-10; 11,4725 +1,0e-7 |

  - f y p1 salen claros en las seis EOS, con amortiguamientos del orden esperado. p1 cae entre 5,7 y 6,7 kHz, como se esperaba.
  - $\nu_f$ queda entre un 6 % y un 13 % por debajo de mi fórmula del ajuste AK98. Los coeficientes (0,78 + 1,635 (M̄/R̄³)^1/2) los escribí de memoria y no están verificados con el artículo. Sin verificarlos, esa parte de la hipótesis queda sin decidir.
  - Por encima de p1 aparecen de 2 a 3 raíces por EOS con |Im ν| de 1e-10 a 1e-7, a menudo de la magnitud del error numérico (APR da un signo positivo). Sin autofunciones no se puede decir si son p2 o modos atrapados en la corteza. No se identifican todavía.
  - No se barrió por debajo de 1 kHz: los modos g de interfaz no están incluidos.
  - Nada de esto está validado externamente.
- **Autofunciones (2026-12-14).** Todas las corridas de §10 y §11 son sin axión: `StarLogP(None, ...)` (θ = 0) y `dyn=False`; δθ no entra, y sin fondo de axión N3 lo apaga de todos modos.
  - Diagnóstico: W (ξ^r ∝ r^{l−1} W) integrado como en `basis` con t_eval, y las dos semillas combinadas con X(R) = 0. Se cuentan los nodos de Re W y el peso radial (ε+p) r⁴ |W|² en la corteza (r > r_cc) y más allá del goteo. Solo la parte radial: el movimiento horizontal no entra.
  - f: 0 nodos y 1–5 % del peso en la corteza. En BSk22 aparece un nodo cerca de la superficie, sin explicar.
  - p1: 1 nodo en el núcleo y 9–30 % del peso en la corteza.
  - Raíces casi sin amortiguar:
    - Tienen 2, 3 y 4 nodos, de los que 2–3 están en el núcleo.
    - Del 48 % al 89 % del peso radial está en la corteza (hasta el 74 % más allá del goteo).
    - |Im ν| va de 1e-10 a 1e-7 kHz.
  - Interpretación preliminar: modos acústicos concentrados en la corteza, que apenas emiten ondas gravitacionales. Tienen el número de nodos de p2, p3, … pero no el amortiguamiento de un p2 de núcleo.
  - Falta decidir si son físicos o están favorecidos por el tratamiento de la corteza (cortes, corteza de SLy4). Control posible: la misma estrella sin cortes, o con la EOS de una sola fase.

## 12. Estrellas CompOSE con condensado de axión (2026-12-14)

- **Prueba con SLy4.** ν_a = 6 kHz y la misma $p_c$ que la estrella de 1,4 M☉ sin axión: M = 1,319 M☉, R = 11,226 km, θ_c = 3,126.
  - Modos (kHz):

    | modo | con δθ (dyn) | solo fondo (bg) | sin axión |
    |---|---|---|---|
    | f | 2,0707 −1,05e-3 | 2,2729 −1,61e-3 | 1,9314 |
    | p1 | 7,1749 −3,4e-4 | 7,2425 +1,9e-6 | 6,3188 |

  - El p1 de solo fondo con Im > 0 ya se veía en BSk26 (contrato de N3: con dyn=False no se puede juzgar la estabilidad).
- **Problema en el disparo de S1.** decay_mismatch = −4,2e-3 en SLy4 y −3,2e-3 en CompOSE BSk26 ($p_c$ = 100); la BSk26 analítica da −4,4e-7.
  - El residuo del disparo frente a u_c es ruido de unos 5e-7 por debajo de |Δu_c| ≈ 1e-8: el signo cambia al azar. En la BSk26 analítica es suave hasta 1e-12, con ruido de 1e-10.
  - Brent no puede bajar de unos 1e-7 en u_c, y la cola de θ queda un 0,3–0,4 % fuera de la rama decreciente.
  - Causas posibles, sin comprobar:
    - PCHIP es solo C¹: la segunda derivada salta en cada fila de la tabla, y el control de paso de DOP853 no es suave.
    - Los reinicios en los cortes.
    - rtol = 1e-8, la tolerancia de S1 elegida para BSk26.
  - No se ha corrido el resto de EOS con axión. Pendiente de decidir con José el diagnóstico y el arreglo.
- **Diagnóstico del ruido del disparo (2026-12-14).** CompOSE BSk26, ν_a = 6 kHz, $p_c$ = 100. El ruido es la desviación del residuo respecto de su recta en |Δu_c| ≤ 1e-10.

  | caso | decay_mismatch | ruido del residuo | resolución en u_c | tiempo |
  |---|---|---|---|---|
  | BSk26 analítica, rtol 1e-8 | −4,4e-7 | 4,1e-10 | 3e-11 | 5 s |
  | PCHIP, rtol 1e-8 | −3,2e-3 | 4,1e-7 | 3e-8 | 6 s |
  | PCHIP, rtol 1e-10 | −1,2e-3 | 1,7e-7 | 1e-8 | 11 s |
  | PCHIP, rtol 1e-11 | −1,5e-5 | 5,2e-8 | 4e-9 | 18 s |
  | cúbica, rtol 1e-8 | +2,6e-6 | 6,2e-9 | 4e-10 | 6 s |
  | lineal, rtol 1e-8 | +4,3e-3 | 8,5e-6 | 3e-7 | 12 s |

  - El ruido lo controla la suavidad del interpolante de la EOS: lineal (C⁰) > PCHIP (C¹) > cúbica (C²) > analítica.
  - Los cortes no son la causa: la cúbica también reinicia en ellos y da 6e-9.
  - Bajar rtol ayuda despacio: ×8 menos ruido con rtol 1e-11, a 3 veces el coste.
  - Interpretación: DOP853 cruza en cada paso nodos de la tabla donde una derivada de ε(p) salta. Su error ya no es una función suave de la condición inicial, y el disparo amplifica ese ruido.
- **Efecto en los modos (2026-12-14).** Estrella de axión de SLy4 (ν_a = 6 kHz), con S1 a rtol 1e-8 (decay_mismatch −4,2e-3) y a 1e-11 (+3,6e-4; a esta rtol el mismatch sigue siendo ruido).
  - Cambio relativo en Re ν: ≤ 9e-9 en f y p1, con y sin δθ.
  - Cambio relativo en Im ν: f_dyn 5e-6, p1_dyn 2e-6, f_bg 3e-9. En p1_bg es 5e-4, pero esa Im vale +1,9e-6 kHz: el cambio absoluto es 9e-10 kHz.
  - Conclusión: el ruido del disparo con PCHIP no afecta a los modos a la precisión que usamos. Las estrellas CompOSE con axión se pueden calcular con la rtol por defecto. El decay_mismatch de estas estrellas no mide la calidad de los modos.
- **Seis EOS con axión (2026-12-14).** ν_a = 6 kHz, con la $p_c$ de la estrella de 1,4 M☉ sin axión. Numba. Semillas: la raíz sin axión, y si Muller no converge, la misma desplazada +4 %, +8 % y +15 %. Frecuencias en kHz (Re, Im):

  | EOS | M (M☉) | R (km) | f sin axión | f bg | f dyn | p1 sin axión | p1 bg | p1 dyn |
  |---|---|---|---|---|---|---|---|---|
  | BSk22 | 1,2587 | 12,318 | 1,6457 −6,0e-4 | 1,9932 −1,23e-3 | 1,7971 −7,7e-4 | 5,7019 −2,4e-5 | 6,6766 −3,1e-5 | 6,5921 −1,9e-5 |
  | BSk24 | 1,2776 | 11,945 | 1,7170 −6,6e-4 | 2,0717 −1,36e-3 | 1,8634 −8,4e-4 | 6,2655 −2,0e-5 | 7,2753 −6,9e-6 | 7,1987 −1,9e-4 |
  | BSk26 | 1,3141 | 11,282 | 1,8980 −8,0e-4 | 2,2448 −1,59e-3 | 2,0347 −1,01e-3 | 6,5044 −2,9e-5 | 7,4733 +4,0e-6 | 7,4035 −5,5e-4 |
  | SLy4 | 1,3187 | 11,226 | 1,9314 −8,3e-4 | 2,2729 −1,61e-3 | 2,0707 −1,05e-3 | 6,3188 −3,7e-5 | 7,2425 +1,9e-6 | 7,1749 −3,4e-4 |
  | DD2 | 1,2509 | 12,449 | 1,6124 −5,8e-4 | 1,9628 −1,20e-3 | 1,7609 −7,4e-4 | 5,7788 −1,7e-5 | 6,8734 −4,3e-5 | 6,7886 −1,1e-5 |
  | APR | 1,3321 | 10,940 | 2,0074 −8,9e-4 | 2,3464 −1,72e-3 | 2,1357 −1,11e-3 | 6,7201 −2,9e-5 | 7,7542 +5,3e-6 | 7,6864 −9,2e-4 |

  - Con la misma $p_c$, el condensado reduce M entre 0,07 y 0,15 M☉ y R entre 0,40 y 0,71 km. El efecto es mayor en las EOS más blandas en la corteza (BSk22, DD2).
  - f sube entre un 6,4 % y un 9,2 % con δθ (dyn); con solo el fondo (bg) sube del 17 al 22 %. El acoplamiento con δθ devuelve más de la mitad del desplazamiento.
  - p1 sube entre un 13 % y un 18 %; el p1 de solo fondo queda siempre 0,07–0,08 kHz por encima del acoplado.
  - Im de p1 dyn varía mucho de una EOS a otra (1e-5 a 9e-4 kHz). Puede reflejar la cercanía a modos del axión; sin comprobar.
  - El p1 de solo fondo tiene Im > 0 en BSk26, SLy4 y APR, como ya se veía en BSk26 (no sirve para juzgar estabilidad).
  - **Identificación.** Desde la semilla sin axión, el p1 de solo fondo de BSk22, BSk24 y DD2 fue a raíces de 10,9–11,7 kHz que no son p1. Resembrado en el p1 acoplado, cae 0,07–0,08 kHz por encima de él, como en las otras tres EOS. En BSk22 y DD2, el p1 dyn necesitó una semilla desplazada +8 %. Las autofunciones de las raíces con axión no se han comprobado.
  - No está validado externamente. Los decay_mismatch van de 4e-5 a 4e-3: ruido del disparo con PCHIP, que no afecta a los modos (ver arriba).
  - Scripts y datos: `axion_ns/N3_modes_fullgr_axion/explore_compose/`.
- **Autofunciones de las raíces con axión (2026-12-15).** Script `explore_compose/eigen_axion.py`, salida `eigen_axion.txt` y `.json`.
  - Método: las semillas se combinan como en `modes.incoming`. Con δθ: tres semillas y producto vectorial de X(R) y de δθ′ − L δθ en r_m. Solo fondo: dos semillas y X(R) = 0. Perfiles con SciPy y t_eval por segmentos.
  - Identificación confirmada en las seis EOS, con y sin δθ:
    - f: 0 nodos de W, 1–4 % del peso radial en la corteza.
    - p1: 1 nodo de W en el núcleo, 6–25 % en la corteza.
    - δθ tiene los mismos nodos que W: 0 en f, 1 en p1.
    - Con y sin δθ, la parte de fluido de la autofunción es casi la misma (el peso en la corteza cambia menos de un 0,3 en la tercera cifra). Las raíces resembradas de p1 bg (BSk22, BSk24, DD2) son p1.
  - El peso de la energía cinética del campo, $f_a^2 |δθ|^2$ con los pesos de N4, es de 3e-7 a 9e-7 del total radial.
    - Este número no mide la importancia dinámica de δθ: incluir δθ baja f un 9–10 % respecto de solo fondo.
    - El acoplamiento entra por el término de materia (n ∂m*/∂θ), no por la energía cinética del campo, que es pequeña porque $f_a^2$ ~ 4e-5 km² en unidades geométricas.
    - Para medir el peso de δθ en el modo haría falta incluir ese término de acoplamiento en la energía. No se ha hecho.

## 13. Energía canónica de los modos (premisa, 2026-12-15; pendiente de revisión con José)

- **Motivación.** La energía cinética del campo, $f_a^2|δθ|^2$, da un peso de 1e-6 a δθ, aunque incluir δθ baja f un 9–10 %. El acoplamiento actúa a través del término de materia: U(θ, n) = E0 (1 − g(θ)) (1 − n/n_c) da a segundo orden un término cruzado U_θn δθ δn con U_θn = E0 g1/n_c. Para medir el peso de cada parte en un modo hace falta la energía conservada del sistema acoplado.
- **Premisa.**
  - La energía de un modo es la energía canónica de segundo orden de la acción de D0, $S = \int \sqrt{-g}\,[-R/16\pi G + \tfrac12 (\partial a)^2 - V(a) - ε(n, a)]$, con las perturbaciones de métrica (Regge–Wheeler), el desplazamiento lagrangiano del fluido y δa = f_a δθ. Es la generalización de Friedman (1978) con el campo escalar y su acoplamiento.
  - Se obtiene de la segunda variación de la acción. Su densidad se separa en cinco partes: fluido (cinética y compresión), campo (cinética, gradiente y masa), acoplamiento (U_θn δθ δn y los términos en q1 δθ′ y q2 δθ), métrica, y un flujo en la superficie.
  - La parte métrica no es local ni invariante gauge por separado: solo la total tiene sentido. El reparto es una lectura dentro del gauge de Regge–Wheeler.
- **Advertencia para los QNM.** Un modo cuasinormal crece hacia fuera en el exterior, así que su energía canónica total diverge. La energía se define en el interior más la cola del axión hasta r_m. La pérdida es el flujo de ondas gravitacionales a través de una esfera, y la ambigüedad es de orden |Im ω|/Re ω (1e-4 – 1e-3).
- **Validación externa propuesta.** Balance de energía: τ = 2E/L_GW, con L_GW tomado de la amplitud de Zerilli, debe reproducir la Im ω publicada sin axión (Lindblom, Mendell e Ipser 1997, tabla I, la estrella del test LMI). Antes de usarlo hay que buscar si algún trabajo publica la energía canónica o el balance de un modo en relatividad general completa.
- **Organización propuesta (pendiente de José).**
  - Un módulo nuevo de derivación (D3), que escribe la densidad de energía y el flujo como artefacto `.eq.json` a partir de la acción.
  - Un módulo numérico que evalúa esa energía en los modos de N3. Los módulos no se importan entre sí: copiaría la maquinaria de modos, como N3 hizo con N1.
  - Los dos en etapa inicial.
- **Hipótesis.** Sin axión, el balance τ = 2E/L_GW coincide con la Im ω del test LMI en ≤ 1e-3. Con axión, el término de acoplamiento es una fracción apreciable de la energía potencial de f, del orden del desplazamiento bg → dyn (~10 %).

### 13.1 D3: lagrangiano de segundo orden (prototipo, 2026-12-15)

- **Hipótesis.** El lagrangiano de segundo orden de la acción de D0 (l = 2, polar) tiene como ecuaciones de Euler–Lagrange las ecuaciones lineales de D2 (`fullgr_linear`), una a una con un factor de fondo.
- **Construcción** (prototipo en el scratchpad, aún no es módulo):
  - Serie truncada en η hasta η²: métrica de Regge–Wheeler, √(−g), g^{μν} y Γ.
  - Gravedad con el lagrangiano ΓΓ de Landau–Lifshitz.
  - Campo a = a0 + η f_a (r/R)^l δθ Y.
  - Fluido con coordenadas lagrangianas (comóviles), como en Brown, CQG 10, 1579 (1993): n = F(φ) √(g e e)/√(−g). Comprueba n = n0 en el fondo.
  - Integral angular analítica; forma cuadrática en (q, q_t, q_r) para los siete campos.
- **Primer resultado: falla para H0, H2 y H_tr.** Las ecuaciones de K, δθ, W y V coincidían con D2, pero las de las tres componentes métricas no; un ajuste numérico con todas las ecuaciones de D2 deja residuos de 1e-3 a 7e-2.
- **Causa.** La divergencia que el lagrangiano ΓΓ descarta no se anula en la esfera: su componente θ, √(−g) w^θ, contiene g^{φφ}Γ^θ_φφ ∝ cot θ y vale ∝ cos θ en los polos. El término [√(−g) w^θ]₀^π depende de los campos.
  - Comprobado de forma independiente: añadiendo ese término, la variación del lagrangiano gravitatorio coincide con √(−g) G^{μν} linealizado (cociente 1 a precisión de máquina para H0, H2 y H_tr).
- **Resultado: hipótesis confirmada.** Con el término de los polos, las siete ecuaciones coinciden con D2 (KG, FLUID_r, FLUID_th, Ett, Err, Etr, Eang), cada una con un único factor de fondo, p. ej. EL(H0) = r⁶ e^{λ−Φ}/(20 G R⁴) · Ett.
  - BAR se cumple de forma idéntica (n sale de las etiquetas).
  - El proceso tarda unos 35 s.

### 13.2 Referencias clásicas revisadas (2026-12-15)

- **Brown, CQG 10, 1579 (1993), gr-qc/9304026.** Acción del fluido perfecto relativista con coordenadas lagrangianas (etiquetas comóviles). Es la base de la parte de fluido del lagrangiano de D3 (n a partir de las etiquetas y la métrica). No trata modos ni da números.
- **Friedman y Schutz, ApJ 221, 937 (1978).** Teoría lagrangiana newtoniana y energía canónica E_c.
  - Desplazamientos triviales η (ec. 18–22): ∇·(ρη) = 0, η·∇s = 0, ρη^i = ε^{ijk}∇_j s ∇_k f, con (∂_t + £_v) f = 0. No cambian ninguna magnitud euleriana, pero sí E_c; por eso se restringe a desplazamientos canónicos.
  - Para nuestro caso (estrella no rotante, v = 0): los triviales son independientes del tiempo, es decir de frecuencia cero. Un modo con ω ≠ 0 no contiene parte trivial, así que E_c de los modos de N3 no tiene esa ambigüedad. Hay que comprobarlo cuando se evalúe (la energía no debe cambiar al añadir un η estático).
  - No da modelos ni números.
- **Thorne, ApJ 158, 1 (1969), artículo III de la serie.**
  - Usa el gauge de Regge–Wheeler y las variables W, V, K, H0, H1 (ec. 1a, 1b), las mismas que D2.
  - Energía de pulsación (ec. 5): E_M = ½ ω² ∫₀^R (ρ + p) e^{(λ−ν)/2} [r⁻² W² + l(l+1) V²] dr, es decir la energía cinética del fluido en la velocidad máxima. Solo la parte de fluido.
  - Amortiguamiento por balance de energía (ec. 13, 14, 17b): |τ_n| = 2π σ_n⁻¹ (E_M/E_W) en la resonancia de los modos de onda estacionaria. Lo compara con la anchura de la resonancia (17a) y con dδ/dω (17c).
  - Tabla 2: modelos HW (ρ_c = 3e14 y 6e15 g cm⁻³) y V_γ (ρ_c = 5.15e14 y 3e15 g cm⁻³), con las EOS tabuladas de Hartle y Thorne (1968). Ejemplo: HW con ρ_c = 6e15, M = 0.682 M☉, 2M/R = 0.240; n = 0 tiene T = 0.3109 ms y τ = 0.19 ± 0.02 s.
  - Las barras de τ son del 10–30 % (la dispersión entre los tres métodos).
- **Lectura preliminar para la validación.**
  - Thorne es el precedente directo del test τ = 2E/P y confirma que es un método publicado.
  - Su tabla es un mal benchmark numérico: las barras son del 10–30 %, hace falta la EOS tabulada de Hartle y Thorne (1968), y su E_M ignora la energía del campo gravitatorio.
  - Propuesta: comparar τ = 2E/P con la Im ω publicada de la estrella del test LMI (Lindblom, Mendell e Ipser 1997), que es exacta. Como segunda comprobación, la parte cinética de nuestra energía debe coincidir con la ec. 5 de Thorne.

### 13.3 Módulo D3_derive_energy (etapa inicial, 2026-12-15)

- **Qué es.** El prototipo de §13.1 pasado a módulo.
- **Salidas.**
  - `second_order_lagrangian.eq.json`: L2 por partes (grav, pole, field, fluid), como coeficientes de fondo de 81 monomios cuadráticos en (X, X_t, X_r).
  - `canonical_energy.eq.json`: densidad de energía E = Σ ∂L2/∂X_t X_t − L2 (67 monomios) y flujo F = Σ ∂L2/∂X_r X_t (23 monomios).
  - Cada monomio lleva su clasificación por familias (métrica, fluido, axión).
- **Comprobaciones** (18, todas OK; el proceso tarda 73 s):
  - n = n0 en el fondo.
  - Las siete ecuaciones de Euler–Lagrange coinciden con D2.
  - Término de los polos: con él, la gravedad da √(−g) G^{μν} linealizado; sin él, no (control).
  - ∂_t E + ∂_r F + Σ X_t EL_X = 0 de forma idéntica.
  - La energía cinética del fluido coincide exactamente con la ec. 5 de Thorne (1969).
- **Acoplamiento fluido–axión en E.** Son tres monomios (W_r T, W T, calV T), todos ∝ n0 m*′ f_a: el término ∂²ε/∂n∂a δn δa = U_θn δθ δn esperado.
- **Lo que no es validación externa.** La coincidencia con Thorne (ec. 5) es una identidad de la parte cinética; el amortiguamiento no está comprobado.
- **Pendiente.**
  - Evaluar E en los modos (N5) y hacer el balance τ = 2E/P con la estrella LMI.
  - Comprobar que añadir un desplazamiento trivial estático no cambia E (Friedman y Schutz, §13.2).
- **Formas legibles en los PDF** (2026-12-15).
  - Abreviaturas: ε, p, (ε+p) = n0 ∂ε/∂n, c_s² (de dp/dn = c_s²(ε+p)/n0), p′, m*, m*′ y m*″. Se mantienen Φ0′, λ0′, a0′ y V(a0), sin usar ecuaciones de campo.
  - Cada forma se comprueba sustituyendo de vuelta las definiciones (171 coeficientes); un control verifica que la comprobación detecta una forma errónea.
  - Eliminar Φ0′ y n0′ con TOV alargaba los coeficientes; se descartó.
  - El JSON guarda los coeficientes exactos.
  - `common/pdf.py` acepta ahora entradas que no son ecuaciones (sin "= 0") y un párrafo previo; el resto de PDFs no cambia.

## 14. N5: energía de los modos y balance de energía en la estrella LMI (2026-12-15)

- **Acordado con José.**
  - N5 copia el resolvedor de N3 (modes, tables, systems y background; solo SciPy).
  - El benchmark es el balance exacto τ = 2E(<r)/F(r) de la ley de conservación de D3, comparado con la Im ω publicada por LMI (1997).
- **Estrella.** `python -m S1_star_background.run --benchmark` (nuevo, `benchmark.py`) escribe la polítropa LMI (`eos_polytrope_kappa133460`, `star_lmi`): M = 1.400000 M☉, R = 14.4488 km. No toca las demás salidas de S1.
- **Numérica.**
  - H0 y V son algebraicos; sus derivadas son simbólicas (regla de la cadena).
  - Las derivadas del estado salen de y′ = Ay.
  - Las derivadas de fondo de orden superior (Φ‴, λ″, n″, θ″) salen de las ecuaciones de fondo de D0 (Rules) como funciones numéricas aparte. Sustituirlas en las expresiones daba 1.7 millones de operaciones para V′.
  - Nada de las autofunciones se deriva numéricamente.
  - La energía necesita además dc_s²/dp (D3 contiene n0″, que depende de ε0‴(n)). Para la polítropa es exacta (1/ε). Para EOS tabuladas está pendiente de decidir con José (sería una derivada numérica de la EOS).
- **Resultados (preliminares).** El proceso tarda 77 s.
  - El modo f da w = 1.201596 − 3.9442e-4 i √(M/R³) (LMI: 1.2016, −3.95e-4).
  - Balance en R: 2E(<R)|Im ω|/F(R) = 1 + 4e-7. Dentro de la estrella (r ≥ 0.2R) se cumple a 6e-7.
  - Comparado con LMI: τ_bal/τ_LMI = 1.0015, que es la diferencia entre nuestra Im ω y la publicada.
  - **Hipótesis de §13 confirmada:** el balance reproduce la Im ω publicada (≤ 1e-3 respecto a la nuestra; 0.15 % respecto a LMI).
- **Inesperado.** La energía de Noether de D3 integrada da E(<R) < 0, y la cinética del fluido es solo el 2.8 % de |E|.
  - **Causa.** La densidad de Noether contiene una derivada total: E_Noether = E_sympl − ∂_r s, con s = ½ Σ q ∂L/∂q_r y E_sympl = ½ Σ (q_t ∂L/∂q_t − q ∂_t ∂L/∂q_t) (teorema de Euler más las ecuaciones de campo).
  - E_sympl es la forma simpléctica, el análogo relativista de ⟨ξ̇, Aξ̇⟩ + ⟨ξ, Cξ⟩ de Friedman y Schutz.
  - **Diagnóstico** (fuera del módulo):
    - E_sympl(<R) > 0 y crece de forma monótona; E_sympl = 0.909 × 2K_fluido (el 9 % restante sería la parte métrica).
    - Su balance se cumple a 1e-5 (integración por trapecios).
    - El término de superficie s(R) − s(r0) vale unas 21 veces E_sympl: el signo negativo es un artefacto del reparto de derivadas totales en L2, no física.
  - **Pendiente de José:** qué energía publica N5 (la simpléctica, la de Noether o ambas) y si E_sympl se deriva en D3 como artefacto.

### 14.1 Energía simpléctica en D3 y N5 (2026-12-15)

- **Decisión de José.** Usar la energía simpléctica y derivarla en D3.
- **D3.** Nuevo artefacto `symplectic_energy.eq.json` (+ PDF) con el término de superficie s = ½ Σ X ∂L2/∂X_r (26 monomios). Las definiciones son E_s = E + ∂_r s y F_s = F − ∂_t s.
  - **Check nuevo** (exacto, en dos puntos aleatorios): E + ∂_r s = ½ Σ (X_t P_t − X ∂_t P_t) − ½ Σ X EL_X.
  - **Controles:** el check rechaza s = 0 y s sin el monomio grav/H0*K.
  - Pasan los 22 checks. Las ecuaciones de L2, E y F son idénticas a las del commit b93d4be; solo cambian los metadatos. D3 tarda 101 s.
- **N5.** Usa E_s y deja la de Noether como segundo balance. Escribe `outputs/lmi_balance.json` y `lmi_profile.csv`. Tarda 77 s.
  - **Balance simpléctico:** 2E_s(<R)|Im ω|/F_s(R) = 1 + 8e-6; dentro (r ≥ 0.2R) se cumple a 1.2e-5. La diferencia con Noether (4e-7) es la regla de Simpson acumulada frente a s puntual.
  - **Comparado con LMI:** τ/τ_LMI = 1.0015.
  - **Positividad:** E_s(<R) > 0, y la fracción cinética del fluido es 0.55 (≈ ½, como un oscilador).
  - **Reparto** (gauge de Regge–Wheeler, solo orientativo): fluido 0.75, polo 0.20, grav 0.05.
- **Observación.** La densidad local E_s es negativa en el 0.6 % exterior del radio: E_s(<r) alcanza su máximo en r = 0.9943R, 5.6e-4 por encima de E_s(<R).
  - Yo había puesto como check que E_s(<r) fuera no decreciente. Lo cambié a E_s(<R) > 0, porque el resultado tipo Friedman–Schutz se refiere a la integral, no a la densidad.
  - Queda pendiente entender esa capa (¿términos métricos cerca de ε → 0?).

## 15. Modos polares w y axiónicos (2026-12-15)

Premisa inicial. BSk26 analítica de S1, p_c = 100
MeV/fm³, l = 2, sin axión y con ν_a = 4 kHz. Hipótesis H15.1:
la extracción sobre el eje real de N3 pierde sensibilidad a la entrante
para amortiguamientos de kHz. H17 y H23 son advertencias radiales, no
resultados polares. Probar primero la condición saliente de Zerilli por
continuación compleja en vacío, con un único control publicado (Andersson
et al., gr-qc/9503014, tabla 1, modelo 4, Mω = 0,471 − 0,056i en nuestra
convención). Después buscar w en BSk26 y ensayar el determinante de las
tres restricciones con el condensado. Semillas de Cowling de R, Paper II
tabla III, sin presuponer identificación. Exigir estabilidad frente al
radio y al contorno, rango y residuos independientes de ambos canales.
No se ha probado aún la aproximación de vacío en la cola.

José aprueba N6 (inicial) y el método anterior. H15.2: con la EOS de
la ec. 3 (κ = 100 km², ρc = 10¹⁶ g/cm³) se recuperan R ≈ 6,465 km
y ambas componentes de la frecuencia tabulada a la precisión de redondeo.
Comparar dos ángulos del rayo. En BSk26 buscar candidatos w sin axión
y probar la sensibilidad de los candidatos acoplados al corte de la cola.

H15.2 confirmada para Mω: 0,4706070923 − 0,05616167964i para
70°/40 y 55°/55 desde semillas distintas. M = 1,29990 Msol,
R = 6,46563 km (0,63 m por encima del valor citado). En BSk26
11−5i y 18−7i kHz acaban cerca del eje real con residuos GW de
0,069 y 0,797. Se rechazan. H15.3: en la zona profunda las semillas
regulares casi paralelas y la propagación hasta r_m pueden impedir
resolver las dos ondas. Examinar los valores singulares y la pérdida
de independencia de las filas en las semillas antes de aceptar ceros.

H15.3 parcial: las filas normalizadas no son casi paralelas en las
semillas de Cowling (σ_min = 0,096 y 0,387 a fracción 0,7), pero los
dos términos de la fila GW se cancelan hasta 4,5·10⁻⁹ y 3,7·10⁻¹⁰.
El candidato 11,97117−2,36065i cambia al resembrar a fracción 0,6.
H15.4: si no es sólo un cambio de cuenca de Müller, a frecuencia fija
se perderá el rango deficiente al desplazar ligeramente el corte.
Medir también el residuo de cada canal imponiendo las otras dos filas.

**Resultados preliminares.** H15.1 respaldada por la escala analítica:
a 40 longitudes de onda la razón saliente/entrante se multiplica por
exp(160π |Im ν|/Re ν) en la aproximación plana. No se repitió N3.
En BSk26 sin axión, semillas 10,4−6,3i y 17−8i kHz dan candidatos w
10,57901636−6,315778806i y 19,36194457−7,973023405i kHz.
Con 55°/55 en vez de 70°/40 y otras semillas, Re coincide a las cifras
mostradas e Im difiere en 10⁻⁹ kHz en ambos casos (relativo <2·10⁻¹⁰).
Residuos GW a las frecuencias redondeadas 1,05·10⁻¹¹ y 1,34·10⁻¹².
No hay recuento ni identificación por eigenfunciones.

H15.4 confirmada. A ν_a = 4 kHz la semilla a0 da 11,97117474−2,36064778i
kHz, con cambios de 1,4·10⁻⁷ y 1,8·10⁻⁷ kHz al cambiar de contorno.
A frecuencia fija σ_min pasa de 3,23·10⁻⁸ a 0,0117 al aumentar r_m
en sólo 0,895 km (0,700 → 0,705). Los residuos por fila GW y escalar
suben de ≈4,6·10⁻⁸ a 0,017 y 0,016. A fracción 0,6 se obtiene
11,88181662−2,53322466i (cambios de 0,08936 y 0,17258 kHz, 0,75 %
y 7,31 %). Se rechaza como identificación física. Las semillas a1
(55°/55) y del primer candidato w (70°/40) no convergen en 40 iteraciones.
Falta separar truncación de cola y pérdida de precisión en el transporte
real. No se ha extendido la búsqueda a otras estrellas con condensado.

### 15.1. Contorno de Paper II (aprobado por José)

H15.5: con Q de A6 para cada canal sobre su propio rayo de fase real
(A8–A9) se recupera el control w sin axión y los logaritmos salientes
del método directo a igual radio. Usar A11 lejos del umbral. H15.6:
al acortar la cola real a 1/m_a se reduce el problema de cancelación.
A ν_a = 4 kHz buscar desde a0 y a1 y contrastar con 0,5/m_a (tabla III).
Comparar Re e Im por separado y comprobar los residuos de ambas filas.
La dispersión publicada de Cowling no es una tolerancia para GR.

H15.5: Mω = 0,47060693 − 0,05615999i (longitud 40), compatible con
tabla 1. Para las dos semillas de Cowling y ambos cortes el error
relativo máximo de los logaritmos respecto al rayo directo cae de
3,14·10⁻⁵ a 1,23·10⁻⁶ al pasar de 40 a 240 radianes. Usamos 240.
H15.7: si la elección del radio domina sobre la del rayo, las raíces
con el método directo al mismo radio cambiarán mucho menos que al
variar el corte. Comprobar también si la semilla w ordinaria converge
a un candidato distinto con el corte corto.

H15.6 confirmada sólo para la cancelación. A 1/m_a las razones de normas
||a-b||/(||a||+||b||) GW de las semillas son 3,60·10⁻³ y 2,02·10⁻⁴,
frente a 4,5·10⁻⁹ y 3,7·10⁻¹⁰ con el corte largo. Resultados exploratorios
en kHz (semilla, corte a 1/m_a, control a 0,5/m_a reiniciado cerca del
candidato nominal):
- a0: 10,879339−3,920660i → 10,536661−3,987444i. Cambian Re en
  −0,34268 (−3,15 %) e Im en −0,06678 (|Im| +1,70 %).
- a1: 22,212795−4,500942i → 22,517511−4,991482i. Cambian Re en
  +0,30472 (+1,37 %) e Im en −0,49054 (|Im| +10,90 %).
Residuos de onda GW y escalar < 10⁻⁹ en las cuatro soluciones.
No se ha demostrado continuidad de rama. θ de equilibrio en ambos
cortes 0,1664 y 0,4027. El paso a vacío sigue siendo incierto.

H15.7 confirmada en estos candidatos: al mismo corte nominal el método
directo cambia Re en −0,0483 y +0,0683 Hz (4,4 y 3,1 ppm en módulo)
e Im en −0,0417 y +0,0293 Hz (10,6 y 6,5 ppm). Refutada la expectativa
de una raíz distinta desde 10,579−6,316i: converge al segundo candidato.
No se asigna carácter axiónico o w. No se extendió la secuencia.

### 15.2. Corte a dos longitudes y autofunciones

José pide extender el control a R+2/m_a. H15.8: si los candidatos
son estables al reducir el condensado residual, al pasar de 1 a 2
las diferencias deberían disminuir frente a las de 0,5 a 1.
H15.9: si se sigue el mismo modo, se esperan perfiles complejos
interiores más semejantes entre cortes que entre candidatos. Examinar
ξ^r/R, δθ y K con los factores radiales restituidos, solapamientos
por campo y sensibilidad a la combinación de semillas. No son energías.

H15.8 refutada para estos candidatos. R+2/m_a = 35,22853 km,
θ₀ = 0,03643. A = 11,18711644−3,45260528i y B = 22,12690612−3,85571048i
kHz. Respecto a 1/m_a, ΔRe = +307,78 y −85,89 Hz (+2,83 y −0,39 %),
ΔIm = +468,05 y +645,23 Hz (|Im| baja 11,94 y 14,34 %).
Las dos componentes reales cambian menos, pero ambas imaginarias más.
Residuos de onda GW/escalar < 1,4·10⁻¹¹ en el nuevo corte.

H15.9 apoyada por δθ y K, con matices para ξ. Perfiles de N6.profiles,
normalización δθ(R)=1. Al intercambiar la condición de radiación usada
junto con X(R)=0, diferencia máxima por campo relativa al pico < 9·10⁻⁸.
Solapamientos complejos absolutos normalizados en dr (ξ^r/R, δθ, K
con factores radiales), entre 1 y 2: A (0,950, 0,9995, 0,9986),
B (0,981, 0,9966, 0,9963). A frente a B en 2 (0,727, 0,452, 0,407).
Entre 0,5 y 2 la similitud del desplazamiento de A baja a 0,751.
En 2, |δθ| de B alcanza 1,132 a 0,517R y el de A culmina en R.
Compatible con dos familias distintas, sin determinar carácter dominante
ni convergencia del amortiguamiento.

### 15.3. Diagnóstico del empalme (etapa 1)

H15.10: en la matriz exterior verificada, los bloques cruzados
métrica–escalar tienen términos de primer orden al escalar θ₀ y θ₀'
juntos. Los bloques diagonales no cambian a ese orden. Examinar también
la proyección sobre las ondas radiativas antes de inferir una reflexión.
H15.11: si domina la truncación, las variaciones con el corte superarán
las diferencias entre rayos aun donde el rango numérico sea suficiente.
Si se pierde independencia, registrar por separado ese límite. Usar
los tres cortes medidos, completar 0,75, 1,25, 1,5, 2,5, 3, 4 y 5 y
vigilar cambios de rama mediante los perfiles, sin presuponer monotonía.

Control H15.10: al aplicar directamente el operador de onda a las filas
Z y r³T del sistema 4×4, los términos de orden cero deben anularse
y los de orden uno coincidir con la proyección por bloques. El control
debe detectar la supresión o el cambio de signo de cada fuente.

H15.12: la excursión de A hasta 12,856 kHz a d=1,5 y el retorno
a 11,187 a d=2 podrían corresponder a ceros distintos seleccionados
por la semilla. Control localizado: usar en 1,5 la semilla de 2 en
lugar de la de 1,25, con el mismo Müller y los mismos parámetros.

H15.10 confirmada en las variables de N6. En orden (H1,K,T,T') las
entradas (1,3),(1,4),(2,3),(2,4),(4,1),(4,2) son lineales, con
índices desde 1. Al proyectar sobre Z y u=r³T se anula la fuente en
∂_*u pero queda en la ecuación de Z el coeficiente asintótico
8π f_a² m_a² θ₀ multiplicando a u, además de correcciones subdominantes.
En la de u quedan términos en Z y ∂_*Z. Control exacto por derivación
de las cuatro columnas, vacío y orden uno, cuatro mutaciones rechazadas.
Esto no demuestra cuánto de la variación de las raíces explica el corte.

H15.11: sin meseta en los diez cortes d=0,5 a 5. En d=4→5 las
diferencias Re,Im son (+105,6,+137,0) Hz en A y (+178,0,+176,5) Hz
en B (+0,92 %,−4,61 % y +0,79 %,−5,48 % en Re y magnitud de Im).
Discrepancia máxima de los dos métodos de vacío al mismo corte 0,396 Hz.
La condición de las columnas normalizadas crece de 127 a 3,36·10⁵ y de
252 a 2,98·10⁶. Segundo valor singular de las filas normalizadas ≥0,118.
El error compartido de propagación no queda acotado por los dos rayos.
Los solapamientos escalares en 5 respecto a 1 son 0,997 y 0,981,
los de desplazamiento 0,729 y 0,181.

H15.12 confirmada en cuanto a multiplicidad: en 1,5 desde 1,25 sale
12,856436−3,970396i y desde 2 sale 11,089863−3,449304i kHz.
Ambos se reproducen con el método directo. No unir los puntos como
rama verificada ni asignar carácter. Sin cambios en D2 ni en las cachés.

### 15.4. Continuación compleja del equilibrio (etapa 2)

José aprueba estudiar el fondo sin resolver todavía las perturbaciones.
H15.13: continuar la estrategia de S1 (vacío no lineal hasta
Re(r)=R+5/m_a, S=θ'/θ de Schwarzschild integrado hacia dentro a
partir de 30 longitudes adicionales y transporte de ln θ) debe
reproducir la tabla sobre el eje real y mantener pequeño el salto
de pendiente al girar 35°, 40° y 45°. Comparar el salto con el
defecto registrado por S1 y controlar la masa y el lapso asintóticos.
H15.14: si se fija la rama decreciente desde el extremo lejano y se
ajusta allí la amplitud compleja al valor de θ en el punto de giro,
la solución no lineal debería cerrar también en θ', m y Φ sin
ajustarlos. Verificar la independencia del extremo y de la trayectoria.

H15.13 confirmada dentro de la precisión del fondo de S1 para ν_a=4 kHz.
A 0°, 35°, 40° y 45° desde R el salto |Δ(θ'/θ)|/m_a en x=5 es
(5,209, 5,340, 5,538, 5,574)·10⁻⁷. x=m_a Re(r−R). En x=15,
|θ| cae a 7,41·10⁻⁹–1,08·10⁻⁸, |m−M_total| < 8·10⁻¹⁵ km y
|Φ−ln(F_total)/2| < 10⁻¹⁴. Frente a la tabla S1 en 151 puntos reales
la diferencia relativa máxima de θ y θ' es 1,47 y 1,65·10⁻⁷.
A igual radio complejo, girando desde R a 35° o desde R+0,5/m_a
al ángulo que llega al mismo punto, la diferencia relativa de θ crece
de 1,15·10⁻¹¹ en x=2 a 1,28·10⁻⁷ en x=15. El empalme deja un
defecto y no constituye una continuación analítica exacta.

José aprueba el disparo no lineal hacia dentro de H15.14. Mantener
M_total y la normalización asintótica de Φ de S1, imponer en el extremo
la pendiente decreciente de Riccati y ajustar sólo un factor complejo de
la amplitud allí, con el perfil partido como estimación inicial. Comparar
extremos x=12 y 15 y dos orígenes para los mismos puntos complejos.

H15.14 confirmada en las pruebas del fondo exterior (17,3 s).
Integración no lineal desde x=15 con DOP853 y tolerancias de S1.
La secante compleja corrige la amplitud inicial en menos de 2,8·10⁻⁷
respecto a la estimación partida. Sólo se ajusta θ en el origen del
rayo. Al girar desde R a 0°, 35°, 40° y 45°, los errores relativos en
m, Φ y θ' allí son <6·10⁻¹⁵, <1,7·10⁻¹³ y <5,2·10⁻¹².
En los 151 puntos por rayo decrece |θ| y Re(1−β sin²(θ/2)) ≥ 0,725.
En el eje real el máximo desacuerdo con S1 en θ y θ' alcanza
2,58·10⁻⁷, comparable a la corrección del empalme lineal de S1.
Al mover el extremo de 15 a 12 (0° y 40°), las cuatro variables
cambian menos de 1,2·10⁻¹³ en términos relativos en el tramo común.
Al comparar las mismas intersecciones desde R y R+0,5/m_a, las
diferencias relativas en θ y θ' se mantienen por debajo de 1,16·10⁻¹¹
hasta x=15, frente a 1,28·10⁻⁷ en el esquema partido. En el segundo
origen el error relativo en θ' es 2,11·10⁻¹¹. Son controles internos
de la continuación, no validación de frecuencias ni de flujos.
Se propone usar el fondo no lineal en la etapa 3. No se ha iniciado.

### 15.5. Exterior acoplado en el plano complejo

José aprueba etapa 3 y comprobaciones. H15.15: el determinante de
tres columnas sin axión debe reproducir el control AKS para la rama
w. H15.16: a 4 kHz con condensado, las cinco columnas deben recuperar
los modos fluidos radiantes y dar ceros menos sensibles al giro y al
extremo que al corte de §15.3. Usar DOP853 y Müller, dos columnas
independientes con normalización de fase común a los componentes de
cada columna, sin alterar su dirección. Comprobar rango, residuos,
ángulos 35/40/45°, inicio 0/0,5/1 y extremos 12/15. Las semillas
A y B no identifican por sí solas modos físicos.

H15.17: las semillas de los dos w ordinarios podrían llevar a otros
ceros del sistema acoplado. Ensayar ambas sin asignar etiquetas.
Contrastar además p2 de N3 y comprobar por separado las dos filas
de onda en las raíces A y B imponiendo las otras cuatro condiciones.

H15.17: dos ceros distintos de A y B desde las semillas w ordinarias.
Aplicar también a ellos las variantes de H15.16, sin inferir su
naturaleza a partir de las semillas. El primer caso a 35° queda cerca
del límite de decaimiento del escalar. Vigilar el cambio con el extremo.

H15.15 confirmada: el nuevo empalme da Mω=0,4706070923−0,0561616796i
para el modelo 4, tabla 1 de gr-qc/9503014, coherente con ambas
componentes publicadas. BSk26 sin axión: 10,57901636−6,31577880i
y 19,36194457−7,97302341i kHz. El evaluador complejo del exterior
sobre dos puntos reales reproduce la matriz de referencia en esos puntos.

H15.16: p1 y p2 radiantes a 4 kHz recuperados con diferencias frente
a N3 (Hz, nueva menos N3) (−0,0000863,−0,0000491) y (+0,0002593,
+0,0002879) en Re e Im, relativas en módulo (1,20·10⁻⁸,1,88·10⁻⁴)
y (2,39·10⁻⁸,1,06·10⁻⁴). Sin ajustar las tolerancias. Las semillas
de Cowling llevan a A=10,12245749−3,84784929i y B=22,52932091−5,60154401i
kHz. Cambiando un parámetro cada vez (35 y 45 grados frente a 40,
extremo 12 frente a 15, giros desde 0,5 y 1 frente a la superficie,
factores 2i y −1/2), los rangos máximos menos mínimos Re,Im son
(16,3 y 13,9) y (43,1 y 10,7) µHz, relativos (1,61 y 3,62)·10⁻⁹
y (1,91 y 1,92)·10⁻⁹. Residuos relativos de empalme al omitir y
reconstruir H1 y T' a partir de las otras cuatro filas: (1,12·10⁻⁸,
8,62·10⁻¹⁰) y (3,55·10⁻⁸,2,20·10⁻¹⁰). No son controles independientes
del modelo asintótico. Dispersión interna, no estimación del error total.

H15.17 confirmada para ceros distintos, sin identificación modal.
C = 11,19598863−6,89737861i, D = 20,47872199−8,57160784i kHz.
Las seis variantes más el nominal dan intervalos Re e Im en µHz
(637,415) y (463,454), relativos (5,69 y 6,02)·10⁻⁸ y
(2,26 y 5,29)·10⁻⁸. En los 28 casos la condición de las columnas
exteriores normalizadas es ≤2,23 y el máximo residuo relativo de
las cinco filas con el vector singular mínimo es 1,38·10⁻⁸.
Los controles de fila omitida no son ese mismo residuo (T' llega
a 1,95·10⁻⁷ para C). Pendientes caracterización modal y errores
comunes a los contornos. N6 permanece inicial. Se añade strategy.html.

### 15.6. Espectro y carácter de los modos (4 kHz)

H15.18: A,B tienen una respuesta escalar grande respecto de la
métrica, C,D una respuesta menor. Examinar los perfiles complejos
ξ^r/R, δθ y K con los factores radiales, con una única normalización
por raíz. Vigilar la cancelación en la superficie con X(R)=0, dejando
fuera por turno H1 y T'. Los cocientes de amplitud no son energías.
H15.19: la separación aproximada en Re de los primeros candidatos
sugiere buscar otros a frecuencias superiores con el mismo Müller.
No implica equiespaciado, orden radial ni exhaustividad. Exigir
estabilidad de ambas componentes frente a cambios del contorno.

H15.20: José aprueba buscar dos candidatos adicionales por familia
y seguir los ceros al desacoplar los bloques de la matriz reducida.
Con el mismo equilibrio escalar multiplicar por η ambos bloques
cruzados (GR+fluido, escalar) del interior y del exterior y el aporte
de T₀ a X₀. Al llevar η de 1 a 0 pasando por 0,5, A,B deberían
anular el determinante escalar y C,D el de GR+fluido. Control
artificial dependiente de las variables, no límite físico sin axión.
Comparar por separado los valores singulares de los dos sectores.

H15.21: los primeros intentos desde 34,8−7i y 46,5−8i llegan a
39,01−7,36i y 47,34−8,08i. Si la separación cercana a 8 kHz se
mantiene, puede faltar una raíz alrededor de 30,7−6,6i, entre B y
39 kHz. Probar esa semilla antes de numerar y retener el caso más
alto como control exploratorio si aparece otro intermedio.

H15.22: si los nuevos ceros de GR+fluido son del tipo w, debe haber
análogos en BSk26 sin axión con perfiles métricos semejantes frente
a r/R, y amortiguamiento grande. Usar los dos w ya conocidos y buscar
dos adicionales como control, sin identificar modos sólo por Re ν.

**Resultado H15.18–22 (BSk26, 4 kHz, l=2).** H15.18 respaldada:
máx|δθ|/máx|K físico| = 58, 453, 662, 807, 944 para A,B,I,G,H
y 0,84–1,26 para C,D,E,F. Al omitir alternativamente H1 o T′
del empalme, la diferencia máxima en ξ^r/R, δθ y K respecto del
pico propio es 5,04×10⁻⁵. Fase acumulada desde 1 m hasta R en
vueltas: δθ 0,139/0,727/1,212/1,726/2,245 y K de los w
0,355/0,872/1,397/1,923. No equivale a contar nodos reales.

H15.19 y 21 respaldadas. Nuevas ν en kHz: I 30,68583−6,47765i
(en el hueco), G 39,00632−7,35646i, H 47,34278−8,07749i
(exploratoria), E 29,20728−9,65562i, F 37,80396−10,47723i.
Con (ángulo, desplazamiento en 1/m_a) = (40°,0), (35°,0),
(40°,0,5) y extremo 15, rangos máximos en Re e Im de las cinco
≤0,000226 y ≤0,000328 Hz (6,0×10⁻⁹ y 3,2×10⁻⁸ relativos).
Esto mide sensibilidad al contorno, no error total.

H15.20 respaldada: a η=0 el mínimo singular del sector asignado
es <7×10⁻¹³ y el otro >2×10⁻⁴ en los nueve casos. Cambio complejo
hasta η=0 inferior a 0,076 kHz. H15.22 respaldada: sin axión
w3 27,58401−9,00563i y w4 35,68598−9,78653i kHz. Módulo del
producto interno complejo normalizado de K en d(r/R) con cada
análogo ordinario >0,9999 para los cuatro w. Etiquetas tentativas
a0–a4 y w1–w4; tres valores de η no garantizan continuidad de rama,
ni la búsqueda dirigida demuestra exhaustividad o validación externa.

## 16. Paso 5: masa fija y relaciones universales del modo f (2026-12-15)

- **Pregunta (disparador b del plan de trabajo).** A masa gravitacional fija, ¿aleja el condensado de axiones el modo f (l = 2, RG completa) de las relaciones universales más que la dispersión entre EOS sin axiones?
- **Relaciones.** Andersson y Kokkotas (1998): $\nu_f$ frente a $\sqrt{M/R^3}$ y $1/\tau_f$ frente a $M^3/R^4$ (forma $\tau^{-1} = (M^3/R^4)\,[a + b\,M/R]$). Los coeficientes se ajustan aquí sobre las seis EOS CompOSE sin axión (BSk22, BSk24, BSk26, SLy4, DD2, APR); no se usan los coeficientes publicados.
- **Estrellas.**
  - Con axión: BSk26 analítica (la de la secuencia de S1, sin cortes) a M = 1,4 M☉, para los 12 ν_a de la secuencia (2,8–15 kHz). Disparo en $p_c$ con brentq, como `S1_star_background/benchmark.py`. Se fija la masa total (al final de la cola, incluida la energía del campo); se anota también la masa en R.
  - Sin axión: las seis estrellas CompOSE de 1,4 M☉ de §11 (raíces ya calculadas en `explore_compose/scan_noaxion.jsonl`) y la BSk26 analítica sin axión a 1,4 M☉ como control (debe caer dentro de la dispersión).
- **Método.** N3 en el eje real (Muller, integrador Numba), con δθ (dyn) y solo fondo (bg). Nada nuevo en lo numérico: el disparo en $p_c$ es el de la estrella LMI.
- **Hipótesis H16.1.** A 1,4 M☉, la desviación del modo f dyn respecto de los ajustes supera la dispersión entre EOS en algún intervalo de ν_a.
  - Razonamiento previo: el fondo solo actúa como una EOS más blanda y debería seguir la relación (bg dentro de la dispersión). El acoplamiento con δθ baja f un 9–10 % respecto de bg a $p_c$ fija (§12), lo que no es un efecto de EOS y podría sacar f de la relación.
  - Se refuta si la desviación dyn queda dentro de la dispersión para todos los ν_a.
- **Estrellas (2026-12-15).** `python -m S1_star_background.run --fixed-mass 1.4` (nuevo, opcional; `outputs_fixedmass/`, fuera de git; 71 s con 12 procesos). Masa total fijada a 1e-10 M☉.
  - Con condensado existen las estrellas de 1,4 M☉ de 3 a 15 kHz ($p_c$ = 94,6 a 80,4 MeV fm⁻³; R = 11,62 km a 3 kHz y 11,37–11,29 km de 4 a 15 kHz, frente a 11,75 km sin axión).
  - A 2,8 kHz no hay estrella de 1,4 M☉ con θ_c ≥ 0,3: al bajar $p_c$ el condensado desaparece (θ_c = 0,43 a $p_c$ = 90, M = 1,47) antes de que la masa llegue a 1,4.
  - La energía del campo en la cola es del 0,2–0,6 % de M (M en R = 1,3917–1,3975 M☉).
- **Modos f (2026-12-15).** `N3_modes_fullgr_axion/explore_fixedmass/fmode.py` (Numba, 21 s): las seis EOS CompOSE a 1,2, 1,4, 1,6 y 1,8 M☉ (24 estrellas) y las estrellas de S1 a 1,4 M☉. Todas las raíces convergen; las de 1,4 M☉ sin axión reproducen §11.
- **Ajustes sobre las 24 estrellas sin axión** (`analysis.py`, `relations.json`, `table.md`, `fmode_relations.png`):
  - $\nu_f$ = 0,3504 + 1,9369 $\sqrt{\bar M/\bar R^3}$ kHz; dispersión relativa rms 2,08 % (máx. 4,73 %; 1,74 % solo a 1,4 M☉).
  - $1/\tau_f$ = $(\bar M^3/\bar R^4)$(22,495 − 15,045 $\bar M/\bar R$) s⁻¹; dispersión rms 3,14 % (máx. 4,95 %; 1,34 % a 1,4 M☉). Los coeficientes de amortiguamiento quedan cerca de los de AK98 que recuerdo (22,85 y −14,65; sin verificar con el artículo).
  - Control: la BSk26 analítica sin axión cae a +0,66σ y +0,43σ, como la BSk26 de CompOSE.
- **Estrellas con axión a 1,4 M☉, f acoplado (δθ), desviación en unidades de σ (rms):**

  | ν_a (kHz) | R (km) | $\nu_f$ (kHz) | $\tau_f$ (ms) | Δν/σ | Δτ/σ |
  |---|---|---|---|---|---|
  | sin axión (BSk26) | 11,751 | 1,8968 | 199,3 | +0,66 | +0,43 |
  | 3 | 11,623 | 1,9557 | 179,6 | +1,51 | −1,92 |
  | 4 | 11,367 | 2,0714 | 145,2 | +3,03 | −6,20 |
  | 5 | 11,335 | 2,0684 | 144,9 | +2,78 | −6,08 |
  | 6 | 11,326 | 2,0528 | 148,3 | +2,35 | −5,41 |
  | 8 | 11,320 | 2,0219 | 156,2 | +1,56 | −3,97 |
  | 10 | 11,312 | 1,9987 | 162,8 | +0,94 | −2,74 |
  | 12 | 11,302 | 1,9815 | 167,9 | +0,47 | −1,76 |
  | 15 | 11,285 | 1,9632 | 173,6 | −0,07 | −0,61 |

  - Solo fondo (bg): +1,9σ a +10,4σ en $\nu_f$ y −2,9σ a −19,4σ en $\tau_f$ (ν_a = 3 a 15 kHz).
- **Resultado de H16.1: confirmada, con matices.**
  - Obtenemos que el amortiguamiento es la señal más clara: $\tau_f$ queda por debajo del ajuste más de 2σ (6,3 %) de 4 a 11 kHz, con un máximo de −6,2σ (−19 %) a 4 kHz, frente a un residuo máximo entre EOS del 5 %.
  - La frecuencia se sale menos: +2,3σ a +3,0σ entre 4 y 6 kHz (+4,9 a +6,3 %), del orden del residuo máximo entre EOS (4,7 %). Por encima de unos 8 kHz vuelve a la relación.
  - Con ν_f ≈ 2 kHz < ν_a el canal escalar está cerrado: el amortiguamiento es gravitacional, y el condensado lo aumenta.
  - Refutado el razonamiento previo: el fondo solo no se comporta como una EOS más (se sale aún más que el acoplado). El condensado aporta energía y gradientes del campo y una cola exterior, no solo una ε(p) distinta. δθ devuelve la mayor parte del desplazamiento.
  - Limitaciones: seis EOS nucleónicas (sin hiperones ni quarks: la dispersión real será mayor); una sola EOS con axión (BSk26 analítica); prueba de masa y radio conocidos, no un problema inverso con ν y τ observados; sin barrido en (m_a, f_a). Nada de esto está validado externamente con axión.
- **Familia w a igual masa (argumento, sin calcular modos w).** Con la forma de AK98 para w₁, $\nu_w \propto (1/\bar R)(20,92 - 9,14\,\bar M/\bar R)$ (coeficientes de memoria, sin verificar), el cambio de M y R a $p_c$ fija (4 kHz) da +6,0 %, como el +5,8 % medido: el desplazamiento de w se explica por M y R. A 1,4 M☉ la misma fórmula da +1,3 % a 4 kHz (+0,4 % a 3 kHz, +1,6 % a 15 kHz): el +5,8 % uniforme no sobreviviría a igual masa; quedaría en torno al 1–1,5 %.

## 17. Pasos 1 y 2 del plan de trabajo (2026-12-15)

José pide arrancar a la vez los pasos 1, 2 y 5 de `fullgr_local/workplan.html`. El paso 5 (masa fija y relaciones universales) va en otra sesión, que escribe su propia sección 16. Aquí van los pasos 1 y 2, sobre N6 (estado inicial). Hasta ahora no se ha ejecutado nada largo.

### 17.1. Paso 1: continuidad de rama y recuento de ceros (4 kHz)

- **H17.1.** Cada una de las nueve raíces (a0–a4, w1–w4) se une de forma continua a un único cero de un solo sector desacoplado al llevar η de 1 a 0.
  - Método: al menos 20 pasos adaptativos en η, con predicción por secante.
  - Fallo: un salto mayor que el paso, o un cambio de sector.
- **H17.2.** En Re ν = 8–50 kHz, −Im ν = 1–12 kHz no hay más ceros del problema acoplado que los nueve encontrados.
  - Método (nuevo): principio del argumento, es decir, el número de vueltas de det(M(ω)) alrededor de rectángulos que cubren la región. El paso de muestreo es adaptativo, con |Δarg| < π/4 entre puntos.
- **Condición previa encontrada al leer el código.** det(M) no es analítico en ω tal como está.
  - `run.outgoing` normaliza la columna saliente en un extremo s_end = longitud/Im(k e^{iφ}), que depende de |Im| y no es holomorfo. Esto cambia la escala de la columna por un factor no analítico. No afecta a los ceros de Müller, pero invalida el recuento.
  - Para el recuento se fijará s_end por rectángulo, con k de referencia en una esquina. Así la normalización es analítica y el ángulo del rayo es único en todo el rectángulo.
  - El resto ya es analítico:
    - las semillas interiores son polinomios en ω;
    - las tablas de Laurent dan A₋₁/ω² + A₀ + ω²A₁;
    - el factor e^{−iqx} que se quita es analítico;
    - √(ω² − m_a²) no cruza su corte en la región.
  - det no tiene polos en la región (solo ω = 0 y ±m_a, fuera de ella). Por tanto el número de vueltas es el número de ceros.
- **Control.** Un rectángulo alrededor de A solo (1 cero) y uno sin raíces conocidas (0 ceros), antes de cubrir la región.
- **Coste medido.** Un det tarda 1,3–2,2 s y la preparación del problema 1,6 s.
  - Estimado: unos 20 s por nivel de η y raíz, unos 60–75 min para las nueve.
  - Recuento: 150–400 evaluaciones por rectángulo (4–13 min), unos 60 min para la región.
  - Ambos por encima de 2 min: se piden a José antes de lanzarlos.

### 17.2. Paso 2: canal escalar cerrado

- **Motivo.** Por encima de ν_a ≈ 12 kHz, a0 queda por debajo del umbral (tabla III de Paper II). El exterior actual (`outgoing`, fase) exige un canal abierto y lejos del umbral.
- **H17.3 (prueba publicada).** Para un campo escalar masivo l = 2 sobre el fondo estático de la estrella sin axión, con canal cerrado (κ = √(μ² − ω²) real, rama decreciente), los estados ligados reproducen Baumann, Chia, Stout y ter Haar, JCAP 12 (2019) 006, ec. (2.28)–(2.29):
  - E/μ = 1 − α²/(2n²) − α⁴/(8n⁴) + f_nl α⁴/n³, con f_nl = −6/(2l+1) + 2/n y α = GMμ (ã = 0);
  - válida según los autores para α ≲ 0,2.
  - Se prueba n = 3, 4, 5 con α = 0,05 y 0,1. El residuo esperado es O(α⁶) (el término de espín se anula sin rotación). El interior entra a orden mucho más alto para l = 2.
  - Método: integración hacia dentro de la rama decreciente (estable), con arranque asintótico u ∝ e^{−κr} r^{Mμ²/κ}, empalmada con la solución regular interior; raíz real en ω.
  - Criterio: |E_num − E_fórmula|/(μα⁴) menor que unas pocas veces α², para dos valores de n.
- **H17.4 (corregida antes de ejecutar).** El canal cerrado es la otra rama de la misma onda: k = i√(m_a² − ω²), Im k > 0, en lugar de k = √(ω² − m_a²).
  - Implementación: `N6_modes_strongly_damped/closed.py`. Mismo ODE de vacío y mismo arranque asintótico; solo cambia la rama de k.
  - No hace falta la función de Whittaker. Al integrar hacia dentro, sobre el rayo, la solución buscada crece y la otra decae, así que el error del arranque se reduce en ≈ e^{−2·40}.
  - Comprobación de código: con la rama abierta, `closed.py` reproduce la raíz A.
  - Comprobación interna nueva: el modo f a 4 kHz (2,08 kHz) está bajo el umbral. N6 con la rama cerrada debe reproducir el modo f acoplado de N3 (`modes_axion.csv`, columnas cp), que usa otro exterior. Igual para p1 (7,19 kHz) con la rama abierta.
  - Predicción física: cuando a0 cae bajo el umbral (ν_a ≳ 11–12 kHz), solo puede amortiguarse por ondas gravitatorias, y su |Im ν| baja con fuerza.

**H17.3 confirmada** (`N6_modes_strongly_damped/bound_states.py`, 37 s).
- Configuración: escalar de prueba l = 2 sobre la estrella BSk26 sin axión (M = 2,268063 km, R = 11,7069 km). Canal cerrado integrando la rama decreciente hacia dentro; empalme en r = 2R.
- (E_num − E_fórmula)/(μα⁴):

  | α | n = 3 | n = 4 | n = 5 |
  |---|---|---|---|
  | 0,05 | −4,29e-5 | −2,35e-5 | −1,31e-5 |
  | 0,1 | −1,73e-4 | −9,47e-5 | −5,33e-5 |

- El cociente entre α = 0,1 y 0,05 es 4,03 (n = 3), 4,04 y 4,06: el residuo escala como α⁶, el siguiente orden esperado.
- Con empalme en 4R no cambia ninguna cifra (n = 3, α = 0,1).
- Primera comparación con un resultado publicado (Baumann et al. 2019, ec. 2.28–2.29) del canal escalar cerrado, en el límite de campo de prueba. No valida aún el problema acoplado (H17.4).
- Detalle: el Φ de la tabla de S1 no lleva el desplazamiento; hay que sumar `Phi_shift` (comprobado: continuidad en R a 3e-10).

**H17.4, primeras comprobaciones (4 kHz).**

| Comprobación | Resultado |
|---|---|
| Rama abierta, raíz A | ν = 10,1224574760 − 3,8478492859i (el valor de §15.6, a 1e-9) |
| Modo f, rama cerrada, frente a N3 cp 2,0837580291 − 0,0011292665i | 2,0837580285 − 0,0011292674i: ΔRe = 6e-10, ΔIm = 9e-10 kHz (relativa 8e-7) |
| p1, rama abierta, frente a N3 cp 7,1865255423 − 0,0002615411i | 7,1865254514 − 0,0002615901i: ΔRe = 9e-8, ΔIm = 5e-8 kHz (relativa 2e-4) |

- Dos exteriores independientes coinciden en modos débilmente amortiguados a ambos lados del umbral. Esto apoya la rama cerrada.
- Es un acuerdo interno, no una validación externa. La única prueba externa del canal cerrado sigue siendo H17.3, en el límite de campo de prueba.

**H17.2: recuento de ceros** (`N6_modes_strongly_damped/count.py`, 21 rectángulos; unas 16–37 evaluaciones de det por rectángulo).
- Normalización analítica: extremo lejano fijo por rectángulo. Muestreo adaptativo con |Δarg| < π/4.
- Controles: rectángulo alrededor de A, 1,000000; rectángulo sin raíces (13–17 × 3–5 kHz), 0,000000.
- Todos los números de vueltas salen enteros a 1e-6.
- Ceros por rectángulo:
  - 8–14 × 1–4: A.
  - 9–14 × 4–8: C.
  - 20–26 × 4–8: B.
  - 20–26 × 8–12: D.
  - 26–32 × 4–8: I.
  - 26–32 × 8–12: E.
  - 32–38 × 8–12: F.
  - 38–44 × 4–8: G.
  - 44–50 × 8–12: **dos**, H (Im = −8,08) y uno nuevo.
  - Los otros 11 rectángulos, cero.
- Nuevo cero (Müller desde la extrapolación de la serie w): **w5 = 46,3382370556 − 11,1478288017i kHz**, dominado por la amplitud métrica.
- **H17.2 refutada en su letra.** En la región hay 10 ceros, no 9: las búsquedas anteriores no habían visto w5. El cero que faltaba completa la serie w (espaciado ≈ 8,5 kHz, |Im| creciente); no aparece ninguna familia nueva.
- **Zona sin cubrir:** Re ν < 9 kHz con −Im ν 4–8, y Re ν < 13 kHz con −Im ν 8–12. Con estos rayos (ángulo ≤ 45°) la onda gravitatoria no decae ahí. Esa zona necesita otro contorno.

**H17.1: caminos en η** (`N6_modes_strongly_damped/eta_paths.py`, predicción por secante, paso adaptativo ≤ 0,2).
- Ningún salto: todos los pasos aceptados al primer intento.
- Hicieron falta 6–7 pasos por raíz, no los ≥ 20 previstos. El criterio adaptativo los consideró suficientes porque cada raíz cayó a menos de la mitad del desplazamiento predicho.

  | Raíz | Sector en η = 0 | ν(η = 0) (kHz) | σ_min del bloque propio / del otro |
  |---|---|---|---|
  | a0 | escalar | 10,0551 − 3,8642i | 4e-14 / 2e-2 |
  | a1 | escalar | 22,5382 − 5,6551i | 4e-13 / 3e-3 |
  | a2 | escalar | 30,7029 − 6,5352i | 2e-14 / 1e-3 |
  | a3 | escalar | 39,0377 − 7,4163i | 6e-15 / 5e-4 |
  | a4 | escalar | 47,3871 − 8,1391i | 4e-14 / 2e-4 |
  | w1 | GR+fluido | 11,2353 − 6,8571i | 3e-12 / 3e-2 |
  | w2 | GR+fluido | 20,5408 − 8,6113i | 2e-13 / 9e-3 |
  | w3 | GR+fluido | 29,2519 − 9,7129i | 1e-13 / 3e-3 |
  | w4 | GR+fluido | 37,8387 − 10,5394i | 5e-14 / 2e-3 |
  | w5 (nueva) | GR+fluido | 46,3675 − 11,2122i | 2e-14 / 9e-4 |

- **H17.1 confirmada** para las diez raíces (7 pasos para w4 y w5). La clasificación de §15.6 se mantiene: las a se unen al sector escalar y las w al de GR+fluido.
- Los desplazamientos entre η = 1 y 0 (≤ 0,07 kHz) coinciden con §15.6.

## 18. Paso 3: barrido en ν_a (2026-12-15)

José autoriza el paso 3 y todas las ejecuciones necesarias.

- **H18.1 (disparador a).** Al subir ν_a entre 10 y 15 kHz, Re ν(a0) cruza la banda de p2 (11,35–11,54 kHz según N3).
  - Si los dos modos interaccionan, debe haber un cruce evitado en el plano complejo: repulsión en Re ν, intercambio de carácter (cociente entre amplitudes escalar y métrica) o intercambio de Im ν.
  - Si |Im ν(a0)| sigue siendo de varios kHz en el cruce, los modos están lejos en el plano complejo. Entonces no habrá resonancia apreciable: p2 seguiría la tendencia de N3 sin perturbarse y el disparador (a) no se cumpliría.
- **Método.** `N6_modes_strongly_damped/sweep.py`: un modo por llamada, desde 4 kHz hacia arriba y hacia abajo por las estrellas de S1.
  - Semilla: extrapolación lineal en ν_a de las dos raíces anteriores.
  - Rama abierta o cerrada según Re ν respecto del umbral; las dos a menos de 0,3 kHz de él.
  - Ángulo del rayo: el primero de 40, 45, 35, 50, 30, 55… que mantiene decrecientes ambas ondas.
  - Modos: f, p1, p2 (contraste con N3), a0, a1, w1.
  - Clasificación por el cociente de amplitudes exteriores escalar/métrica. No hay control η = 0 en cada punto, porque `classify.Control` solo sirve para canal abierto.

**Corrección del método de ramas (antes de seguir).** Para un modo muy amortiguado, ω² − m_a² queda en el semiplano inferior cuando Re ω cruza m_a.
- Por tanto la rama abierta (saliente) continúa analíticamente bajo el umbral; la rama cerrada es otra hoja.
- La regla inicial (cerrada si Re ν < ν_a) perdió a0 a 10 kHz. Ahora cada modo sigue en la rama con que empieza (`--branch`).
- La rama cerrada es la natural para modos casi reales bajo el umbral: f a 4 kHz, y p2 a 12 kHz (N6 11,4885491947 − 1,0771e-6i frente a N3 11,4885492020 − 1,0770e-6i: ΔRe = 7e-9, ΔIm = 1e-10 kHz).

**Resultados del barrido** (estrellas de S1 más 4,25, 4,5, 4,75, 12,25, 12,5, 12,75, 13,5, 14 y 14,5 kHz en una carpeta de trabajo sin seguimiento; kHz).

| ν_a | a0 | a1 | w1 | p2 (N6) | p2: ΔRe, ΔIm frente a N3 |
|---|---|---|---|---|---|
| 2,8 | 9,9487 − 2,6697i | 18,9713 − 5,5231i | 10,7159 − 6,4487i | (9,95406 en N3; ver abajo) | |
| 3 | 10,1697 − 2,9101i | 19,6538 − 5,6716i | 10,9855 − 6,7090i | 10,1582474 − 0,0015440i | 3e-8, 9e-8 |
| 4 | 10,1225 − 3,8478i | 22,5293 − 5,6015i | 11,1960 − 6,8974i | 10,8481641 − 0,0027055i | 3e-7, 3e-7 |
| 5 | 9,3284 − 4,3355i | 25,5117 − 4,5938i | 11,0380 − 6,8172i | 11,0954095 − 0,0127236i | 3e-6, 2e-6 |
| 6 | 8,8257 − 4,0527i | 28,1796 − 3,5044i | 10,8997 − 6,7043i | 11,2091168 − 0,0099512i | 2e-6, 3e-6 |
| 7 | 8,8291 − 3,6124i | 30,7884 − 2,7721i | 10,8204 − 6,6175i | 11,2874292 − 0,0033322i | 3e-7, 2e-6 |
| 8 | 9,0840 − 3,2098i | 33,4984 − 2,3261i | 10,7661 − 6,5569i | 11,3498355 − 0,0001164i | 9e-8, 7e-9 |
| 10 | 9,9191 − 2,4989i | 39,2338 − 1,9175i | 10,6932 − 6,4780i | 11,4371107 − 0,0036215i | 5e-6, 1e-6 |
| 11 | 10,4254 − 2,1628i | 42,2113 − 1,8555i | 10,6675 − 6,4508i | 11,4645419 − 0,0046101i | 4e-6, 1e-5 |
| 12 | 10,9658 − 1,8340i | 45,2311 − 1,8566i | 10,6467 − 6,4290i | 11,4885492 − 0,0000011i (cerrada) | 7e-9, 1e-10 |
| 12,25 | 11,1033 − 1,7527i | | | | |
| 12,5 | 11,2408 − 1,6715i | | | | |
| 13 | perdido | 48,2745 − 1,9086i | 10,6296 − 6,4112i | | |
| 15 | perdido | 54,3702 − 2,1298i | 10,6041 − 6,3843i | | |

- **Paper II** (tabla III, Re ν de a0): 9,92 (2,8), 10,15 (3), 10,2 − 3,8i (4), 9,1 (5), 9,0 (6), 9,3 (8), 10,9 − 2,0i (12).
  - Aquí: 9,95, 10,17, 10,12 − 3,85i, 9,33, 8,83, 9,08, 10,97 − 1,83i.
  - Re ν coincide a 0,2–2,5 %; |Im ν| a 12 kHz, un 8 % menor.
  - Es comparación con nuestro propio trabajo anterior (otros métodos), no validación externa.
- **a0.** Baja de 10,1 a 8,8 kHz (4–7 kHz) y vuelve a subir. Desde 10 kHz queda bajo el umbral (Re ν < ν_a), siempre en la rama saliente, con |Im| decreciente (3,8 → 1,7 kHz). No se vuelve débilmente amortiguado.
- **a1.** Sube casi linealmente, unos 3 kHz por kHz de ν_a. La continuidad entre 4 y 5 kHz está comprobada con 4,25, 4,5 y 4,75 kHz (pasos de 0,76 kHz, siempre a < 0,06 kHz de la extrapolación).
- **w1.** Máximo desplazamiento a 4 kHz (+5,8 % frente a la estrella sin axión, 10,579 − 6,316i). Tiende al valor sin axión hacia 2,8 y 15 kHz.
  - El paso 5 (§16) encontró el máximo efecto sobre el modo f también a 4 kHz.
- **p2.** N6 reproduce N3 en las 10 estrellas donde se comparó, a ≤ 1e-5 kHz.
  - La amortiguación por emisión axiónica de p2 llega a −0,0127 kHz a 5 kHz y se anula al cerrarse el canal (12 kHz).
- **H18.1: disparador (a) no cumplido** hasta ν_a = 12,5 kHz para esta EOS (preliminar).
  - Re ν(a0) entra en la banda de p2 (11,1–11,24 frente a 11,49 kHz), pero a0 conserva |Im| ≈ 1,7 kHz: los modos pasan a ≈ 1,7 kHz en el plano complejo.
  - p2 sigue en N3 una tendencia suave entre 10 y 15 kHz (Re 11,437 → 11,543), sin ninguna perturbación.
- **Límite del método.** Bajo el umbral, arg k → −90° en la rama saliente, y el rayo necesita ángulos ≥ 75°.
  - Ahí el segundo valor singular cae (a0: 6e-3 → 1,4e-3 entre 12 y 12,5 kHz; w1: 1e-4 a 13 kHz, 4e-5 a 15 kHz) y Müller deja de converger con 80° (a0 a 12,75 kHz).
  - Los valores con ángulos ≥ 75° (a0 a 12–12,5 kHz, w1 a 13–15 kHz) son menos fiables.
  - Seguir a0 más allá exige otro contorno, que es un método nuevo y hay que discutirlo con José.
- **Clasificación.** El cociente de amplitudes exteriores depende de la normalización de las columnas, que cambia con el ángulo y con k. No sirve entre estrellas. Para clasificar hay que usar el cociente interior max|δθ|/max|K| (§15.6).
- **Raíz sin identificar.** El seguimiento de p2 hacia abajo saltó a otra raíz poco amortiguada y dominada por el escalar: 11,7386 − 0,00046i (3 kHz) y 11,5553 − 0,00029i (2,8 kHz), cuando p2 está en 10,15825 (3 kHz) y 9,95406 (2,8 kHz) en N3.
  - El criterio de salto (1 kHz) es demasiado laxo para modos poco amortiguados.
  - Esa raíz no está en las tablas de N3, que solo siguen f, p1 y p2. Pendiente de identificar.

**Estrellas intermedias en el repositorio (2026-12-16).** Las nueve estrellas de ν_a intermedio (4,25, 4,5, 4,75, 12,25, 12,5, 12,75, 13,5, 14 y 14,5 kHz) están ahora en `S1_star_background/outputs_intermediate/`, con seguimiento en git (8 MB).
- Se regeneraron con la orden de S1 que figura en el CONTRACT y coinciden con las copias de trabajo usadas en §18 a 1e-14 relativo.
- `sweep.py` las busca allí automáticamente.
- `outputs/` de S1 no cambia.

**Corrección (2026-12-16, nota de un coautor en el plan).** En la tabla de §18, la fila de 2,8 kHz daba para p2 el valor de N3 a 3 kHz. Los valores de N3 son 10,15825 kHz (3) y 9,95406 kHz (2,8). Corregido.

## 19. Paso 4: flujos de ondas gravitatorias y axiónico (2026-12-16)

José pide empezar el paso 4. El alcance sigue el plan revisado por un coautor:
- empezar por BSk26 sin axión y con condensado (ν_a = 4 kHz) a 1,4 M☉;
- después, p2 a 5 y 12 kHz en la secuencia de presión central fija;
- las razones entre canales para modos muy amortiguados quedan aplazadas.

- **H19.1.** Para modos débilmente amortiguados, la energía simpléctica de D3 cierra el balance también en la estrella con axión: 2|Im ω| E_s(<r) + F_s(r) − F_s(r0) = 0 a 1e-3, ahora incluyendo la cola del condensado fuera de R.
  - Prueba previa: el modo f de BSk26 sin axión a 1,4 M☉ debe cerrarlo a 1e-3, como LMI en §14.
- **H19.2.** En la zona de ondas, más allá del condensado, los sectores se desacoplan y F_s se separa en un flujo gravitatorio (campos métricos) y otro axiónico (δθ).
  - Para el modo f (canal escalar cerrado), el flujo axiónico debe tender a cero.
  - Para p2 a 5 kHz (canal abierto; N3 da −Im ν = 12,7 Hz frente a unos 0,2 Hz sin acoplamiento), el flujo axiónico debe dominar.
  - A 12 kHz (canal cerrado) debe volver a anularse.
- **Decisiones de método** (pequeñas; se señalan para José):
  1. d c_s²/dp de BSk26. **Cambiado antes de ejecutar:** se toma de la misma spline ln ε(ln p) de la tabla que da c_s² a las ecuaciones del modo, d c_s²/dp = c_s²(1 − e1 − e2/e1)/p con e1 = d ln ε/d ln p (exactamente 1/ε para p = κε²). Motivo: los ajustes publicados de BSk26 incumplen la primera ley en ~1e-3 (`star_table.mismatch`), y el balance es una identidad de las ecuaciones que se resuelven.
  2. Fuera del condensado, las ondas desacopladas de Zerilli y del campo escalar se integran hacia fuera sobre el eje real hasta unas 10 longitudes de onda. Con |Im ω| ≈ 1e-4 km⁻¹ el crecimiento e^{|Im ω| r} es despreciable.
  3. El control η = 0 exige escalar el acoplamiento también en L2 de D3, no solo en las ecuaciones. Se hará después, si el resto pasa.

**Resultados del paso 4** (`N5_mode_energy/flux.py`; unos 77 s por modo, casi todo preparación simbólica; salidas en `N5_mode_energy/outputs_flux/`).

| Modo | Estrella | ν (kHz) | τ | Balance: máx. desviación (dentro r ≥ 0,2R / fuera) | Flujo GW | Flujo axiónico |
|---|---|---|---|---|---|---|
| f | 1,4 M☉ sin axión | 1,8967938 − 0,00079837i | 199,3 ms | 3,1e-4 / 1,6e-4 | 1 | 0 |
| f | 1,4 M☉, ν_a = 4 | 2,0714265 − 0,00109575i | 145,2 ms | 6,6e-4 / 2,9e-4 | 1,0000 | < 1e-10 |
| p1 | p_c fija, sin axión | 6,5943506 − 3,2068e-5i | 4,96 s | 5,3e-4 / 4,6e-4 | 1 | 0 |
| p1 | p_c fija, ν_a = 4 | 7,1865255 − 2,61541e-4i | 0,609 s | 1,1e-3 / 6,5e-5 | 0,141 | 0,859 |
| p2 | p_c fija, sin axión | 9,8719457 − 2,09e-7i | 760 s | 8,1e-4 / 2,2e-4 | 1 | 0 |
| p2 | p_c fija, ν_a = 5 | 11,0954121 − 0,0127258i | 12,5 ms | 9,6e-4 / 4,4e-4 | 2,0e-4 | 0,9998 |
| p2 | p_c fija, ν_a = 12 | 11,4885492 − 1,077e-6i | 148 s | 7,5e-4 / 5,8e-4 | 1,000 | ~1e-4 (residuo) |

- Las fracciones son de F_s, en r_m (o en r_end para la estrella sin axión), donde θ0 ≲ 1e-5. Los términos cruzados axión-métrica tienden a cero con θ0.
- Las frecuencias coinciden con el paso 5 (τ_f 199,349 y 145,249 ms) y con N3 (p1 y p2, cp) a ≤ 1e-8 kHz.
- **H19.1 confirmada.** El balance simpléctico cierra a 1e-3 dentro de la estrella y a lo largo de toda la cola del condensado, en siete modos y cinco estrellas. Excepción: p1 a 4 kHz dentro, con 1,1e-3.
  - Detalle de método en la superficie: los campos del fluido terminan en R, y la parte fluida del término de superficie s(R−) no tiene continuación fuera.
  - Escrito tal cual, E_s salta en −s_fluido(R−): −9e-4 en f, −5e-3 en p1, −35 % en p2 sin axión, −12,5 % a 5 kHz, −1,3 % a 12 kHz.
  - En cambio F_s es continuo en R (salto ≤ 4e-5 relativo).
  - Con flujo continuo, el balance exige energía continua. Fuera se usa E_s(<R−) más lo que añade el exterior.
  - Es la misma capa superficial vista en LMI (§14.1); en los modos p pesa más porque el desplazamiento en la superficie es grande.
- **H19.2 confirmada.**
  - El modo f, con canal cerrado, emite solo ondas gravitatorias. Esto apoya la conclusión del paso 5: el acortamiento de τ_f a 1,4 M☉ es gravitatorio.
  - p2 a 5 kHz se amortigua casi por completo por emisión axiónica: L_ax/L_GW ≈ 5000.
  - A 12 kHz, con el canal cerrado, vuelve a ser gravitatorio. Aun así, |Im ν| = 1,08e-6 kHz, unas 5 veces el p2 sin axión.
- **Comprobación cruzada en p1 a 4 kHz.** La parte GW de la amortiguación, 0,141 × 2,615e-4 = 3,7e-5 kHz, es parecida a la amortiguación total del p1 sin axión (3,2e-5 kHz). El canal axiónico añade amortiguación sin cambiar mucho la gravitatoria.
- **Disparador (c), preliminar: no se cumple tal como está formulado.**
  - Los modos dominados por la emisión axiónica son p1 y p2 (7–11 kHz), por encima de la banda de los detectores terrestres.
  - El modo f, que sí está en banda, se amortigua solo por ondas gravitatorias.
- **Pendiente:**
  - control η = 0, que exige escalar el acoplamiento en L2 de D3;
  - los modos muy amortiguados, aplazados por el plan;
  - validación externa del reparto con axión: solo existe la de LMI, sin axión.

## 20. Revisión del plan tras el primer reparto de flujos (2026-12-16)

**H20.1.** A masa fija, parte importante de la reducción de τ_f podría explicarse por la dependencia en frecuencia de la radiación cuadrupolar. A amplitud de desplazamiento fija, si se mantienen los factores de estructura, L ∝ ν⁶ y E ∝ ν² sugieren τ ∝ ν⁻⁴. Comprobación aritmética de los cocientes tabulados en §16, frente a BSk26 ordinaria y frente a los ajustes a M y R propios. Si los productos (τ/τ_ref)(ν/ν_ref)⁴ están cerca de uno en 4–6 kHz, evitar interpretar los residuos como dos señales independientes. Es una estimación dimensional, sin cambiar métodos ni resolver modos.

**Resultado H20.1.** Compatible con los números de §16. Para ν_a = 4, 5 y 6 kHz, (τ/τ_ref)(ν/ν_ref)⁴ vale 1,036, 1,028 y 1,021 frente a la estrella ordinaria de la misma masa y 1,029, 1,013 y 1,005 frente a los dos ajustes propios. A 4 kHz la escala simple predice 140,2 ms frente a 145,25 ms. La aproximación no determina el mecanismo ni la dispersión de la combinación entre EOS. No se puede interpretar el 19,4 % como información adicional independiente de ν sin estudiar la covarianza. Comprobados los coeficientes originales de Andersson y Kokkotas (gr-qc/9711088, ec. 5, 8 y ajuste de w): 0,78 y 1,635, 22,85 y −14,65, 20,92 y −9,14. A 1,4 M☉ y R = 11,367 km, el ajuste original da 167,6 ms (residuo −13,3 %), distinto del recalibrado. Las dispersiones deben evaluarse para cada ajuste.

## 21. Información conjunta de frecuencia y amortiguamiento (propuesta, 2026-12-16; pendiente de acuerdo con José)

Primer punto de la hoja de ruta revisada. Solo datos existentes (`N3_modes_fullgr_axion/explore_fixedmass/fmode.jsonl`): 24 estrellas ordinarias (6 EOS × 1,2–1,8 M☉) y BSk26 analítica con condensado a 1,4 M☉, ν_a = 3–15 kHz. No se calculan modos nuevos; un guion exploratorio `joint.py` de segundos.

- **Relaciones**, cada una con su propia distribución de residuos ordinarios:
  - R1: ν_f(M, R) y R2: 1/τ_f(M, R), forma AK98, con dos calibraciones: la reajustada (§16) y la original (gr-qc/9711088).
  - J1: eficiencia escalada por la frecuencia, y = 1/(τ ω⁴ M R²) en unidades geométricas, ajustada como función de la compacidad M/R. Es la versión adimensional del diagnóstico Q de §20.
  - J2: residuo conjunto (Δν, Δτ) de R1 y R2, con la covarianza de los residuos ordinarios (distancia de Mahalanobis).
- **Validación cruzada:** dejar fuera una EOS entera (6 particiones). Como prueba de sensibilidad, dejar fuera la familia BSk (BSk22, 24, 26) a la vez. Las dispersiones que cuentan son las de las estrellas excluidas, no las del ajuste dentro de la muestra.
- **Tres escenarios de conocimiento:**
  - M y R conocidos: residuos de R1, R2, J1 y J2.
  - Solo M conocida: invertir R1 para obtener R a partir de ν, y predecir τ con R2. El residuo es el de τ condicionado a ν.
  - Ni M ni R: resolver R1 = ν y R2 = τ para (M, R). Se comprueba si la solución cae dentro de la región (M, R) de la malla ordinaria y cuánto se sesgan M y R.
  - Sin extrapolar: si la solución sale de la malla, se anota como tal y no se cita un sesgo.
- **H21.1.** Una vez condicionado a la frecuencia, el residuo de τ a 4 kHz baja a unos pocos por ciento (J1, y τ dado ν con M conocida), como sugiere Q ≈ 1,03 en §20. El amortiguamiento aporta información independiente solo si ese residuo supera la dispersión fuera de muestra de J1 en las estrellas ordinarias.
- **H21.2.** Si el amortiguamiento aporta información independiente, la inversión sin M ni R da un (M, R) desplazado respecto al verdadero más que la dispersión de la misma inversión en las estrellas ordinarias excluidas.
- **Criterio de lectura:** se comparan máximo y rms fuera de muestra, sin significación gaussiana; las estrellas ordinarias comparten EOS y están correlacionadas.

**José aprueba el análisis tal como está escrito (2026-12-16).** Ejecutado `explore_fixedmass/joint.py` (1,6 s); salidas `joint.json` y `joint.md`.

**Resultados (preliminares).** Dispersión fuera de muestra de las estrellas ordinarias, en %, rms / máx.:

| Esquema | Δν | Δτ | τ dado ν y M | J1 | M invertida | R invertido |
|---|---|---|---|---|---|---|
| Dejar fuera una EOS | 2,34 / 5,08 | 3,42 / 5,84 | 3,97 / 7,39 | 2,43 / 4,28 | 4,85 / 8,18 | 3,49 / 6,36 |
| Dejar fuera la familia BSk | 1,79 / 3,26 | 3,18 / 5,34 | 2,09 / 3,89 | 2,21 / 3,86 | 2,67 / 4,58 | 1,99 / 3,66 |
| AK98 original (las 24) | 10,1 / 13,5 | 9,4 / 14,5 | 25,0 / 45,6 | — | 41 / 67 | 28 / 42 |

- Correlación de (Δν, Δτ) fuera de muestra: −0,62. Distancia de Mahalanobis de las ordinarias excluidas: rms 1,39, máx. 2,31.

Estrellas con condensado (ajuste completo). Entre corchetes, el intervalo sobre las seis particiones:

| ν_a | Δτ | τ dado ν y M | J1 | Mahalanobis | (M, R) invertidos |
|---|---|---|---|---|---|
| 3 | −6,0 | +0,4 | +1,1 | 1,8 | 1,393; 11,315 |
| 4 | −19,4 | −9,0 [−9,1; −8,6] | +5,8 | 5,7 | sin solución |
| 5 | −19,1 | −9,4 | +7,5 | 5,6 | sin solución |
| 6 | −17,0 | −8,6 | +8,5 | 5,0 | sin solución |
| 7 | −14,6 | −7,6 | +9,1 | 4,4 | 1,686; 11,669 |
| 8 | −12,4 | −6,6 | +9,6 | 3,7 | 1,602; 11,538 |
| 10 | −8,6 | −4,9 | +10,4 | 2,6 | 1,526; 11,459 |
| 12 | −5,5 | −3,6 | +11,1 | 1,7 | 1,484; 11,434 |
| 15 | −1,9 | −2,2 | +11,9 | 0,7 | 1,447; 11,424 |

Lectura:
- **H21.1 refutada en su letra.** Condicionar a la frecuencia (R a partir de ν con M conocida) reduce el residuo de τ a 4 kHz de −19,4 % a −9,0 %, no a unos pocos por ciento.
  - Ese −9 % supera el máximo fuera de muestra al dejar fuera una EOS (7,4 %) por poco, y es 2,3 veces el rms. Al dejar fuera la familia BSk, el máximo es 3,9 %.
  - Por tanto el amortiguamiento aporta algo más allá de ν, pero bastante menos de lo que sugiere el residuo unidimensional.
- **Conjunto con M y R conocidos.** La distancia de Mahalanobis es 5,7 a 4 kHz, frente a un máximo de 2,3 en las ordinarias excluidas. Se mantiene por encima del máximo hasta 8 kHz.
- **H21.2.**
  - De 4 a 6 kHz las dos relaciones ajustadas no pueden dar a la vez ese ν y ese τ para ningún (M, R): τ es demasiado corto para su frecuencia. No se cita un sesgo: el resultado depende de la forma de las relaciones fuera de la malla.
  - De 7 a 15 kHz la inversión cae dentro de la malla. Sobreestima M en +20 % (7 kHz), +14 % (8), +9 % (10) y +3 % (15), frente a un máximo fuera de muestra de 8,2 %. R sube un 1–3 %.
  - Apoya un sesgo en M inferida de 7 a 10 kHz, con una sola EOS con condensado.
- **J1 no es concluyente.**
  - Las ordinarias con M y R parecidos se alinean a lo largo de τν⁴ ≈ constante (rms fuera de muestra 2,4 %).
  - Las estrellas con condensado se apartan entre +6 % y +12 %, creciendo con ν_a, incluso a 15 kHz, donde Δν y Δτ por separado están dentro de la dispersión.
  - En M = 1,4 M☉ y R ≈ 11,3 km solo APR representa a las ordinarias. El desacuerdo entre J1 y τ dado ν muestra que la conclusión depende de la combinación elegida y del muestreo de radios pequeños.
- **AK98 original:** sus residuos sobre nuestras 24 estrellas (10–25 %) son demasiado grandes para condicionar con ellos. Solo sirve como referencia histórica.
- **Siguiente, según la hoja de ruta:** ampliar los controles ordinarios con radios de 11–11,5 km a 1,4 M☉ (EOS más blandas) y añadir el piloto con condensado en DD2, SLy4 y APR. Sin eso, la información conjunta queda limitada por una sola EOS con condensado y una sola ordinaria a radio pequeño.

## 22. Mecanismo del amortiguamiento del modo f a masa fija (2026-12-16)

Segundo punto de la hoja de ruta: comparar luminosidad y energía con una normalización común en BSk26 ordinaria y con condensado a 1,4 M☉ (ν_a = 4, 6, 10, 15 kHz). José aprueba las tres ejecuciones de N5 a 6, 10 y 15 kHz.

- **Normalización común.** Desplazamiento radial en la superficie, ξ^r(R) = e^{−λ(R)} W(R)/R, con e^{−λ(R)} = (1 − 2M(R)/R)^{1/2}.
  - Se añade a la salida de `flux.py` un bloque `normalisation` con W(R), ξ^r(R), E_s(<R⁻) y F_s(r_m).
  - El resto de la salida y el balance no cambian.
  - El solapamiento cuadrupolar y la inercia del modo quedan para después: exigen definir δε a partir de X, que es otro paso.
- **H22.1.** Las tres estrellas nuevas cierran el balance a 1e-3. La fracción axiónica del flujo de f es despreciable (< 1e-8), como a 4 kHz.
- **H22.2.** A ξ^r(R) fijo, el τ_f más corto a 4 kHz se debe sobre todo a una L mayor, más que a una E menor. Por la escala cuadrupolar, L/|ξ|² ∝ ν⁶ y E/|ξ|² ∝ ν² (§20). Hacia 15 kHz ambas vuelven hacia la estrella ordinaria, siguiendo el residuo de τ_f.

**Resultados del §22 (preliminares).**
- Se regeneran las estrellas de masa fija a 4, 6, 10 y 15 kHz con S1 (39 s, sin seguimiento en git). La de 4 kHz coincide con la anterior a 7e-15 relativo.
- Se ejecuta `flux.py` en paralelo (unos 82 s cada uno) a 6, 10 y 15 kHz. Se repiten la ordinaria y la de 4 kHz para añadir el bloque de normalización:
  - la ordinaria es idéntica;
  - la de 4 kHz cambia ν en 5e-9 relativo y el balance en 1,2e-5, por la tolerancia de Müller desde otra semilla.
- Las frecuencias coinciden con `fmode.jsonl` a 1e-9 kHz.

| Estrella | ν (kHz) | τ (ms) | R (km) | E_s/ξ² rel. | L/ξ² rel. | (ν/ν0)⁶ | L/ξ² ÷ (ν/ν0)⁶ | E_s/ξ² ÷ (ν/ν0)² | Balance dentro / fuera |
|---|---|---|---|---|---|---|---|---|---|
| ordinaria | 1,8968 | 199,35 | 11,751 | 1 | 1 | 1 | 1 | 1 | 3,1e-4 / 1,6e-4 |
| 4 kHz | 2,0714 | 145,25 | 11,367 | 1,118 | 1,521 | 1,696 | 0,897 | 0,937 | 6,7e-4 / 3,1e-4 |
| 6 kHz | 2,0528 | 148,34 | 11,326 | 1,212 | 1,606 | 1,607 | 1,000 | 1,034 | 1,3e-3 / 1,9e-4 |
| 10 kHz | 1,9987 | 162,75 | 11,312 | 1,265 | 1,522 | 1,369 | 1,112 | 1,139 | 1,3e-3 / 1,1e-3 |
| 15 kHz | 1,9632 | 173,63 | 11,285 | 1,277 | 1,436 | 1,229 | 1,168 | 1,192 | 1,8e-3 / 9,7e-4 |

(ξ = ξ^r(R); L = F_s(r_m); "rel." frente a la ordinaria de la misma masa.)

- **H22.1.**
  - Confirmada para el flujo: la fracción axiónica de f es ~1e-11 a 6, 10 y 15 kHz.
  - Refutada para el balance a 1e-3. Fuera cierra salvo a 10 kHz (1,08e-3). Dentro, por encima de 0,2R, llega a 1,3–1,8e-3 en las tres estrellas nuevas, frente a 6,7e-4 a 4 kHz.
  - Se suma a la excepción de p1 (§19). La auditoría del término de superficie, y la localización radial de la desviación, deben explicarla antes de citar el balance como validación.
- **H22.2.** Confirmada a 4 kHz, refutada en su segunda parte.
  - A ξ^r(R) fijo, la estrella de 4 kHz radia un 52 % más que la ordinaria y almacena un 12 % más de energía. El τ más corto viene sobre todo de la luminosidad: E/L da 0,735, frente a 0,729 en τ.
  - L sigue aproximadamente la escala ν⁶ a 4–6 kHz (0,90–1,00). E crece menos que ν² a 4 kHz.
  - De 4 a 15 kHz, L apenas baja (−6 %) y queda un 44 % por encima de la ordinaria. La recuperación de τ (+20 %) viene sobre todo del aumento de E a ξ fijo (+14 %): no vuelven las dos hacia la ordinaria.
  - A 15 kHz, donde Δν y Δτ frente al ajuste están dentro de la dispersión, E/ξ² y L/ξ² difieren de la ordinaria de la misma masa en +28 % y +44 %. Es coherente con la señal de J1 (§21). Parte debe ser el cambio de radio (11,29 frente a 11,75 km): la normalización con ξ^r(R) no separa estructura y condensado.
  - Interpretación pendiente: hace falta la misma comparación en estrellas ordinarias de radio parecido (APR a 1,4 M☉) y el solapamiento cuadrupolar.

**Cambio de criterio (José, 2026-12-16).** El criterio del balance dentro de la estrella (r ≥ 0,2R) pasa de 1e-3 a 2e-3; de momento no es relevante.
- Con 2e-3 cumplen los diez casos de §19 y §22. El peor es f a 15 kHz, con 1,81e-3.
- Fuera se mantiene 1e-3. Ahí cumplen todos salvo f a 10 kHz (1,08e-3).
- **Ampliado (José, 2026-12-16):** fuera también pasa a 2e-3. Con ambos criterios en 2e-3 cumplen los diez casos; el peor fuera es f a 10 kHz, con 1,08e-3.

## 23. Presupuesto de error numérico (2026-12-16)

José pide ejecutar el presupuesto de error (punto 3 de la hoja de ruta). Se usa el exterior de N6 (`Channel`, rama abierta o cerrada según el modo) en doce raíces:
- f a 1,4 M☉: ordinaria, 4 y 15 kHz;
- a presión central fija: p1 a 4 kHz; p2 a 5, 11 y 12 kHz (12 con la rama cerrada); a0 a 4 y 12 kHz (12 con rayo de 75°); w1 a 4 kHz (45°) y a 15 kHz (80°); w5 a 4 kHz.

Variaciones, una a una sobre el nominal:
- V1 y V2: tolerancia de integración rtol 1e-10 → 1e-11 y 1e-12, en el interior, en la integración del exterior acoplado y en la onda de vacío lejana.
- V3: estrella de S1 regenerada con la tolerancia del fondo 1e-8 → 1e-11. Cambia a la vez la interpolación del fondo, los nodos de las tablas de Laurent y la continuación compleja del equilibrio.
- V4: extremo lejano x_end 15 → 12.

No es un método nuevo: solo cambian tolerancias y resoluciones del método existente.
- **H23.1.** Para los modos débilmente amortiguados y para a0, w1 y w5 a 4 kHz, los cambios en Re e Im quedan por debajo de 1e-6 relativo. No afectan a los residuos de §16 y §21 (del orden del 1 %) ni a las fracciones de flujo.
- **H23.2.** En los rayos empinados (a0 a 12 kHz, w1 a 15 kHz) los cambios son mucho mayores, por el condicionamiento (sv2 de 6e-3 y 4e-5). Pueden llegar a 1e-4 relativo o más.

**Resultados del §23 (preliminares).** `N6_modes_strongly_damped/budget.py`, 60 ejecuciones en 10 procesos, 6 min; tabla en `outputs_budget/budget.md`.
- Estrellas finas: S1 con rtol del fondo 1e-11, 25 s y 54 s. Usan la misma malla en ln p (7198 nodos); el fondo cambia hasta 6e-9.
- Por tanto, la densidad de nodos de las tablas de Laurent no se varía. Haría falta una opción nueva en S1.
- El informe de diagnóstico fallaba en la estrella ordinaria (matriz de 3 columnas). Se corrige y se repite solo esa raíz.

Cambio relativo máximo sobre las cuatro variaciones (Re / Im):

| Raíz | Nominal (kHz) | sv2 | máx. Re | máx. Im | Variación dominante |
|---|---|---|---|---|---|
| f 1,4 M☉ ordinaria | 1,896793812 − 0,000798372i | 0,98 | 9e-10 | 7,7e-7 | estrella fina |
| f 1,4 M☉, 4 kHz | 2,071426499 − 0,001095750i | 0,85 | 5e-9 | 1,4e-6 | tolerancias y estrella |
| f 1,4 M☉, 15 kHz | 1,963207354 − 0,000916656i | 0,11 | 2e-8 | 8,6e-6 | igual en todas: desviación del nominal |
| p1, 4 kHz | 7,186525454 − 0,000261590i | 0,36 | 9e-9 | 1,7e-5 | estrella fina |
| p2, 5 kHz | 11,095409468 − 0,012723637i | 0,51 | 2e-9 | 2,1e-7 | — |
| p2, 11 kHz | 11,464541883 − 0,004610133i | 0,44 | 4e-8 | 1,2e-6 | estrella fina |
| p2, 12 kHz (cerrada) | 11,488549185 − 0,000001077i | 0,41 | 3e-9 | 1,1e-4 | resolución de Müller (1e-11 × 11,5 kHz ≈ 1e-10 kHz) |
| a0, 4 kHz | 10,122457472 − 3,847849278i | 3,1e-2 | 2e-9 | 5e-9 | — |
| a0, 12 kHz (75°) | 10,965790016 − 1,834003845i | 6,3e-3 | 2,1e-6 | 3,6e-5 | tolerancias y extremo |
| w1, 4 kHz | 11,195988446 − 6,897378247i | 2,6e-2 | 1e-8 | 6e-8 | — |
| w1, 15 kHz (80°) | 10,604113380 − 6,384324885i | 3,7e-5 | 3e-8 | 1,5e-7 | — |
| w5, 4 kHz | 46,338237115 − 11,147828741i | 6,3e-4 | 1,6e-7 | 4,6e-7 | estrella fina |

- **H23.1 refutada en su letra, confirmada en lo que importa.**
  - Re cambia menos de 1e-6 relativo en todas las raíces salvo a0 a 12 kHz.
  - Im supera 1e-6 en los modos débilmente amortiguados: f a 4 kHz (1,4e-6) y a 15 kHz (8,6e-6), p1 a 4 kHz (1,7e-5), p2 a 11 kHz (1,2e-6) y p2 a 12 kHz. En p2 a 12 kHz, 1,1e-4 es el límite de resolución de Müller.
  - Propagación: τ_f cambia como mucho 1e-5 relativo, frente a residuos de §16 y §21 del 1–20 %. Las anchuras de p1 y p2 cambian ≤ 2e-5, sin efecto en las fracciones de flujo (0,859 / 0,141; 0,9998).
- **H23.2 refutada.**
  - Los rayos empinados no dan errores grandes. a0 a 12 kHz cambia 2e-6 en Re y 4e-5 en Im.
  - w1 a 15 kHz, con sv2 = 3,7e-5, cambia solo 1,5e-7: el mal condicionamiento de la matriz no se traduce en error de la raíz con estas variaciones.
- **Comparación entre métodos.** f a 4 kHz en N6 nominal frente a N5/N3: ΔRe = 9e-9 kHz y ΔIm = 6e-10 kHz (5e-7 relativo).
- **No cubierto:** la densidad de nodos de las tablas de Laurent y la forma asintótica en el extremo lejano (tensión escalar residual despreciada). Estas variaciones comparten interior, ecuaciones y fondo, así que acotan solo los errores numéricos, no los del modelo.

## 24. Piloto emparejado con otras EOS a masa fija (2026-12-16)

José pide empezar el piloto de la hoja de ruta.
- **Estrellas:** BSk26 tabulada (control frente a la analítica), DD2, SLy4 y APR, a M_total = 1,4 M☉ con ν_a = 4, 6 y 10 kHz.
- **Método existente, sin cambios:**
  - S1 `StarLogP` con la EOS de CompOSE (corteza externa SLy4, PCHIP, cortes con condiciones de salto, como en §10–12);
  - p_c por Brent sobre la masa total, con la energía de la cola, como `fixed_mass.py`;
  - modo f acoplado (δθ dinámico) con el integrador Numba de N3, como `fmode.py`.
- **Controles ordinarios:** las estrellas de 1,4 M☉ de `fmode.jsonl`.
- **Se anota:** M_total, M(R), R, θ_c, existencia del condensado (θ_c ≥ 0,3), radios de corte y decay_mismatch.
- **Comparación sin sesgo de muestra:** los residuos de cada EOS con condensado se miden frente a ajustes que excluyen esa EOS, con las métricas de §21 (Δν, Δτ, τ dado ν y M, Mahalanobis, inversión).
- **Fuera del piloto:** N5 en estas estrellas. Antes hay que comprobar los términos de superficie en los cortes internos.
- **H24.1.** La BSk26 tabulada con condensado reproduce la analítica a 1,4 M☉ dentro de unos 1e-3 en ν_f y τ_f, como en la estrella ordinaria (1,8980 frente a 1,8968 kHz; 199,11 frente a 199,35 ms).
- **H24.2.** El efecto no es propio de BSk26. A 4 kHz, DD2, SLy4 y APR con condensado dan residuos de τ_f del mismo signo y de magnitud parecida (−10 % a −25 %), y un residuo condicionado a ν de −5 % a −10 %. Si alguna EOS da un residuo condicionado compatible con cero, la señal de §21 depende de la EOS.

**Resultados del §24 (preliminares).** `explore_fixedmass/pilot.py`; salidas `pilot.jsonl` y `pilot.md`.
- Ejecución: BSk26 tabulada a 4 kHz sola (77 s); las otras 11 estrellas en paralelo, 2 min 41 s. La estimación de 1,5–2 min se quedó corta por la contención de CPU.
- Las doce estrellas tienen condensado (θ_c = 2,79–3,14) y M_total = 1,4 M☉ a 1e-8, con 10–17 iteraciones de Brent. Los cortes son los de §10–12.
- Residuos frente a ajustes que excluyen la propia EOS (para BSk26, toda la familia BSk):

| EOS | ν_a | R (km) | ν_f (kHz) | τ_f (ms) | Δν % | Δτ % | τ dado ν y M % | Mahalanobis | (M, R) invertidos |
|---|---|---|---|---|---|---|---|---|---|
| BSk26 tab. | 4 | 11,363 | 2,0734 | 144,90 | +5,7 | −19,0 | −9,5 | 5,6 | sin solución |
| BSk26 tab. | 6 | 11,322 | 2,0555 | 147,71 | +4,3 | −16,7 | −9,3 | 5,0 | sin solución |
| BSk26 tab. | 10 | 11,308 | 2,0030 | 161,47 | +1,5 | −8,6 | −5,8 | 2,7 | 1,546; 11,551 |
| DD2 | 4 | 12,733 | 1,7686 | 197,54 | +3,5 | −19,6 | −12,5 | 6,2 | 1,665; 13,102 |
| DD2 | 6 | 12,592 | 1,7821 | 190,46 | +2,9 | −19,9 | −14,1 | 6,4 | 1,724; 13,169 |
| DD2 | 10 | 12,524 | 1,7364 | 209,15 | −0,4 | −10,7 | −11,5 | 4,0 | 1,624; 13,200 |
| SLy4 | 4 | 11,276 | 2,1154 | 139,96 | +7,9 | −21,1 | −8,5 | 6,1 | sin solución |
| SLy4 | 6 | 11,243 | 2,0957 | 142,74 | +6,5 | −18,9 | −8,3 | 5,5 | sin solución |
| SLy4 | 10 | 11,235 | 2,0430 | 155,30 | +3,7 | −11,6 | −4,9 | 3,4 | 1,552; 11,285 |
| APR | 4 | 11,000 | 2,1741 | 133,18 | +7,6 | −20,1 | −8,5 | 5,8 | sin solución |
| APR | 6 | 10,969 | 2,1506 | 137,08 | +6,0 | −17,2 | −7,6 | 5,0 | sin solución |
| APR | 10 | 10,952 | 2,0992 | 149,23 | +3,3 | −9,5 | −3,7 | 2,8 | 1,528; 10,984 (fuera de la malla) |

- **H24.1 confirmada para ν, solo en parte para τ.**
  - BSk26 tabulada frente a analítica: ν difiere en +9,6e-4, +1,3e-3 y +2,2e-3 (4, 6, 10 kHz), y τ en −2,4e-3, −4,2e-3 y −7,9e-3, frente a 6e-4 y −1,2e-3 en la ordinaria.
  - La diferencia en τ crece con ν_a hasta el 0,8 % a 10 kHz. Es pequeña frente a los residuos (−8 % a −19 %) pero no es 1e-3; probablemente es la interpolación PCHIP de la EOS (§12). Sin comprobar.
- **H24.2 confirmada: el efecto no es propio de BSk26.**
  - A 4 kHz las cuatro EOS dan Δτ entre −19 % y −21 % frente a ajustes que las excluyen. El residuo condicionado a ν va de −8,5 % a −12,5 %, y Mahalanobis de 5,6 a 6,2, frente a un máximo ordinario de 2,3.
  - Frente a la estrella ordinaria de la misma EOS y masa, τ_f baja de forma muy uniforme: −27,2 % (BSk26), −28,1 % (DD2), −27,4 % (SLy4) y −25,7 % (APR). R baja entre un 3,0 % y un 3,5 %.
  - Con el condicionamiento a ν, DD2 destaca: −12,5 % a −14 %, y la inversión, dentro de la malla, sobreestima M en un 19–23 %.
  - En BSk26, SLy4 y APR a 4–6 kHz las dos relaciones no admiten solución, como en §21. APR a 10 kHz cae fuera de la malla (R < 11,14 km) y no se cita.
  - A 10 kHz el efecto disminuye en todas (Mahalanobis 2,5–4,0), como en BSk26.
- **Límites:**
  - una sola masa (1,4 M☉);
  - EOS nucleónicas, cuyos controles ordinarios son las mismas seis EOS de §16;
  - sin N5 en estas estrellas;
  - la malla ordinaria no cubre R < 11,14 km a 1,4 M☉.
- **Siguiente:** más controles ordinarios de radio pequeño o de materia exótica, y otras masas. Lo que importa es si alguna estrella ordinaria cae en la región de (ν, τ) de las estrellas con condensado.

**Decisión (José, 2026-12-16).** No se amplían los controles ordinarios: bastan las seis EOS que ya tenemos (BSk22, BSk24, BSk26, SLy4, DD2, APR). No se descargan tablas nuevas de CompOSE.
- Consecuencia para §21 y §24: la malla ordinaria a 1,4 M☉ no baja de R = 11,14 km. Las inversiones que salgan de ella (APR con condensado a 10 kHz) se anotan sin citar sesgo.

## 25. Piloto a otras masas (2026-12-16)

José pide ampliar el piloto de §24 a otras masas.
- **Configuración:** las mismas cuatro EOS (BSk26 tabulada, DD2, SLy4, APR) y ν_a = 4, 6, 10 kHz, a M_total = 1,2, 1,6 y 1,8 M☉. Es el rango de la malla ordinaria de §16; no se extrapola.
- **Método:** el de §24, sin cambios. Controles: las estrellas ordinarias de `fmode.jsonl` de la misma EOS y masa; residuos frente a ajustes que excluyen la propia EOS.
- **H25.1.** Hay condensado (θ_c ≥ 0,3) en todas las combinaciones, como en §24.
- **H25.2.** El acortamiento de τ_f frente a la ordinaria de la misma EOS y masa se mantiene en todas las masas, pero su tamaño cambia con la compacidad.
  - Con la misma ν_a, una estrella más masiva es más compacta y el condensado pesa relativamente menos en su estructura. Se espera que el efecto disminuya al aumentar M.
  - El residuo condicionado a ν, si es una propiedad del condensado, debe mantener el signo en todas las masas.

**Resultados del §25 (preliminares).** `pilot.py --masses 1.2,1.6,1.8`; 36 estrellas añadidas a `pilot.jsonl`, tabla completa en `pilot.md`.
- Ejecución: 33 estrellas en unos 30 min en 12 núcleos (la estimación de 8–10 min se quedó corta; cada estrella tardó 90–195 s con la CPU llena).
- **Búsqueda de p_c:** tres estrellas (APR, BSk26 y SLy4 a 1,8 M☉ y 10 kHz) no se acotaron al principio. La búsqueda solo subía p_c desde la estrella ordinaria, pero aquí el condensado *aumenta* M_total a p_c fijo (SLy4: 1,8115 M☉ al p_c ordinario). Se corrigió solo el sentido de la búsqueda (baja cuando la primera estrella ya pesa demasiado); el método no cambia. Repetidas en 80 s.
- **H25.1 confirmada:** las 48 estrellas tienen condensado (θ_c = 2,50–3,14) y M_total en la masa pedida a 1e-9.
- Resumen (rango sobre las cuatro EOS; τ/τ_ord frente a la ordinaria de la misma EOS y masa; Mahalanobis ordinario máximo 2,3):

| M (M☉) | ν_a | τ/τ_ord − 1 % | τ dado ν y M % | Mahalanobis |
|---|---|---|---|---|
| 1,2 | 4 | −27 a −31 | −5,7 a −12,2 | 6,8–7,3 |
| 1,2 | 6 | −29 a −36 | −6,3 a −15,4 | 6,6–8,2 |
| 1,2 | 10 | −22 a −29 | −2,7 a −13,2 | 4,0–5,6 |
| 1,4 | 4 | −26 a −28 | −8,5 a −12,5 | 5,6–6,2 |
| 1,4 | 6 | −24 a −31 | −7,6 a −14,1 | 5,0–6,4 |
| 1,4 | 10 | −17 a −24 | −3,7 a −11,5 | 2,7–4,0 |
| 1,6 | 4 | −22 a −26 | −12,2 a −13,4 | 5,1–5,6 |
| 1,6 | 6 | −19 a −26 | −10,9 a −13,6 | 4,3–5,3 |
| 1,6 | 10 | −13 a −19 | −7,1 a −10,6 | 2,5–3,2 |
| 1,8 | 4 | −18 a −24 | −14,8 a −22,0 | 5,5–7,4 |
| 1,8 | 6 | −15 a −22 | −14,2 a −19,2 | 5,0–6,6 |
| 1,8 | 10 | −10 a −15 | −10,9 a −14,9 | 3,4–5,4 |

- **H25.2 confirmada en parte:**
  - El acortamiento de τ_f frente a la ordinaria disminuye con la masa, como se esperaba (a 4 kHz, de −30 % a 1,2 M☉ a −19 % a 1,8 M☉), y con ν_a.
  - El residuo condicionado a ν y M es negativo en las 48 estrellas, pero **no** disminuye con la masa: crece de −3 a −15 % (1,2 M☉) a −11 a −22 % (1,8 M☉). Sin explicación por ahora; puede influir que a 1,6–1,8 M☉ los ajustes se acerquen al borde de la malla ordinaria.
  - Todas las estrellas con condensado quedan fuera de la envolvente ordinaria (Mahalanobis ≥ 2,5); las más próximas, a 10 kHz y 1,4–1,6 M☉.
  - La inversión de (ν, τ) no tiene solución, o cae fuera de la malla, en casi todas las estrellas por encima de 1,4 M☉ y en BSk26, SLy4 y APR a 1,2 M☉. No se cita sesgo de masa salvo en DD2 a 1,2–1,4 M☉ (+2 % a +23 %).
- **Almacenamiento de estrellas (José, 2026-12-16):**
  - `S1_star_background/outputs_fixedmass/` pasa a estar en git (4 MB): resultados de N5 y N6 ya commiteados dependen de él.
  - Las estrellas a rtol 1e-11 del presupuesto de errores (§23) pasan del scratchpad a `S1_star_background/outputs_rtol11/` (6,9 MB, en git); `budget.py` las lee por defecto.
  - Las estrellas de CompOSE no se guardan: `explore_fixedmass/compose_stars.json` (`catalogue.py`) guarda p_c de las 72 (24 ordinarias, 48 con condensado). `fmode.py` y `pilot.py` reconstruyen cada estrella en un solo disparo. Comprobado con BSk26 a 10 kHz y 1,2 M☉: p_c y la raíz f idénticos bit a bit, 5,8 s frente a 94 s.
  - `outputs_extra/` sigue fuera de git (18 MB, 2 min, solo lo usa N4).
  - Índice de todas las estrellas guardadas en el CONTRACT de S1.

## 26. Solapamiento con la muestra ordinaria y soporte de los ajustes (2026-12-16)

Primera tarea de la hoja de ruta revisada (workplan §3, punto 1). Solo análisis de datos ya calculados (`fmode.jsonl`, `pilot.jsonl`); sin estrellas ni modos nuevos.
- **Estrellas:** las 48 con condensado de §24–25 y las tres de BSk26 analítica a 1,4 M☉.
- **Ajustes:** para cada estrella, el que excluye su EOS (para BSk26, toda la familia BSk) y, como sensibilidad, el que excluye la familia BSk.
- **Soporte de un ajuste:** la envolvente convexa en (M, R) de sus estrellas de entrenamiento, no la malla entera.
- **Tres puntos marcados por separado** dentro o fuera de ese soporte:
  - el radio real (M, R) de la estrella;
  - el radio deducido de la frecuencia a masa conocida, (M, R_ν);
  - la inversión conjunta (M_inv, R_inv).
- **Cuánto déficit sobrevive:** el residuo de τ dado ν y M se compara con la distribución de las ordinarias excluidas, usando solo las estrellas cuyo (M, R_ν) cae dentro del soporte. El resultado se da por masa y por EOS.
- **H26.1.** El aumento del déficit condicionado a 1,6–1,8 M☉ (§25) se debe en buena parte a la extrapolación. Muchas de esas estrellas tienen (M, R_ν) fuera del soporte, porque el condensado sube ν y por tanto baja R_ν. Dentro del soporte el déficit sigue negativo, pero es menor y casi independiente de la masa.
- **H26.2.** Ninguna ordinaria excluida tiene un residuo de τ dado ν y M tan negativo como el de las estrellas con condensado dentro del soporte. Si alguna llega, hay solapamiento y el déficit no basta para distinguirlas.

**Resultados del §26 (preliminares).** `explore_fixedmass/overlap.py`, 1 s; salidas `overlap.json` y `overlap.md`. `joint.md` sale idéntico.
- **Soporte de los ajustes:**
  - En las ordinarias excluidas, solo 13 de 24 tienen (M, R_ν) dentro del soporte. Fuera quedan todas las de APR y DD2 y las de 1,2 M☉ de BSk22, BSk24 y SLy4.
  - El residuo de τ dado ν y M de las ordinarias va de −6,3 % a +7,4 %, y dentro del soporte de −5,7 % a +5,3 %.
  - En las ordinarias compactas fuera del soporte, el residuo deriva con la masa: APR pasa de +7,4 % (1,2 M☉) a −5,9 % (1,8 M☉), SLy4 de +5,3 % a −5,7 % y BSk26 de +4,5 % a −3,0 %.
- **Estrellas con condensado:**
  - Solo 14 de 48 tienen (M, R_ν) dentro del soporte de su ajuste: 10 de DD2 y 4 de BSk26. Con el ajuste de sensibilidad sin la familia BSk entran además APR y SLy4 a 1,8 M☉ y 10 kHz. El condensado sube ν, así que R_ν cae por debajo de los radios de entrenamiento en APR, SLy4 y BSk26 a masa baja.
  - Las 14 tienen un residuo condicionado (−7,1 % a −17,3 %) por debajo del mínimo ordinario dentro del soporte (−5,7 %).
- **H26.2 confirmada.** Ninguna ordinaria excluida llega al déficit de las estrellas con condensado dentro del soporte.
- **H26.1 refutada en su mecanismo; el fondo se confirma.**
  - El aumento con la masa no viene de que más estrellas queden fuera del soporte. Viene de la deriva del propio ajuste para EOS compactas, que también tienen sus ordinarias.
  - Restando a cada estrella con condensado el residuo de la ordinaria de su misma EOS y masa (el mismo ajuste), la diferencia es plana en masa: mediana −11,2 %, −12,0 %, −12,2 % y −12,1 % a 1,2, 1,4, 1,6 y 1,8 M☉, con rango total de −5,8 % a −16,3 %.
  - Esa diferencia es negativa en las 48 estrellas. Por ν_a: mediana −14,0 % (4 kHz), −13,4 % (6 kHz) y −9,4 % (10 kHz). Por EOS: APR y SLy4 −13,3 %, BSk26 −12,9 %, DD2 −8,9 %.
  - DD2, casi todo dentro del soporte, ya era plana sin restar nada (−10,6 % a −15,4 %).
- **Conclusión provisional:** la señal es un déficit de unos 9–14 % en τ_f dado ν y M, sin dependencia clara de la masa. El aumento hacia 1,8 M☉ de §25 es un artefacto de la forma de los ajustes. El déficit sigue sin ser una significancia de detección.
- **Pendiente (workplan §3, punto 1):** propagar las incertidumbres observacionales al solapamiento antes de decidir la carta. Hacen falta valores supuestos de σ_ν, σ_τ y σ_M; José debe fijarlos.

**§26b. Incertidumbres observacionales (José, 2026-12-16).** Valores supuestos por José: σ_ν = 1 %, σ_τ = 10 % y σ_M = 5 % (relativos, gaussianos, independientes).
- **Estadístico:** el residuo r de τ dado ν y M, con el ajuste que excluye la EOS de la estrella.
- **Error de r:** combina tres términos en cuadratura:
  - la medida de τ;
  - la propagación lineal de σ_ν y σ_M a través de τ_pred(ν, M), con derivadas numéricas sobre el propio ajuste;
  - la dispersión intrínseca de las ordinarias excluidas (rms de leave-one-EOS-out, 3,97 %).
- Se calcula z = r / σ_r con r en bruto y con la diferencia emparejada, y se comprueba con un Monte Carlo de 1e4 realizaciones por estrella. Se da también el número de estrellas independientes con el mismo z que haría falta para llegar a 3σ combinando, N = (3/z)².
- Solo es un análisis: no cambia ningún método numérico de los módulos.
- **H26.3.** Con estos errores, ninguna estrella sola se distingue: |z| < 2 en todas. σ_r queda en torno al 12–14 %, dominado por σ_τ y por la sensibilidad de τ_pred a ν (∂ln τ/∂ln ν del orden de −4). Para llegar a 3σ harían falta del orden de 5 a 15 estrellas.

**Resultados del §26b (preliminares).** `overlap.py`, sección «Observational uncertainties» de `overlap.md`; 1 s más.
- **Sensibilidades del ajuste a masa conocida** (48 estrellas de CompOSE):
  - ∂ln τ_pred/∂ln ν va de −2,7 a +0,04 (mediana −1,8), no −4 como suponía la H26.3: a M fija, R_ν compensa parte de la dependencia en ν.
  - ∂ln τ_pred/∂ln M va de −1,1 a +1,0 (mediana −0,5).
- **σ_r = 10,8–12,3 %** (mediana 11,4 %). En la varianza, σ_τ pesa un 77 % (mediana), la dispersión intrínseca un 12 %, M un 8 % y ν un 3 %.
- **z con r en bruto:** de −1,84 a −0,23 (mediana −0,98). Ninguna de las 51 estrellas llega a |z| = 2.
  - Las de z mayor son SLy4 y APR a 1,8 M☉ y 4 kHz (r ≈ −22 %, z = −1,8). Su r incluye la deriva del ajuste de §26.
  - El Monte Carlo, en ln(τ_obs/τ_pred), da z algo mayores, hasta −2,16 para esas dos estrellas: |z_mc − z| ≤ 0,31 por la no linealidad. P(r < 0) va de 0,60 a 0,99 (mediana 0,86).
  - Las 14 estrellas dentro del soporte: z de −1,57 a −0,64, mediana −1,12.
- **z con la diferencia emparejada**, cota optimista que supone la EOS conocida y no tiene término intrínseco: de −1,55 a −0,50, mediana −1,13.
- **Estrellas independientes para 3σ combinando**, N = (3/z)² con la mediana de cada ν_a:
  - en bruto, unas 8 a 4 y 6 kHz y unas 19 a 10 kHz;
  - con la diferencia emparejada, unas 5, 6 y 11.
- **H26.3 confirmada en lo esencial:** ninguna estrella sola se distingue con estos errores (|z| < 2 en el cálculo lineal) y harían falta del orden de 5–20 estrellas. Lo que domina es σ_τ, no la frecuencia.
- **Consecuencia para la carta (workplan §2b):** con σ_τ = 10 % el déficit no da una señal en una sola estrella. Aun con σ_τ = 3 %, una estrella con r = −12 % (mediana dentro del soporte) da z ≈ −2,0. Con σ_τ → 0 queda un suelo de σ_r ≈ 5 % (dispersión intrínseca, M y ν) y z ≈ −2,4. Una sola estrella no basta con estos supuestos; haría falta una población. Esto es una estimación de orden de magnitud con errores supuestos, no un modelo de detección.

## 27. Separar estructura y mecanismo de amortiguamiento: perfiles, inercia y solapamiento cuadrupolar (2026-12-16)

José aprueba los puntos A y B del punto 2 del workplan.

- **A. Perfiles radiales del balance.** `N5_mode_energy/flux.py` gana una salida opcional `--profile`, sin tocar la numérica.
  - Contenido: r, cociente de balance 2|Im ω|E_s(<r)/F_s(r), E_s(<r), F_s(r), ξ^r, ξ_h, ε, p y la energía simpléctica acumulada por familia de campos (fluido, métrica, axión y cruzados, cada una E_N,fam + d_r s_fam).
  - Se repiten los diez casos de `outputs_flux/`. Se comprueba antes que un caso reproduce los JSON guardados.
  - **H27.1.** La desviación interior de 1,3–1,8e-3 de las estrellas con condensado se concentra cerca de la superficie, en la corteza externa, donde el ln ε(ln p) tabulado y d c_s²/dp varían más deprisa; no es un error repartido.
- **B. Inercia y solapamiento cuadrupolar a normalización común.**
  - Premisa: son diagnósticos newtonianos en el gauge de Regge–Wheeler, no invariantes. Sirven para repartir el cambio de τ, no como magnitudes físicas exactas.
  - Desplazamientos (convención de D3, rY = (r/R)² P₂):
    - radial físico ξ_r = W (r/R)²/r;
    - tangencial ξ_h = −calV (r/R)²/r.
  - Definiciones, con densidad de energía ε y r coordenado:
    - Q_N = l ∫ ε r^{l+1} (ξ_r + (l+1) ξ_h) dr (forma newtoniana de ∫δρ r^{l+2} dr, integrada por partes);
    - I_N = ∫ ε r² (|ξ_r|² + l(l+1)|ξ_h|²) dr.
  - Normalización común: ξ^r(R) = e^{−λ(R)} W(R)/R, como en §22.
  - Factorización exacta: τ = 2E_s/L. Con las relaciones newtonianas E ≈ ½ω² I_N y L ∝ ω⁶ Q_N², queda τ ω⁴ ∝ (E_s/(ω² I_N)) · I_N / (Q_N² · L/(ω⁶ Q_N²)). Se separa así el cambio de τ en:
    - inercia (I_N);
    - solapamiento (Q_N);
    - frecuencia (ω⁴);
    - dos factores de corrección: E_s/(½ω² I_N), que es relatividad y campo, y L/(ω⁶ Q_N²), que es acoplamiento al exterior.
  - **H27.2.** El acortamiento de τ a 4 kHz (−27 % a 1,4 M☉) viene sobre todo del solapamiento: Q_N/ξ(R) sube porque el condensado concentra la masa y el modo es más compacto. La inercia I_N/ξ(R)² cambia menos. Los dos factores de corrección se mantienen a ±5 % de la estrella ordinaria; si no, el mecanismo no es estructural en sentido newtoniano.

**Resultados del §27 (preliminares).** `flux.py --profile` en los diez casos (2 min 23 s en 10 procesos) a `N5_mode_energy/outputs_structure/`, con perfiles en `profiles/*.npz` (6,8 MB en total). Análisis con `python -m N5_mode_energy.structure`, que escribe `structure.md`.
- **Comprobación previa:** `f_m14_nua4` reproduce el JSON guardado: ν a 5e-9 relativo y balance a 1e-5. Es la tolerancia de Müller al partir de otra semilla, ya vista en §22. Los JSON de `outputs_flux/` no se tocan.
- **A. Dónde está el residuo del balance.**
  - En los diez casos el máximo cae en r/R = 0,92–0,97, a p ≈ 0,3–0,4 MeV fm⁻³ (p/p_c ≈ 0,004–0,005). Es la zona de la transición corteza–núcleo del ajuste analítico de BSk26, donde ln ε(ln p) cambia de pendiente deprisa.
  - Valores del máximo: 3,2e-4 en el f ordinario y de 6,7e-4 a 1,8e-3 con condensado.
  - En r < 0,9 R el residuo es mucho menor: ≤ 7e-7 en las ordinarias y ≤ 4,4e-4 con condensado. Por encima del pico vuelve a bajar hacia R.
  - **H27.1 confirmada en parte.** El residuo está localizado, no repartido, pero en la transición corteza–núcleo y no en la corteza externa.
  - Con condensado también hay un fondo interior de 1e-4 a 4e-4 que la ordinaria no tiene. No se investiga ahora.
- **B. Modo f a 1,4 M☉, a ξ^r(R) fijo, frente a la ordinaria.**
  - Descomposición exacta: d ln τ = d ln I_N − 2 d ln|Q_N| − 4 d ln ω + d ln c_E − d ln c_L + d ln c_ext − d ln b. La suma cierra a 5e-16.

| ν_a | d ln τ | inercia I_N | solapamiento −2 d ln Q_N | frecuencia −4 d ln ω | c_E | −c_L | c_E − c_L | c_ext |
|---|---|---|---|---|---|---|---|---|
| 4 | −0,317 | +0,045 | +0,014 | −0,352 | −0,110 | +0,095 | −0,015 | −0,009 |
| 6 | −0,296 | +0,157 | −0,112 | −0,316 | −0,124 | +0,113 | −0,011 | −0,013 |
| 10 | −0,203 | +0,263 | −0,238 | −0,209 | −0,132 | +0,132 | −0,001 | −0,019 |
| 15 | −0,138 | +0,319 | −0,305 | −0,138 | −0,143 | +0,150 | +0,007 | −0,022 |

- **H27.2 refutada.**
  - El cambio de τ a masa fija lo explica casi entero el escalado en frecuencia, ω⁻⁴. Inercia y solapamiento suben juntos con ν_a (I_N hasta +38 %, |Q_N| hasta +16 %) y se cancelan casi del todo: +0,059, +0,045, +0,025 y +0,014 en d ln τ.
  - Los dos factores de corrección no se quedan en ±5 %: c_E baja un 10–14 % y c_L un 9–14 %. Pero se mueven juntos, y c_E/c_L se queda entre 0,985 y 1,007.
  - La energía simpléctica fuera de R es negativa (el campo cercano de la métrica, −5 % en la ordinaria y −6 a −7 % con condensado). Aporta de −0,9 a −2,2 % a τ.
- **Lectura provisional.**
  - A masa fija y ξ(R) fijo no hay un mecanismo de amortiguamiento nuevo apreciable: τ ω⁴ cambia solo +3,6 % (4 kHz) a +0,5 % (15 kHz). El canal escalar no pesa (§22).
  - El déficit de §21–26 frente a las relaciones ordinarias viene de que el condensado sube ν sin el cambio de estructura que las ordinarias asocian a esa ν. Es un efecto de estructura, no de un canal de radiación nuevo.
  - La energía con condensado incluye partes de axión (+6 a +29 % de E_s) y de axión-fluido (−12 a −58 %), que se cancelan en buena parte.
- **Siguiente en el punto 2:** D (derivación independiente del término de superficie y control a η = 0) y luego C (APR ordinaria de radio parecido, con términos de unión en los cortes).

## 28. D: término de superficie derivado de forma independiente y control η = 0 (2026-12-16)

José pide empezar el punto D del punto 2 del workplan. Dos partes; la segunda se plantea cuando acabe la primera.

**D1. La energía simpléctica sin término de superficie.**
- **Premisa:**
  - Para un L2 de primer orden en (X, X_t, X_r) hay una densidad simpléctica directa e_s = ½ Σ_X (X_t π_X − X ∂_t π_X), con π_X = ∂L2/∂X_t, y un flujo f_s = ½ Σ_X (X_t Π^r_X − X ∂_t Π^r_X), con Π^r_X = ∂L2/∂X_r.
  - Cumplen ∂_t e_s + ∂_r f_s = 0 sobre soluciones sin usar s(r).
  - e_s no cambia si se añade a L2 una derivada total ∂_r B(X, X), porque π no cambia, ni ∂_t C(X, X): con C simétrica la variación es ½ X_t C X − ½ X C X_t = 0. Esa ambigüedad sí cambia la densidad de Noether y s. Se comprobará en SymPy con coeficientes genéricos.
- **Plan:** construir e_s y f_s directamente desde el artefacto L2 de D3 (`second_order_lagrangian`), sin usar los artefactos E, F ni s, e integrarlos con los perfiles de N5 a través de R. Casos f a 1,4 M☉ con ν_a = 4 kHz, y p2 ordinario (salto de −35 % en §19). No cambia ningún método numérico.
- **H28.1.** Dentro de la estrella ∫ e_s dr coincide con E_N(<r) + s(r) − s(r0) a la precisión del balance. A través de R es continua y coincide con la elección de N5: E_s(<R⁻) más lo que añade el exterior.
  - Es decir, el salto −s_fluido(R⁻) es la delta de ∂_r s en la superficie truncada, no energía física.
  - f_s coincide con F_s y es continuo en R.
  - El balance directo 2|Im ω| ∫e_s / f_s cierra como el de N5.

**Resultados de D1 (preliminares).** `N5_mode_energy/symplectic_direct.py`; salidas `outputs_structure/direct_<caso>.json`. 83 s por modo, dos en paralelo en 84 s.
- **Comprobación simbólica** (`--symbolic`, 2 s): con un L2 genérico de dos campos, añadir ∂_r B(X, X) + ∂_t C(X, X) deja e_s exactamente igual (diferencia 0). La densidad de Noether, de control, sí cambia.
- **Construcción:** desde el artefacto L2 de D3 salen 40 monomios de e_s y 56 de f_s. No usa los artefactos E, F ni s.

| magnitud | f, 1,4 M☉, 4 kHz | p2 ordinario |
|---|---|---|
| f_s directo frente a F_s de N5 (dentro / fuera) | 2e-13 / 4e-14 | 1e-11 / 1e-14 |
| salto de f_s en R | −5e-8 | 9e-12 |
| ∫e_s frente a E_s de N5 dentro (r ≥ 0,2R), máx. | 6,7e-4 | 7,9e-4 |
| ∫e_s frente a E_s de N5 continuo fuera, máx. | 2,8e-4 | 1,9e-4 |
| ∫e_s frente a E_s de N5 tal cual en R⁺ | +1,1e-3 | +54 % |
| salto de N5 en R (−s_fluido(R⁻)) | −8,6e-4 | −35 % |
| balance directo, máx. desviación dentro / fuera | 1,4e-6 / 1,4e-7 | 3,1e-5 / 1,7e-5 |
| balance de N5 (§19, §27) dentro / fuera | 6,7e-4 / 2,8e-4 | 8,0e-4 / 2,1e-4 |

- **H28.1 confirmada.**
  - La integral de la densidad simpléctica directa, que no tiene término de superficie, es continua en R y coincide con la elección de N5 (E_s continua) a la precisión de N5. No coincide con E_s tal cual, que salta un 35 % en p2.
  - Así, el salto −s_fluido(R⁻) es la delta de ∂_r s en la superficie truncada, no energía. La continuidad que se impuso en §19 queda justificada desde la acción.
  - f_s es F_s de N5 a redondeo y es continuo en R.
- **Resultado adicional, no previsto.** El balance directo cierra a 1e-6 (f) y 3e-5 (p2), entre 25 y 500 veces mejor que N5.
  - Por tanto, el residuo de N5 de 3e-4 a 1,8e-3, con pico en la transición corteza–núcleo (§27 A), no es físico. Es error de cuadratura de la vía Noether + s: la integral acumulada de la densidad de Noether, unas 20 veces mayor que E_s y de signo contrario, se cancela con s(r), y la cancelación pierde precisión donde la estructura cambia deprisa.
  - La diferencia E_s(N5) − ∫e_s (≤ 8e-4) tiene el tamaño de ese residuo.
- **Propuesta para José (cambio de método en N5, pendiente de aprobación):**
  - que `flux.py` calcule E_s como ∫e_s directo y F_s como f_s directo;
  - que el criterio de balance vuelva a 1e-3 o más estricto;
  - repetir los diez casos (unos 2,5 min en 10 procesos).
  - Los cocientes de energía y flujo de §22 y §27 cambiarían como mucho en ~8e-4.
- **D2 (control η = 0) pendiente:** escalar con η los términos cruzados axión–(fluido, métrica) de L2. Hay que comprobar que las ecuaciones de Euler–Lagrange de L2(η) reproducen el escalado por bloques de §15 y que a η = 0 las energías de los dos sectores se conservan por separado.

**Cambio de método en N5 (José, 2026-12-16).** `flux.py` usa ya la densidad y el flujo simplécticos directos de D1. La vía Noether + s queda solo como diagnóstico (`balance_noether_route`) y el criterio de balance vuelve a 1e-3.
- Se repitieron los diez casos con `--profile` (2 min 21 s en 10 procesos). Los JSON de `outputs_flux/` son esas mismas ejecuciones sin el bloque `structure`.
- **Balance directo** (máx. desviación dentro, r ≥ 0,2R / fuera):
  - modos ordinarios: f 1,2e-9 / 9,7e-10, p1 1,0e-6 / 2,6e-7 y p2 3,1e-5 / 1,7e-5;
  - modos f con condensado: 1,4e-6 a 5,5e-6 / 1,4e-7 a 3,0e-6;
  - modos p con condensado: p1 a 4 kHz 8,8e-4 / 3,3e-4, p2 a 5 kHz 6,0e-4 / 7,4e-5 y p2 a 12 kHz 3,9e-4 / 1,3e-4.
- Todos cumplen 1e-3.
- **Queda un residuo en los modos p con condensado** que la vía directa no elimina: también tiene el pico en r/R ≈ 0,94. Su causa está abierta. Candidatos: la transición corteza–núcleo del ajuste junto con el acoplamiento al axión, o la parte escalar del modo.
- **Cambios en las magnitudes publicadas:**
  - ν: ≤ 7e-9 relativo (semilla).
  - E_s/ξ²: ≤ 1,0e-3. Los cocientes E/E₀ de §22 pasan, por ejemplo, de 1,265 a 1,266 a 10 kHz.
  - F_s/ξ²: ≤ 1e-4.
  - Fracciones de flujo en r_m: iguales a 1e-6.
  - Descomposición de §27 B: c_E cambia ≤ 1e-3 y el factor de balance pasa a 0. Las conclusiones no cambian.
- **Pendiente fuera del repositorio:** el borrador de Overleaf cita el criterio de 2e-3 y las discrepancias de 1,8e-3 (`checks.tex`, apéndice de flujos). Habría que actualizarlo con la vía directa.

**D2. Control η = 0 desde la acción (premisa e hipótesis, 2026-12-16).**
- **El control de §15–17** (`N6 classify.scaled`) multiplica por η los bloques cruzados de la matriz reducida y' = A y, con y = (H1, K, W, X, δθ, δθ'), en el interior y el exterior, más el aporte de δθ₀ a X₀. Los bloques diagonales se dejan como a η = 1.
- **Control variacional:**
  - L2(η) multiplica por η los monomios de L2 que mezclan el axión con la métrica o el fluido (familias axión-métrica y axión-fluido).
  - Sus ecuaciones de Euler–Lagrange son lineales en η.
  - A η = 0 se separan en dos sectores: GR + fluido con δθ = 0, y Klein–Gordon puro para δθ sobre el fondo con el condensado, con todas las perturbaciones de métrica y fluido nulas.
  - Cada sector conserva su propia energía simpléctica.
- **Diferencia esperada.** La reducción elimina H0 y V algebraicamente, y la ecuación de H0 contiene δθ. Por eso, a η = 1, el bloque escalar-escalar de A incluye el δθ que entra por H0(δθ) y V(δθ) (y por X, que contiene δθ).
  - Así, el sector escalar a η = 0 de §15 no es el KG puro. El sector GR + fluido sí coincide: poner δθ = 0 en la acción y variar el resto da las ecuaciones GR con δθ = 0.
- **Prueba:**
  1. Con L2(η), comprobar en SymPy que las ecuaciones a η = 0 no tienen términos cruzados.
  2. Obtener el operador KG puro, δθ'' = α δθ' + β δθ, de los monomios de la familia axión de L2.
  3. Compararlo radio a radio con el bloque escalar de A (filas δθ, δθ'), en la estrella de 4 kHz a ω = 2π · 10 kHz.
- **H28.2.** El bloque escalar de A difiere del KG puro por el aporte de H0(δθ) y V(δθ), con diferencias relativas apreciables (≳ 1e-2) dentro del condensado y nulas fuera de él.
  - En ese caso, la clasificación de §15–17 sigue valiendo como etiqueta de sector, pero los ceros a η = 0 de la tabla de §17 no son modos del campo escalar desacoplado.
  - Si la diferencia es despreciable, los dos controles coinciden.
- No cambia ningún método. Se usan los artefactos de D2 y D3 y las tablas de N5.

**Resultados de D2 (preliminares).** `N5_mode_energy/eta_control.py`, 57 s; salida `outputs_structure/eta_control.json`. Estrella de 1,4 M☉ con ν_a = 4 kHz, ω real a 10 kHz, 60 radios dentro y 40 en la cola.
- **Sectores de L2(η):**
  - De los 81 monomios de L2, 14 mezclan el axión con la métrica o el fluido y llevan η. Cinco son solo del axión (field: T_t², T_r², T_r T, T²; fluid: T²).
  - A η = 0 no queda ningún monomio mixto: las ecuaciones de Euler–Lagrange se separan en GR + fluido con δθ = 0 y KG puro, cada sector con su propia energía simpléctica.
- **KG puro frente al bloque escalar de la matriz reducida de N6:**
  - La fila δθ coincide exactamente (A_TT = 0 y A_TP = 1 a 1e-15).
  - En la fila δθ'' = α δθ' + β δθ:
    - **Dentro de la estrella:** max |Δα|/max |α| = 9,7e-5 y max |Δβ|/max |β| = 6,0e-3, con el pico en r ≈ 8,6 km.
    - Cerca del centro, donde θ0' → 0, coinciden a 1e-8, lo que valida la derivación del KG.
    - La diferencia relativa local de β llega al 12 % solo donde β cruza cero (r ≈ 6,4 km).
    - **En la cola:** ≤ 9,5e-4 justo fuera de R, cayendo como θ0 (≤ 1e-11 a 100 km).
  - Escala: |Δβ| ≤ 9e-4 km⁻², frente a |β| de hasta 0,15 km⁻² (curvatura del potencial) y ω² ≈ 4e-8 km⁻². La diferencia es pequeña frente al término dominante del operador, pero no frente a ω².
- **H28.2 refutada en cuanto al tamaño; la estructura se confirma.**
  - El sector escalar a η = 0 de §15–17 no es exactamente el KG desacoplado: lleva el δθ que entra por H0(δθ) y V(δθ), proporcional al gradiente del fondo θ0'.
  - La diferencia es del orden de 1e-3 a 6e-3 del operador, no ≳ 1e-2 como suponía la H28.2.
  - El sector GR + fluido coincide con el variacional por construcción: poner δθ = 0 en la acción.
- **Consecuencias:**
  - La clasificación de §15–17 (familias a escalares y w de GR + fluido) sigue valiendo como etiqueta de sector.
  - Los valores a η = 0 de la tabla de §17 no son exactamente los ceros del KG desacoplado. No se ha medido cuánto cambiarían: haría falta resolver los ceros del KG puro con el exterior de N6, un cálculo nuevo que no se ha hecho.
  - El control variacional está definido y documentado; se puede usar si una afirmación sobre los ceros desacoplados lo exige.
- **D (punto 2 del workplan) queda hecho:** D1 justifica la superficie desde la acción y mejora el balance; D2 define el control η = 0 variacional y lo compara con el de §15.
- **Siguiente en el punto 2:** C (APR ordinaria de radio parecido; términos de unión en los cortes de la EOS). Con la densidad directa de D1, en los cortes solo hace falta que e_s y f_s sean integrables y f_s continuo: no hay término de superficie que tratar.

## 29. C: comparación con APR ordinaria de radio parecido (2026-12-16)

José pide empezar el punto C del punto 2 del workplan.
- **Por qué esta pareja.** La BSk26 con condensado a 4 kHz y 1,4 M☉ tiene R = 11,367 km. La APR ordinaria a 1,4 M☉ tiene R = 11,339 km (−0,25 %). Comparar las dos separa el efecto del condensado del de la compacidad.
  - Frecuencia y amortiguamiento: 2,0714 kHz y 145,25 ms con condensado, frente a 2,0074 kHz y 179,32 ms en APR (§16, §24).
- **Términos de unión en los cortes.** Con la vía directa de D1, comprobado en SymPy sobre los monomios:
  - e_s no contiene derivadas de la densidad (ni x1 = n0', ni x2, ni c_s², ni d c_s²/dp), solo Φ, λ, λ', θ0' y valores de fondo;
  - en f_s los dos términos con x1 (W_t W y W W_t) se cancelan entre sí.
  - Por tanto, en un salto de densidad no hay términos delta: E_s y F_s se integran por trozos y basta comprobar que F_s es continuo en cada corte. Tampoco hace falta d c_s²/dp de la tabla PCHIP, que solo usaba la vía Noether.
- **Plan:**
  1. Reconstruir la APR ordinaria de 1,4 M☉ desde `compose_stars.json` (p_c, un disparo) y escribir la estrella y la EOS en `N5_mode_energy/outputs_structure/stars/`. Fuera de git: se rehace en segundos.
  2. Ejecutar `flux.py --profile` sobre su modo f (unos 80 s).
  3. Comprobar el balance directo y la continuidad de F_s en los cortes.
  4. Aplicar la descomposición de §27 B: BSk26 con condensado frente a APR ordinaria, a ξ^r(R) fijo.
- No hay método nuevo: N5 ya integra por segmentos entre los cortes (`tables.segments`), como N3.
- **H29.1.** El balance directo en APR cierra a ≲ 1e-4 y F_s es continuo en los cortes a ≲ 1e-6.
- **H29.2.** Frente a APR con casi el mismo M y R, el condensado acorta τ_f un 19 %, sobre todo por la frecuencia (−4 d ln ω ≈ −0,12). El resto, d ln τ − (−4 d ln ω) ≈ −0,09, se reparte entre inercia y solapamiento, que aquí no se cancelan porque los perfiles de densidad son distintos.

**Resultados de C (preliminares).** APR ordinaria de 1,4 M☉ reconstruida desde el catálogo: M = 1,40004 M☉ y R = 11,3390 km. `flux.py --profile` tardó 87 s.
- **Modo f:** ν = 2,0073987 − 0,00088753i kHz y τ = 179,32 ms. Coincide con §24 a 1e-8 (semilla).
- **H29.1 confirmada.**
  - Balance directo: 3,2e-6 dentro y 3,3e-6 fuera.
  - F_s en los cortes, extrapolado por parábolas desde cada lado: saltos relativos de 1,0e-6 (r = 10,409 km) y 1,4e-6 (10,987 km). Están al nivel de la cuadratura y no hay término delta.
  - En cambio, la vía Noether falla en esta estrella: desviación máxima de 3,5, con una s(r) que salta en los cortes. Esto confirma que el cambio de §28 era necesario para C.
- **Descomposición a ξ^r(R) fijo** (`structure.md`, tabla C; los siete términos suman d ln τ a 3e-16):

  | par | R/R_ref | τ/τ_ref | d ln τ | d ln I_N | −2 d ln Q | −4 d ln ω | d ln c_E | −d ln c_L | d ln c_ext |
  |---|---|---|---|---|---|---|---|---|---|
  | BSk26 con condensado (4 kHz) / APR ordinaria | 1,0025 | 0,810 | −0,211 | −0,191 | +0,170 | −0,126 | +0,012 | −0,068 | −0,008 |
  | BSk26 ordinaria / APR ordinaria | 1,0363 | 1,112 | +0,106 | −0,236 | +0,156 | +0,227 | +0,121 | −0,163 | +0,001 |
  | BSk26 con condensado / BSk26 ordinaria (§27) | 0,9673 | 0,729 | −0,317 | +0,045 | +0,014 | −0,352 | −0,110 | +0,095 | −0,009 |

- **Frente a una estrella ordinaria de casi el mismo M y R, el condensado sigue acortando τ_f (−19 %).**
  - La frecuencia es el término más grande (−4 d ln ω = −0,126).
  - Inercia y solapamiento vuelven a compensarse en buena parte (neto −0,021), aunque los perfiles de densidad son distintos.
  - El resto viene sobre todo de c_L (−0,068): la luminosidad relativista por Q_N² ω⁶ es un 7 % mayor en la estrella con condensado.
- **H29.2:** confirmada en cuanto a la frecuencia y refutada en el reparto del resto. Lo que queda no es inercia ni solapamiento, sino el factor relativista c_L.
- **Lectura:** a igual M y R, el f-mode de la estrella con condensado no es el de una estrella ordinaria del mismo tamaño.
  - Su frecuencia es un 3,2 % mayor, ¿por el núcleo más blando del condensado? No se ha comprobado.
  - Su factor de radiación es un 7 % mayor.
  - El efecto del condensado no se reduce a la compacidad, en línea con §26 (diferencia emparejada ≈ −12 %, con el ajuste ordinario de los seis EOS).
- **Limitaciones:** una sola pareja (1,4 M☉, 4 kHz) y una sola EOS ordinaria de referencia. No se ha comprobado en otras masas ni frecuencias.

## 30. Anchuras parciales de los modos de presión frente a Cowling (2026-12-16)

José pide el punto 3 del workplan: anchuras parciales (ondas gravitatorias y axiones) de p1 y p2 a 6 kHz frente a Cowling, y p2 a 4 y 8 kHz.
- **Fondos emparejados.** N1 (Cowling) y N3 (GR completa) usan las mismas estrellas de S1 a presión central fija; a 6 kHz, M = 1,4724 M☉ y R = 11,3547 km en ambos.
- En Cowling no hay ondas gravitatorias, así que la anchura de Cowling es toda axiónica: Γ = −2 Im ω, y aquí se cita −Im ν en Hz.
- **Datos guardados, −Im ν (Hz), Cowling (N1) / GR (N3):**
  - p1 a 6 kHz: 1,705 / 1,055 (GR/C = 0,62);
  - p2 a 6 kHz: 12,77 / 9,95 (0,78);
  - p2 a 4 kHz: 1,27 / 2,71 (2,1: inversión);
  - p2 a 8 kHz: 1,00 / 0,116 (0,12: mínimo muestreado en GR).
- **Las frecuencias difieren:** Re ν de Cowling queda 0,6 kHz (p1) y 0,4 kHz (p2) por encima de GR. Es la diferencia habitual de Cowling.
- **Método:** `N5 flux.py` en los cuatro modos, con semilla de N3; las fracciones de flujo en r_m dan Γ_GW = f_metric Γ y Γ_a = f_axion Γ. No hay método nuevo. Los términos cruzados axión–métrica son ≤ 1e-6 en r_m.
- **H30.1.** La anchura gravitatoria es pequeña en los cuatro casos:
  - p1 a 6 kHz: Γ_GW ≈ 0,03–0,04 Hz, como en p1 ordinaria (0,032 Hz) y en p1 a 4 kHz (0,14 × 0,262 = 0,037 Hz); es decir, 3–4 % de Γ.
  - p2: Γ_GW ~ 1e-3 Hz o menos (p2 ordinaria 2e-4 Hz; a 5 kHz, 6e-4 Hz).
  - Por tanto, la diferencia entre GR y Cowling, en los dos sentidos, está en el canal axiónico (Γ_a^GR frente a Γ^C) y no se debe a que GR añada un canal.
- **H30.2 (interpretación, no se prueba aquí).** En los dos cálculos, la anchura axiónica de p2 frente a ν_a tiene la misma forma: un máximo a 5–6 kHz, un mínimo cerca de 8 kHz y una subida hasta el umbral (Re ν = ν_a, entre 11 y 12 kHz).
  - GR y Cowling difieren en la posición y la profundidad de esas estructuras, porque cambian la frecuencia y la forma del modo.
  - Comparar a igual ν_a compara puntos distintos de la curva; de ahí la inversión a 4 kHz y el cociente de 0,12 a 8 kHz.
- **Cautela:** en p2, Γ_GW/Γ puede ser 1e-4–1e-3, comparable al residuo de balance de los modos p con condensado (4–9e-4, §28). La fracción se lee localmente en r_m, donde el balance cierra, pero se anotará junto al residuo de cada caso.

**Resultados (preliminares).** Cuatro ejecuciones de `flux.py` en paralelo, 85 s, en `N5_mode_energy/outputs_flux/{p1_nua6, p2_nua6, p2_nua4, p2_nua8}.json`.
- Las raíces coinciden con N3 a ≤ 1e-8 (semilla).
- Las fracciones se toman donde θ0 < 1e-3, en los tres radios más externos; el término cruzado axión–métrica es ≤ 2e-6 ahí.

  | modo | Γ_GR (Hz) | f_metric | Γ_GW (Hz) | Γ_a^GR (Hz) | Γ^C (Hz) | Γ_a^GR / Γ^C | balance dentro / fuera |
  |---|---|---|---|---|---|---|---|
  | p1, 6 kHz | 1,0547 | 4,10e-4 ± 3e-6 | 4,3e-4 | 1,0543 | 1,7055 | 0,618 | 3,6e-4 / 1,4e-4 |
  | p2, 6 kHz | 9,948 | no resuelta: \|f\| ≲ 4e-4, cambia de signo | ≲ 4e-3 | 9,947 | 12,767 | 0,779 | 6,3e-4 / 6,5e-5 |
  | p2, 4 kHz | 2,706 | no resuelta: \|f\| ≲ 6e-4, cambia de signo | ≲ 2e-3 | 2,706 | 1,269 | 2,13 | **1,3e-3** / 1,6e-4 |
  | p2, 8 kHz | 0,1164 | 7,17e-3 ± 3e-6 | 8,3e-4 | 0,1156 | 1,0003 | 0,116 | **5,0e-3** / 4,4e-4 |

- **H30.1 confirmada en lo cualitativo y refutada en el tamaño para p1.**
  - El canal gravitatorio es ≤ 0,7 % de la anchura en los cuatro casos; en tres, ≤ 0,04 %.
  - Los cocientes GR/Cowling (0,62; 0,78; 2,13; 0,12) son, por tanto, cocientes de anchura axiónica. La diferencia con Cowling no viene de que GR añada un canal.
  - Para p1 a 6 kHz yo esperaba Γ_GW ≈ 0,03 Hz; sale 4,3e-4 Hz, 80 veces menos. La anchura gravitatoria de p1 con condensado cae mucho con ν_a:
    - 0,037 Hz a 4 kHz (§22);
    - 4,3e-4 Hz a 6 kHz;
    - 5,1e-4 Hz a 8 kHz, donde p1 ya está bajo el umbral y toda su anchura es gravitatoria (N3).
    - No he buscado la causa.
- **En p2 a 4 y 6 kHz la fracción métrica no está resuelta.** Cambia de signo entre radios exteriores, con amplitud 2–6e-4, del orden del residuo de balance. Solo se puede dar una cota.
- **Dos casos superan el criterio de 1e-3 dentro de la estrella:** p2 a 4 kHz (1,3e-3) y p2 a 8 kHz (5,0e-3).
  - Fuera y en r_m cierran a ≤ 4,4e-4, y la fracción de p2 a 8 kHz es estable a 3e-6 entre radios, así que las anchuras parciales de la tabla no dependen de ese residuo.
  - Pero el residuo crece cuando la anchura total es pequeña: p2 a 8 kHz tiene Γ = 0,12 Hz.
  - No he ejecutado `--profile`, así que no sé si el pico está otra vez cerca de 0,94R.
- **H30.2 (sin probar), lectura de los datos guardados de N1 y N3 en toda la malla de ν_a.** Las dos anchuras axiónicas tienen estructura fuerte, con hondonadas profundas casi en los mismos ν_a:
  - p2: máximo a 5–6 kHz y mínimo a 8 kHz en los dos cálculos.
  - p1: hondonada a 5 kHz en Cowling (0,16 Hz) y a 4 kHz en GR (0,26 Hz). Por eso p1 tiene también una inversión: GR/C = 2,0 a 5 kHz.
  - Esto es compatible con estructuras desplazadas en ν_a entre GR y Cowling, más que con una supresión sistemática de GR. Probarlo exige una malla fina en ν_a en las dos aproximaciones (ejecuciones nuevas); no hecho.
- **Para el texto del artículo:**
  - «A 6 kHz los dos modos decaen más despacio en GR» es cierto, pero es un punto de una curva oscilante.
  - Cowling no es una cota superior ni inferior de la anchura axiónica.
  - La comparación a igual ν_a no aísla un efecto de la métrica.

**Localización del residuo (p2 a 4 y 8 kHz rehechos con `--profile`; 85 s; `outputs_structure/`).**
- **En los cinco modos p con condensado, el pico del residuo de balance interior cae en el mismo sitio físico:**

  | modo | desviación máx. | r/R del pico | n en el pico (fm⁻³) | máx. \|dε/dr\| | máx. \|dc_s²/dr\| |
  |---|---|---|---|---|---|
  | p1, 4 kHz | 8,8e-4 | 0,9367 | 0,0808 | 0,9367 | 0,9348 |
  | p2, 5 kHz | 6,0e-4 | 0,9409 | 0,0814 | 0,9410 | 0,9392 |
  | p2, 12 kHz | 3,9e-4 | 0,9530 | 0,0809 | 0,9530 | 0,9515 |
  | p2, 4 kHz | 1,3e-3 | 0,9365 | 0,0817 | 0,9367 | 0,9348 |
  | p2, 8 kHz | 5,0e-3 | 0,9478 | 0,0808 | 0,9478 | 0,9462 |

- **El pico es la transición corteza–núcleo del ajuste analítico de BSk26** (n ≈ 0,081 fm⁻³). Allí ε y c_s² cambian más deprisa: el ajuste es suave, pero muy empinado.
  - No coincide con el borde del condensado (máx. |θ0'| a 0,86–0,95R), aunque a 12 kHz los dos están juntos.
  - Tampoco coincide con nodos de ξ_r ni de ξ_h: el nodo de ξ_h más cercano queda a 0,0003–0,01R.
- **No es un suelo absoluto:**
  - La desviación absoluta, desviación × Γ/ω, varía entre 4e-11 y 7e-7.
  - La relativa no sigue a Γ: p2 a 12 kHz tiene la Γ más pequeña y el residuo menor.
  - Los modos ordinarios (≤ 3e-5) y los f con condensado (≤ 6e-6) pasan por la misma transición sin residuo apreciable. Así que hace falta a la vez el condensado y un modo con estructura en la corteza.
- **Hipótesis H30.3 (sin probar):** el residuo es error de discretización de las tablas de Laurent o de la malla de cuadratura en la transición empinada. Lo agravan los términos de flujo con c_s² y θ0', que solo existen con condensado.
  - Probarlo exige densificar los nodos de las tablas (o la malla de N5) alrededor de n ≈ 0,081. Es un cambio de método numérico: hay que discutirlo con José antes de ejecutarlo.
  - Las anchuras parciales de la tabla anterior no dependen de él: se leen fuera, donde el balance cierra a ≤ 4,4e-4.
- **Decisión de José (2026-12-16):** no se prueba H30.3 por ahora. El residuo queda documentado como limitación conocida de los modos p con condensado (pico en la transición corteza–núcleo del ajuste; 4e-4–5e-3 dentro de la estrella, ≤ 4,4e-4 fuera).
