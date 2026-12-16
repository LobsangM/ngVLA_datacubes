# Notas: `src/config.py`

Archivo central de parámetros. No ejecuta nada: solo define constantes que importan los demás módulos (`from src.config import ...`). Cambiar un valor aquí cambia todo el pipeline.

Cubo de referencia usado para los números de estas notas: **NGC 4303** (`ngc4303_12m+7m+tp_co21.fits`).

| Propiedad del cubo (header FITS) | Valor | En físico (D = 16.99 Mpc) |
|---|---|---|
| Forma (x, y, canales) | 433 × 419 × 204 | — |
| Unidad (`BUNIT`) | K (temperatura de brillo) | — |
| Beam (`BMAJ = BMIN`) | 1.813″, circular | ≈ 149 pc |
| Píxel (`CDELT1/2`) | 0.4″ | ≈ 33 pc |
| Canal (`CDELT3`) | −2.54 km/s (eje `VRAD`, marco LSRK) | Δν ≈ 1.95 MHz |
| Rango de velocidad | ≈ 1308 a 1823 km/s | incluye v_sys ≈ 1560 km/s |

---

## 1. Imports

```python
import os
from pathlib import Path
from astropy.cosmology import FlatLambdaCDM
```
- `os`: se usa para `os.getcwd()`, la carpeta desde donde se corre (debe ser `scripts/`).
- `Path`: rutas como objetos (`carpeta / "archivo"`), más seguras que concatenar strings.
- `FlatLambdaCDM`: modelo cosmológico de astropy, plano (Ω_k = 0), con materia y constante cosmológica.

---

## 2. Muestra y observación simulada

```python
GALAXIAS = ["4303"]
REDSHIFTS = [1.0, 2.0, 4.0]
BEAMS = [0.1, 0.5, 1.0]
```
- **`GALAXIAS`**: números NGC que se procesan. Son strings porque se usan como claves de diccionario y en nombres de archivo. Para correr toda la muestra: `["1087", "1300", "1433", "3351", "4303", "4321", "4951"]`.
- **`REDSHIFTS`**: redshifts a los que se "mueve" la galaxia local. El pipeline recorre todas las combinaciones z × beam, es decir 3 × 3 = 9 casos por galaxia.
- **`BEAMS`**: FWHM del beam objetivo en arcsec (resolución angular simulada del ngVLA). En tamaño físico, a cada z:

| z | escala (kpc/″) | 0.1″ | 0.5″ | 1.0″ |
|---|---|---|---|---|
| 1 | 8.01 | 0.80 kpc | 4.0 kpc | 8.0 kpc |
| 2 | 8.37 | 0.84 kpc | 4.2 kpc | 8.4 kpc |
| 4 | 6.95 | 0.70 kpc | 3.5 kpc | 7.0 kpc |

  Con 0.1″ se resuelve estructura interna (brazos, barra, centro); con 1″ la galaxia entera (~10–20 kpc de diámetro) cabe en 1–3 beams. Ahí aparece el **beam smearing**: el gradiente de velocidad se promedia dentro del beam, el campo de velocidades (mom1) se aplana y la dispersión (mom2) se infla artificialmente.

```python
NU_REST_GHZ = 230.538
```
- Frecuencia en reposo de la transición rotacional **¹²CO J = 2→1** (230.538 GHz). Frecuencia observada:

  $$\nu_\text{obs} = \frac{\nu_\text{rest}}{1+z}$$

  | z | ν_obs | Banda ngVLA |
  |---|---|---|
  | 1 | 115.27 GHz | Banda 6 (70–116 GHz) |
  | 2 | 76.85 GHz | Banda 6 |
  | 4 | 46.11 GHz | Banda 5 (30–50 GHz) |

  También define el ancho de canal observado: Δν_obs = Δν_rest/(1+z) (1.95 MHz → 0.98, 0.65, 0.39 MHz). La velocidad por canal (2.54 km/s) **no cambia**.

```python
COSMO = FlatLambdaCDM(H0=70.0, Om0=0.3)
```
- Cosmología "de concordancia": H₀ = 70 km s⁻¹ Mpc⁻¹, Ω_m = 0.3, Ω_Λ = 1 − Ω_m = 0.7 (plano). Sin radiación (T_CMB = 0 por defecto en astropy; su efecto es despreciable a z ≤ 4).
- Se usa para dos distancias (en `redshift.py`):
  - **Distancia de diámetro angular** D_A: tamaño angular θ = ℓ / D_A. Encoge la galaxia en el cielo.
  - **Distancia de luminosidad** D_L = (1+z)² D_A: flujo S = L / (4π D_L²). Da el flujo esperado (fórmula de Solomon et al. 1997).

  | z | D_A (Mpc) | D_L (Mpc) | escala angular = D_gal / D_A |
  |---|---|---|---|
  | 1 | 1652 | 6608 | 1.03 × 10⁻² |
  | 2 | 1727 | 15540 | 0.98 × 10⁻² |
  | 4 | 1434 | 35852 | 1.18 × 10⁻² |

  **Ojo:** D_A tiene un máximo cerca de z ≈ 1.6 y después **disminuye**, así que a z = 4 la galaxia se ve *más grande* en el cielo que a z = 2. Es un efecto de la geometría de la expansión, no un error. El beam nativo de PHANGS (1.81″) queda en ≈ 18.6, 17.8 y 21.5 mas a z = 1, 2, 4. Ese es el punto de partida de la convolución.

---

## 3. Evolución del gas molecular

```python
APLICAR_EVOLUCION = True
TACCONI = {"A": 0.12, "B": -3.62, "F": 0.66}
```
- Las galaxias a z ~ 1–4 tienen mucho más gas molecular que una galaxia local de la misma masa estelar. Si solo movemos NGC 4303 a z = 2 sin cambiarla, simulamos una galaxia atípicamente pobre en gas.
- **Tacconi et al. (2018)** ajustan, para galaxias en la secuencia principal (MS):

  $$\log \mu_\text{gas} = A + B\,[\log(1+z) - F]^2 + C\,\log\delta_\text{MS} + D\,(\log M_* - 10.7) + \dots$$

  donde μ_gas = M_gas/M_* y δ_MS = SFR/SFR_MS.
- `redshift.py` usa el **cociente** μ(z)/μ(0) a M_* y δ_MS fijos. Por eso A, C y D se cancelan y solo importan B y F:

  $$f_\text{evol}(z) = 10^{\,B\left([\log(1+z)-F]^2 - F^2\right)}$$

  | z | f_evol | f_brillo = f_evol/(1+z) |
  |---|---|---|
  | 1 | 12.9 | 6.45 |
  | 2 | 28.6 | 9.52 |
  | 4 | 37.3 | 7.45 |

  - `A = 0.12`: normalización; no se usa en el código (se cancela).
  - `B = −3.62`: curvatura de la parábola en log(1+z). Al ser negativa, la parábola tiene un máximo.
  - `F = 0.66`: posición del máximo, log(1+z) = 0.66 → z ≈ 3.6. El contenido de gas crece hasta z ~ 3–4 y se aplana, por eso f_evol casi no sube entre z = 2 y 4.
- **Supuesto físico:** se escala toda la emisión por el mismo factor. La galaxia tiene más gas, pero **la misma morfología y cinemática**. Hay que decirlo al asesor: las galaxias reales a z ~ 2 son más turbulentas (σ ~ 30–50 km/s) y más grumosas, no son espirales locales con más gas.
- El factor 1/(1+z) de `f_brillo` es la **atenuación cosmológica del brillo superficial** (Tolman). I_ν/ν³ se conserva a lo largo del rayo; en Rayleigh-Jeans T_b ∝ I_ν/ν², así que T_b,obs = T_b,emit/(1+z).
- `APLICAR_EVOLUCION = False` → f_evol = 1 (solo efecto cosmológico, sin gas extra).

---

## 4. Archivos de entrada

```python
def archivo_cubo(galaxia):
    return DATA_DIR / f"ngc{galaxia}_12m+7m+tp_co21.fits"
```
- Devuelve la ruta del cubo PHANGS-ALMA de esa galaxia.
- `12m+7m+tp`: combinación del arreglo de 12 m de ALMA, el ACA de 7 m y las antenas de *total power*. Un interferómetro solo mide escalas espaciales hasta ~λ/B_min, así que sin 7m+TP se pierde la emisión extendida (*missing flux*). Con TP el cubo recupera **todo el flujo**. Eso es esencial aquí porque el flujo total se usa como referencia (L′_CO).
- `co21`: línea CO(2-1). `DATA_DIR` se define más abajo; funciona porque la función solo se evalúa cuando se llama, no cuando se define.

---

## 5. Ruido del ngVLA

```python
RUIDO_uJy = {
    1.0: {0.1: 49.81, 0.5: 120.0, 1.0: 210.0},
    2.0: {0.1: 18.10, 0.5: 32.49, 1.0: 57.58},
    4.0: {0.1: 17.57, 0.5: 24.93, 1.0: 39.50},
}
```
- Ruido rms **por canal** en μJy/beam, indexado `RUIDO_uJy[z][beam]`. Con `None` en vez de un número, el pipeline produce solo el cubo "sin_ruido" para ese caso.
- Sale de la calculadora de exposición del ngVLA (https://ngect.nrao.edu/, v1.1.1). Físicamente sigue la **ecuación del radiómetro**:

  $$\sigma \propto \frac{T_\text{sys}}{\eta\,\sqrt{N_\text{ant}(N_\text{ant}-1)\;\Delta\nu\;t}}$$

  - **Δν** = ancho de canal observado (cambia con z, ver §2). Al ir a mayor z los canales son más angostos en Hz, lo que da más ruido por canal.
  - **T_sys** depende de la banda: Banda 5 (46 GHz) tiene T_sys menor que Banda 6 cerca de 115 GHz, donde está la línea de O₂ atmosférico a 118.75 GHz.
  - **Beam:** para llegar a 0.5″ o 1″ se aplica un *taper* (se repondera hacia líneas de base cortas), lo que cambia la sensibilidad en Jy/beam. Por eso hay un valor por cada beam.

### Valores usados en la calculadora y de dónde salen

**Frecuencia observada (Representative Frequency).** Es la frecuencia en reposo de CO(2-1) (`NU_REST_GHZ`) corrida al rojo, la misma fórmula que `nu_obs_ghz(z)` en `redshift.py`:

$$\nu_\text{obs} = \frac{230.538\ \text{GHz}}{1+z}$$

No se usa 230.538 GHz directamente: el receptor ve la línea ya corrida. T_sys, eficiencia, atmósfera y beam dependen de ν_obs, y además el ngVLA solo cubre hasta ~116 GHz.

**Ancho de banda en velocidad (Bandwidth velocity).** Es el ancho de **un canal** del cubo PHANGS, leído del header FITS: `CDELT3 = −2540.612879993 m/s` → **Δv = 2540.61 m/s**. Es el mismo para todo z, porque `redshift.py` conserva las velocidades del marco de la galaxia (ver `casa_utils.md`, `velocidades_kms`). Se usa un canal, y no toda la banda, porque el ruido se agrega canal por canal al cubo.

**Ancho de banda en frecuencia (Bandwidth frequency).** Es el mismo canal expresado en Hz en el marco observado, con la convención radio (Δν = ν₀ Δv / c, con ν₀ = ν_obs):

$$\Delta\nu_\text{obs} = \nu_\text{obs}\,\frac{\Delta v}{c} = \frac{\Delta\nu_\text{rest}}{1+z}, \qquad \Delta\nu_\text{rest} = 230.538\ \text{GHz}\times\frac{2.5406\ \text{km/s}}{299792.458\ \text{km/s}} = 1.9537\ \text{MHz}$$

La calculadora lo calcula sola a partir de la velocidad (escribir primero la frecuencia y después la velocidad).

| z | Representative Frequency | Banda | Bandwidth (velocity) | Bandwidth (frequency) |
|---|---|---|---|---|
| 1 | 115.269 GHz | 6 | 2540.61 m/s | 0.977 MHz |
| 2 | 76.846 GHz | 6 | 2540.61 m/s | 0.651 MHz |
| 4 | 46.108 GHz | 5 | 2540.61 m/s | 0.391 MHz |

**Resto de la configuración** (igual en las 9 corridas, 3 z × 3 beams):

| Campo | Valor | Por qué |
|---|---|---|
| Input type | time | se da el tiempo y se obtiene el ruido |
| Subarray | main | arreglo principal (214 antenas de 18 m) |
| Configuration Revision | RevD | configuración de referencia vigente |
| Polarization Setup | Dual | ambas polarizaciones (Stokes I), √2 mejor que Single |
| Use Full Bandwidth | **no** | daría ruido de continuo (toda la banda), no por canal |
| Beam Weighting | Taper → 0.1″, 0.5″, 1.0″ | resolución objetivo de cada caso |
| Elevation / PWV | no seleccionables | valores por defecto del ETC |
| Time On Source | 1d 00h 00m 00s | 24 h en fuente |

El **RMS Noise** de cada corrida (en μJy/beam; si sale en mJy/beam se multiplica por 1000) va en `RUIDO_uJy[z][beam]`.

### Comprobación física de los valores

σ_T = ruido en temperatura de brillo (σ_S dividido entre el factor K → Jy/beam de `convolucion.md`). La S/N es la del pico de NGC 4303 en un canal, estimada convolucionando el cubo enmascarado con el beam de cada caso y aplicando f_brillo.

| z | beam | σ (μJy/beam) | σ_T (mK) | pico (μJy/beam) | S/N pico por canal |
|---|---|---|---|---|---|
| 1 | 0.1″ | 49.8 | 458 | 825 | 17 |
| 1 | 0.5″ | 120 | 44 | 2908 | 24 |
| 1 | 1.0″ | 210 | 19 | 4737 | 23 |
| 2 | 0.1″ | 18.1 | 375 | 515 | 28 |
| 2 | 0.5″ | 32.5 | 27 | 1826 | 56 |
| 2 | 1.0″ | 57.6 | 12 | 2897 | 50 |
| 4 | 0.1″ | 17.6 | 1010 | 177 | 10 |
| 4 | 0.5″ | 24.9 | 57 | 614 | 25 |
| 4 | 1.0″ | 39.5 | 23 | 1089 | 28 |

- **σ crece con el beam (en Jy/beam):** para obtener un beam mayor, el taper le quita peso a las líneas de base largas, y así se usan efectivamente menos antenas. En **temperatura** el ruido baja mucho (σ_T ∝ σ_S/θ²): un beam grande es más sensible a la emisión extendida.
- **z = 1 es el más ruidoso** (×2.8–3.6 respecto a z = 2), aunque sus canales son más anchos en Hz (lo que por sí solo bajaría el ruido ×1.22). Domina la T_sys alta a 115 GHz (borde de la Banda 6, cerca del O₂ atmosférico a 118.75 GHz). Además, a mayor frecuencia, para la misma resolución angular se necesitan líneas de base más cortas (B ≈ λ/θ), y quedan menos antenas: por eso la diferencia crece con el beam.
- **z = 4 (Banda 5, 46 GHz)** tiene T_sys baja, pero canales más angostos (0.39 MHz). Su ruido queda parecido o algo menor que a z = 2.
- **Orden de magnitud:** decenas a cientos de μJy/beam es lo esperado para canales de ~1 MHz en 24 h. Con "Use Full Bandwidth" (varios GHz) saldrían ~μJy o menos, unas 100 veces menos.
- La galaxia se detecta en su pico en los 9 casos (S/N ≥ 10 por canal). Las partes externas del disco son mucho más débiles que el pico, así que `frac_area` y `flujo_rec` dirán qué fracción del disco sobrevive.

---

## 6. Distancias y recortes

```python
DISTANCIAS_MPC = {"4303": 16.99, ...}
```
- Distancia a cada galaxia local en Mpc, de la compilación de distancias de PHANGS (Anand et al. 2021). Fija la escala física del cubo (1″ = 82 pc a 16.99 Mpc) y entra en:
  - `escala = D_gal / D_A(z)`: cuánto se encoge la galaxia.
  - L′_CO del cubo (K km s⁻¹ pc²): convierte el área del píxel de arcsec² a pc².

```python
RECORTES = {"4303": (33, 398, 29, 387), ...}
```
- Caja `(x_min, x_max, y_min, y_max)` en píxeles (índices desde 0) que deja fuera los bordes del mosaico. Ahí hay NaN o ruido muy alto por la baja cobertura primaria. `x_max` es **excluyente** (por eso `process.py` usa `x_max − 1`, ya que CASA incluye el píxel final).
- NGC 4303: 433 × 419 → **365 × 358** píxeles.

---

## 7. Parámetros numéricos de convolución y ruido

```python
PIX_POR_BEAM = 4
```
- Píxeles por FWHM del beam al regrillar (`imrebin`). El teorema de muestreo pide ≥ 2 píxeles por FWHM (Nyquist). Con 3–5 se representa bien la gaussiana sin desperdiciar memoria.

```python
FACTOR_ETAPA = 4
```
- Máximo crecimiento del beam por etapa de convolución. A z = 1 se parte de ~19 mas y se llega a 1″ (×54). Hacerlo de un golpe exige un kernel de ~240 píxeles de FWHM sobre una grilla de 4 mas, muy caro. Se hace por etapas (×4 cada vez) y después de cada una se regrilla a `PIX_POR_BEAM`. Las gaussianas se componen en cuadratura:

  $$\theta_\text{final}^2 = \theta_\text{actual}^2 + \theta_\text{kernel}^2$$

  así que el resultado es el mismo que en una sola convolución.

```python
PAD_BEAMS = 3
```
- Antes de suavizar se agregan ceros alrededor del mapa, con un ancho de 3 beams objetivo. La convolución esparce flujo hacia afuera; sin el padding ese flujo se pierde en el borde o, si se usa FFT, reaparece del lado opuesto (*wrap-around*). Una gaussiana a 3 FWHM ya vale ~10⁻¹¹, prácticamente cero.

```python
SEMILLA = 1234
```
- Semilla del generador aleatorio del ruido. Hace el ruido **reproducible**: misma corrida → mismo ruido. El valor es arbitrario.

---

## 8. Parámetros de los mapas de momento

Los momentos de la línea a lo largo del eje de velocidad:

$$M_0 = \sum_i T_i\,\Delta v \qquad M_1 = \frac{\sum_i T_i v_i}{\sum_i T_i} \qquad M_2 = \sqrt{\frac{\sum_i T_i (v_i - M_1)^2}{\sum_i T_i}}$$

- M₀: intensidad integrada (∝ densidad superficial de gas).
- M₁: velocidad media en la línea de visión (campo de velocidades, rotación).
- M₂: dispersión de velocidades (turbulencia + beam smearing + gradientes no resueltos).

```python
UMBRAL_SNR = 4
MIN_DET = 3
MARGEN_KMS = 20.0
```
- **`UMBRAL_SNR`**: un vóxel cuenta como detección si S/N > 4 **en dos canales consecutivos**. Para ruido gaussiano, P(>4σ) ≈ 3 × 10⁻⁵ por vóxel, y en dos canales seguidos ≈ 10⁻⁹. Así se eliminan picos falsos.
- **`MIN_DET`**: un canal se considera "con línea" si tiene al menos 3 píxeles detectados.
- **`MARGEN_KMS`**: se añaden ±20 km/s (≈ 8 canales de 2.54 km/s) a cada lado del rango detectado, para no cortar las alas de la línea, que son débiles pero llevan flujo y afectan M₂.

```python
N_SIGMA_MASK = 4
N_SIGMA_CLIP = 3
FRAC_SIN_RUIDO = 1e-3
```
- **`N_SIGMA_MASK`**: máscara espacial, M₀ > 4 σ_M₀, con σ_M₀ = σ_canal Δv √N_canales (propagación de error de una suma de N canales independientes). Fuera de la máscara, M₁ y M₂ se ponen en NaN.
- **`N_SIGMA_CLIP`**: para M₁ y M₂ solo se usan vóxeles con T > 3σ (`includepix`). Si entra ruido, M₂ se infla: el ruido es simétrico, pero (v − M₁)² pesa mucho en los canales lejanos.
- **`FRAC_SIN_RUIDO`**: en el cubo "sin_ruido" σ = 0 y el umbral en σ no tiene sentido. Se usa 10⁻³ × máximo del cubo para excluir los ceros y residuos numéricos de la convolución.

---

## 9. Limpieza del ruido nativo de PHANGS

```python
LIMPIAR_RUIDO_NATIVO = True
MASK_SNR_ALTO = 4
MASK_SNR_BAJO = 2
```
- **Problema físico:** el cubo PHANGS ya tiene ruido (σ ~ 0.1–0.2 K). Al multiplicar por f_brillo (hasta ~9.5) y llevarlo a z, ese ruido se amplifica y se convierte en "señal" falsa a z alto. Por eso se enmascara antes: todo lo que no es emisión se pone en cero.
- Es la **máscara estricta** al estilo del pipeline de PHANGS-ALMA (Leroy et al. 2021):
  - Núcleo: S/N > `MASK_SNR_ALTO` (4) en dos canales consecutivos.
  - Expansión: se dilata el núcleo a vóxeles vecinos con S/N > `MASK_SNR_BAJO` (2), hasta que deja de crecer.
  - σ se estima por línea de visión con los valores **negativos**. La emisión de CO es positiva, así que lo negativo es puro ruido; con la MAD: σ = 1.4826 × mediana(|valores negativos|). 1.4826 = 1/Φ⁻¹(3/4) convierte MAD en σ para una gaussiana.
- **Costo:** se pierde la emisión difusa por debajo de ~2σ. Por eso se imprime el % del flujo positivo que conserva la máscara.

---

## 10. Limpieza y rutas

```python
LIMPIAR_TEMPORALES = True
```
- Si es `True`, al final se borra `output/casa_images/` (las imágenes intermedias de CASA son carpetas grandes). Los FITS, momentos, figuras y tablas se conservan.

```python
BASE_DIR = Path(os.getcwd())
DATA_DIR = BASE_DIR / "data_cubes"
OUTPUT_DIR = BASE_DIR / "output"
OUT_CASA, OUT_FITS, OUT_MOM, OUT_FIG, OUT_TAB, OUT_LOG
```
- Todo es relativo a la carpeta desde donde se corre (`scripts/`). Por eso `main.py` verifica que exista `src/` en el directorio actual.

| Variable | Contenido |
|---|---|
| `DATA_DIR` | cubos PHANGS de entrada (`.fits`) |
| `OUT_CASA` | imágenes intermedias en formato CASA (temporales) |
| `OUT_FITS` | cubos simulados finales (sin_ruido / ruido) |
| `OUT_MOM` | mapas de momento 0, 1, 2 en FITS |
| `OUT_FIG` | figuras por caso y resumen |
| `OUT_TAB` | tablas de métricas (CSV y TXT) |
| `OUT_LOG` | log de CASA (`casa.log`) |
