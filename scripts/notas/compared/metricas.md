# Notas: `src/compared/metricas.py`

Cuantifica **qué tan bien se recupera la cinemática** de la galaxia a cada z y beam, y hace la figura de cada caso.

## Las tres versiones de la galaxia que se comparan

| Nombre | Qué es | Qué aísla |
|---|---|---|
| `nativo` | momentos del cubo PHANGS (≈ 150 pc) | la cinemática "real" de referencia |
| `sin_ruido` | cubo a z y beam dados, **sin ruido** | efecto puro de la resolución (beam smearing) |
| `ruido` | el mismo cubo **con** ruido del ngVLA | efecto de la sensibilidad (lo que se observaría) |

- nativo vs sin_ruido → cuánto se pierde por **resolución**.
- sin_ruido vs ruido → cuánto se pierde por **sensibilidad**.

---

## Imports

```python
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
```
- `Circle`: dibuja el beam en cada panel.

---

## `_amplitud(m1)`

```python
v = m1[np.isfinite(m1)]
if v.size < 3:
    return np.nan
return 0.5 * (np.percentile(v, 95) - np.percentile(v, 5))
```
- Mitad del rango de velocidades del campo M₁, usando los percentiles 5 y 95 en vez de mín/máx. Así es **robusto** a unos pocos píxeles con velocidades extremas (ruido, bordes).
- **Física:** aproxima v_rot sin i, la amplitud proyectada de la rotación. Si baja respecto al nativo, el beam smearing está **aplanando** el campo de velocidades: los lados que se acercan y se alejan se mezclan y M₁ tiende a v_sys.
- Con < 3 píxeles válidos no se calcula (NaN).

## `_mediana(m)`

```python
v = m[np.isfinite(m)]
return np.median(v) if v.size else np.nan
```
- Mediana de los píxeles válidos. Se usa para M₂: la dispersión típica de la galaxia, robusta al centro, donde M₂ se dispara por beam smearing.

---

## `metricas(nativo, sin_ruido, ruido, beam, pixel, sdv_esperado)`

```python
beam_pix = beam / pixel
area = sin_ruido["mascara"].sum()
area_beam_pix = np.pi / (4 * np.log(2)) * beam_pix ** 2
```
- `beam_pix`: FWHM del beam en píxeles.
- `area`: número de píxeles dentro de la máscara del cubo sin_ruido (región con emisión).
- `area_beam_pix`: área del beam gaussiano en píxeles, 1.133 θ²: cuántos píxeles "caben" en un beam.

### Métricas del cubo sin_ruido

| Clave | Fórmula | Significado |
|---|---|---|
| `SdV_esp` | f_evol × Solomon(L′, z) | flujo integrado esperado (Jy km/s), calculado analíticamente |
| `SdV_sin_ruido` | Σ M₀ / área_beam_pix | flujo integrado medido en el cubo simulado |
| `D_beams` | 2√(área/π) / beam_pix | diámetro de un círculo de igual área que la emisión, en beams |
| `amp_v_nativo`, `amp_v_sin_ruido` | `_amplitud(M₁)` | amplitud de rotación antes y después de degradar |
| `sig_v_nativo`, `sig_v_sin_ruido` | `_mediana(M₂)` | dispersión típica antes y después |

- **`SdV_sin_ruido`:** M₀ está en Jy/beam km/s. Al sumar sobre píxeles cada beam se cuenta `area_beam_pix` veces; al dividir se obtiene Jy km/s (unidad de flujo integrado). Debe coincidir con `SdV_esp`. Es la **verificación de conservación de flujo** de todo el pipeline: redshift, convolución, rebin y K → Jy (ver `redshift.md`).
- **`D_beams`:** número de **elementos de resolución** a lo largo de la galaxia. Con D_beams ≲ 2–3 la galaxia está casi sin resolver y no se puede medir una curva de rotación: solo un gradiente o un ancho de línea. Depende del umbral de la máscara sin_ruido (10⁻³ del pico), que es arbitrario.
- Comparar `amp_v` y `sig_v` nativo vs sin_ruido cuantifica el beam smearing: amplitud ↓, dispersión ↑.

### Métricas con ruido (solo si hay cubo con ruido)

```python
dv = ruido["mom1"] - sin_ruido["mom1"]
dv = dv[np.isfinite(dv)]
m0r = np.where(ruido["mascara"], ruido["mom0"], 0.0)
```
- `dv`: diferencia píxel a píxel entre el campo de velocidades con ruido y el sin ruido. Solo donde ambos son válidos (misma grilla, así que es directo).
- `m0r`: M₀ con ruido, solo dentro de su propia máscara (lo que un observador consideraría detectado).

| Clave | Fórmula | Significado |
|---|---|---|
| `flujo_rec` | Σ M₀,ruido(máscara) / Σ M₀,sin_ruido | fracción del flujo que se recupera con la detección real |
| `frac_area` | área máscara ruido / área máscara sin_ruido | fracción del disco que se detecta |
| `amp_v_ruido` | `_amplitud(M₁ ruido)` | amplitud de rotación medida con ruido |
| `sig_v_ruido` | `_mediana(M₂ ruido)` | dispersión medida con ruido |
| `dv_mediana` | mediana \|v_ruido − v_sin_ruido\| | error típico en velocidad por el ruido (robusto) |
| `dv_rms` | √⟨(v_ruido − v_sin_ruido)²⟩ | error cuadrático medio (sensible a píxeles muy malos) |

- `flujo_rec < 1`: las partes débiles (bordes del disco, gas difuso) quedan bajo el umbral de 4σ_M₀.
- `frac_area` suele ser < 1 y baja con z: solo sobrevive la parte brillante (centro, barra, brazos). Esto sesga `amp_v`, porque si no se detectan las partes externas no se ve la parte plana de la curva de rotación.
- `max(area, 1)`: evita dividir por cero si la máscara sin_ruido estuviera vacía.
- Si `dv_rms` ≫ `dv_mediana`, hay unos pocos píxeles con errores grandes (típicamente en los bordes de la detección).
- Devuelve un dict `fila` (una fila de la tabla resumen).

---

## `_panel(ax, mapa, titulo, pixel, beam, cmap, etiqueta, vmin=None, vmax=None)`

```python
nx, ny = mapa.shape
ext = [-nx / 2 * pixel, nx / 2 * pixel, -ny / 2 * pixel, ny / 2 * pixel]
im = ax.imshow(mapa.T, origin="lower", extent=ext, cmap=cmap, vmin=vmin, vmax=vmax)
ax.add_patch(Circle((ext[0] + 0.8 * beam, ext[2] + 0.8 * beam), beam / 2, fill=False, ec="k", lw=1.2))
```
- `ext`: ejes en **arcsec** centrados en el centro del mapa (offset respecto al centro).
- `mapa.T` + `origin="lower"`: los datos están en `(x, y)`, pero `imshow` espera `(fila = y, columna = x)`. La transpuesta y el origen abajo dan la orientación de cielo habitual: norte arriba y, como x crece hacia el oeste, el este queda a la izquierda.
- Círculo de **diámetro = FWHM del beam** en la esquina inferior izquierda: la convención en mapas de radio para mostrar la resolución.
- `colorbar` con la unidad.

## `figura_caso(nombre, sin_ruido, ruido, pixel, beam, carpeta)`

- Cuadrícula de 3 filas (M₀ con `inferno`, M₁ con `RdBu_r`, M₂ con `viridis`) × 3 columnas (sin_ruido, con ruido, diferencia ruido − sin_ruido). Sin ruido, solo una columna.
- `RdBu_r` para M₁: rojo = se aleja, azul = se acerca (corrimiento Doppler), la convención para campos de velocidad.
- Escala de color de sin_ruido y ruido: percentiles 1–99 del cubo **sin_ruido**, la misma en ambos paneles para comparar a ojo.
- Diferencia con `bwr` simétrico (±percentil 99 de |d|): blanco = sin diferencia.
- Guarda `{nombre}.png` (130 dpi) en `output/figuras/ngcXXXX/`.
