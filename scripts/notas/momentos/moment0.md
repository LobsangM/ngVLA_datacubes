# Notas: `src/momentos/moment0.py`

Calcula el **momento 0** (intensidad integrada) y prepara todo lo que necesitan los momentos 1 y 2: el rango de canales con línea, la máscara espacial y el umbral de intensidad. También contiene las funciones auxiliares que usan los tres.

## Física de los momentos

Para cada píxel (x, y) hay un espectro T(v). Los momentos son los momentos estadísticos del perfil de línea, ponderados por la intensidad:

| Momento | Fórmula | Unidad | Significado físico |
|---|---|---|---|
| 0 | M₀ = Σ Tᵢ Δv | Jy/beam km/s (o K km/s) | intensidad integrada ∝ Σ_gas (densidad superficial de gas molecular, vía α_CO) |
| 1 | M₁ = Σ Tᵢ vᵢ / Σ Tᵢ | km/s | velocidad media en la línea de visión → rotación (v_rot sin i) + movimientos no circulares |
| 2 | M₂ = √[Σ Tᵢ (vᵢ − M₁)² / Σ Tᵢ] | km/s | dispersión de velocidades → turbulencia + gradientes no resueltos dentro del beam |

Los momentos 1 y 2 son **cocientes**: si los pesos Tᵢ incluyen ruido (que puede ser negativo o lejano a la línea), el resultado se sesga mucho. Por eso se restringen los canales y se recorta en intensidad.

---

## Imports y constante

```python
from casatasks import immoments, exportfits
from src.config import (OUT_CASA, UMBRAL_SNR, MIN_DET, MARGEN_KMS, N_SIGMA_MASK, N_SIGMA_CLIP, FRAC_SIN_RUIDO)
from src.casa_utils import borrar, leer_datos, velocidades_kms

MAD_A_SIGMA = 1.4826
```
- `immoments`: tarea de CASA que calcula los momentos. `exportfits`: guarda el resultado en FITS.
- `MAD_A_SIGMA`: conversión MAD → σ para una gaussiana (1/0.6745; ver `mascara.md`).

---

## `sigma_por_canal(data)`

```python
neg = data[data < 0]
if neg.size < 100:
    return 0.0
return MAD_A_SIGMA * np.median(np.abs(neg))
```
- Ruido rms del cubo, con la misma idea que en `mascara.py`: los valores negativos son solo ruido (el CO solo emite). Aquí es **una sola σ global** (no por píxel), porque el ruido simulado es homogéneo.
- `neg.size < 100`: con muy pocos negativos no hay estadística. Devuelve 0 → "cubo sin ruido". En el cubo sin_ruido no hay negativos (salvo residuos numéricos de la convolución).
- Solo se llama si `con_ruido=True`.

---

## `canales_linea(data, v, sigma)` → `(i1, i2, dv)`

```python
umbral = UMBRAL_SNR * sigma if sigma > 0 else FRAC_SIN_RUIDO * np.nanmax(data)
sobre = data > umbral
par = sobre[:, :, :-1] & sobre[:, :, 1:]
det = np.zeros_like(sobre)
det[:, :, :-1] |= par
det[:, :, 1:] |= par
```
- Umbral: 4σ con ruido; sin ruido, 10⁻³ del pico.
- `det`: vóxeles sobre el umbral **en dos canales consecutivos**. Es el mismo criterio anti-falsos-positivos de la máscara (probabilidad de ~10⁻⁹ por par para ruido gaussiano).

```python
cuenta = det.sum(axis=(0, 1))
con_senal = cuenta >= MIN_DET
if not con_senal.any():
    raise RuntimeError("No se detectó la línea en ningún canal")
```
- `cuenta[i]`: cuántos píxeles detectan la línea en el canal i. Es el "espectro de detecciones".
- Un canal tiene línea si al menos `MIN_DET` (3) píxeles detectan. Si ninguno: **no detección**. `main.py` captura este error y marca el caso como "NO DETECTADA".

```python
i_max = int(np.argmax(cuenta))
lo = hi = i_max
while lo > 0 and con_senal[lo - 1]:
    lo -= 1
while hi < len(v) - 1 and con_senal[hi + 1]:
    hi += 1
```
- Desde el canal con más detecciones se extiende hacia ambos lados mientras los canales sigan teniendo línea: se toma el **bloque continuo** de canales alrededor del pico.
- Así se descartan canales sueltos lejos de la línea (picos de ruido). La emisión de una galaxia en rotación ocupa un rango continuo de velocidades, de v_sys − v_rot sin i a v_sys + v_rot sin i.

```python
dv = abs(v[1] - v[0])
m = int(np.ceil(MARGEN_KMS / dv))
return max(0, lo - m), min(len(v) - 1, hi + m), dv
```
- `dv`: ancho de canal en km/s (2.54 km/s).
- Margen de ±20 km/s (8 canales) para incluir las alas débiles, sin salirse del cubo.

---

## `_momento(imagen, n, chans, includepix, nombre)`

```python
out = OUT_CASA / f"{nombre}_mom{n}.image"
borrar(out)
immoments(imagename=str(imagen), moments=[n], chans=chans, includepix=includepix, outfile=str(out))
mapa = np.squeeze(leer_datos(out)).astype(float)
return out, mapa
```
- `moments=[n]`: 0, 1 o 2 en la convención de CASA:
  - 0 → Σ Tᵢ Δv (CASA multiplica por el ancho de canal en km/s).
  - 1 → media ponderada.
  - 2 → dispersión ponderada (con raíz, en km/s).
- `chans="i1~i2"`: solo los canales de la línea.
- `includepix`: `-1` = todos los valores; `[mín, máx]` = solo vóxeles en ese rango (recorte en intensidad).
- `np.squeeze`: el resultado es un mapa 2D `(x, y)`; elimina el eje espectral de longitud 1.
- Devuelve la imagen CASA (para exportarla) y el arreglo (para las métricas).

---

## `_exportar(out, n, nombre, carpeta_salida)`

- Escribe `{nombre}_mom{n}.fits` (`dropdeg=True` quita ejes de longitud 1) y borra la imagen CASA temporal.

---

## `calcular_mom0(imagen, nombre, carpeta_salida, con_ruido=False)`

```python
data = leer_datos(imagen)
v = velocidades_kms(imagen)
sigma = sigma_por_canal(data) if con_ruido else 0.0
i1, i2, dv = canales_linea(data, v, sigma)
nchan = i2 - i1 + 1
chans = f"{i1}~{i2}"
```
- Ruido (si aplica) → canales con línea → cadena de canales para CASA.

```python
out0, m0 = _momento(imagen, 0, chans, -1, nombre)
```
- **M₀ sin recorte en intensidad** (`-1`). Es la estimación **insesgada** del flujo: el ruido suma en promedio cero. Si se recortara (p. ej. T > 3σ), se descartaría la emisión débil y se sesgaría el flujo hacia abajo.

```python
if sigma > 0:
    sigma_m0 = sigma * dv * np.sqrt(nchan)
    mascara = m0 > N_SIGMA_MASK * sigma_m0
    clip = [N_SIGMA_CLIP * sigma, 1e30]
else:
    sigma_m0 = 0.0
    mascara = m0 > FRAC_SIN_RUIDO * np.nanmax(m0)
    clip = [FRAC_SIN_RUIDO * np.nanmax(data), 1e30]
```
- **Ruido de M₀** por propagación de errores: M₀ es la suma de N canales independientes, cada uno con ruido σΔv:

  $$\sigma_{M_0} = \sigma\,\Delta v\,\sqrt{N}$$

  (Si el ruido estuviera correlacionado entre canales, esto lo subestimaría.)
- **Máscara espacial:** píxeles donde M₀ > 4σ_M₀, es decir donde la línea integrada se detecta con significancia. Solo ahí tienen sentido M₁ y M₂.
- **`clip`** para M₁ y M₂: solo vóxeles con T > 3σ. `1e30` = sin límite superior.
- Cubo sin_ruido (σ = 0): umbrales relativos a 10⁻³ del máximo. **Ojo:** este umbral es arbitrario y define el área de la máscara "sin_ruido", así que influye en `D_beams` y `frac_area` de las métricas.

```python
_exportar(out0, 0, nombre, carpeta_salida)
v1, v2 = sorted([v[i1], v[i2]])
print(...)
return {"mom0": m0, "mascara": mascara, "clip": clip, "sigma": sigma, "sigma_m0": sigma_m0,
        "chans": chans, "v_rango": (v1, v2), "dv": dv}
```
- `sorted`: el eje de velocidad de PHANGS es **decreciente** (CDELT3 < 0, ya que la frecuencia crece con el canal). Así el rango se imprime de menor a mayor.
- El dict contiene todo lo que `calcular_mom1`/`calcular_mom2` necesitan (`chans`, `clip`, `mascara`) y lo que usan las métricas. `main.py` le agrega `mom1` y `mom2`.
