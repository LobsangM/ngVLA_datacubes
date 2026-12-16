# Notas: `src/processes/mascara.py`

Construye una **máscara de señal** 3D: decide qué vóxeles del cubo PHANGS son emisión real de CO y cuáles son ruido. Todo lo que no es señal se pone en cero antes de llevar la galaxia a z.

## Por qué hace falta

El cubo PHANGS ya trae su propio ruido (σ ≈ 0.076 K en NGC 4303). El pipeline después:
1. multiplica el brillo por f_brillo (6–10×),
2. encoge la galaxia ~100× en el cielo y la convoluciona,
3. agrega el ruido del ngVLA.

Si no se quita, el ruido nativo se amplifica y se suma al ruido simulado. Además, al convolucionar se promedia y forma una "emisión" difusa falsa. El objetivo es tener un **modelo de cielo sin ruido**: la galaxia "sin_ruido", a la que luego se le pone solo el ruido del instrumento simulado.

Números reales de NGC 4303 (cubo ya recortado, 365 × 358 × 204):

| Cantidad | Valor |
|---|---|
| σ por línea de visión (mediana) | 0.076 K (5–95 %: 0.060–0.098 K) |
| Pico de T_b | 4.97 K → S/N ≈ 65 |
| Vóxeles dentro de la máscara | 2.3 % |
| Flujo **total** (neto) conservado | 82.7 % |
| Flujo **positivo** conservado (lo que imprime el código) | 25.4 % |

**Ojo con el porcentaje que imprime el código.** El "% del flujo positivo" sale bajo (25 %) porque el denominador suma **toda** la parte positiva del ruido de ~26 millones de vóxeles vacíos. El ruido tiene media cero, así que en el flujo **neto** (suma de todo) se cancela, y ese es el número físico: la máscara conserva ≈ 83 % del flujo de CO. El ≈ 17 % restante es emisión difusa débil (por debajo de ~2σ por vóxel) que se pierde. Es una limitación conocida de las máscaras estrictas.

---

## Imports

```python
import numpy as np
from src.config import MASK_SNR_ALTO, MASK_SNR_BAJO
from src.casa_utils import leer_datos, escribir_datos
```
- `MASK_SNR_ALTO = 4`, `MASK_SNR_BAJO = 2`: los dos umbrales en S/N (ver `config.md` §9).
- `leer_datos`/`escribir_datos`: solo los usa `limpiar_ruido_nativo`.

---

## `_vecinos(m)`: dilatación morfológica de 1 vóxel

```python
def _vecinos(m):
    d = m.copy()
    d[1:] |= m[:-1]
    d[:-1] |= m[1:]
    d[:, 1:] |= m[:, :-1]
    d[:, :-1] |= m[:, 1:]
    d[:, :, 1:] |= m[:, :, :-1]
    d[:, :, :-1] |= m[:, :, 1:]
    return d
```
- `m`: máscara booleana `(x, y, canal)`. Devuelve `m` más todos los vóxeles que tocan un vóxel `True` por una **cara**, es decir **conectividad de 6 vecinos** (±x, ±y, ±canal; sin diagonales).
- Cada línea desplaza la máscara un vóxel en una dirección y hace OR (`|=`):
  - `d[1:] |= m[:-1]`: si el vóxel en x−1 está en la máscara, el de x también (desplazamiento hacia +x).
  - `d[:-1] |= m[1:]`: lo mismo hacia −x.
  - Las siguientes dos hacen ±y y las últimas dos ±canal (velocidad).
- Se hace con slicing de numpy, sin bucles y sin `scipy.ndimage`. Equivale a `binary_dilation` con el elemento estructurante en cruz 3D.
- `m.copy()`: se lee siempre de la `m` original, así la dilatación es de exactamente 1 vóxel aunque `d` vaya cambiando.
- **Física:** trata igual un paso espacial (0.4″ ≈ 33 pc) y un paso espectral (2.54 km/s). La emisión real es continua en las tres direcciones: una nube de CO ocupa varios píxeles y varios canales vecinos.

---

## `mascara_senal(data)`: máscara de señal por umbral doble

### 1. Ruido por línea de visión con los valores negativos

```python
neg = np.where(data < 0, -data, np.nan)
sigma = 1.4826 * np.nanmedian(neg, axis=2)
```
- `neg`: |valor| de los vóxeles negativos; los positivos se ponen en NaN para ignorarlos.
- **Idea física:** el CO **solo emite** (T_b ≥ 0 en el cielo). Los valores negativos solo pueden venir del ruido. Si el ruido es gaussiano y simétrico, la mitad negativa describe todo el ruido, **sin contaminación por la señal**. Eso es más robusto que la desviación estándar de todos los canales, que se inflaría con la línea.
- `axis=2`: una σ por cada píxel (x, y) usando sus 204 canales. Así se capta que el ruido varía en el mapa: en un mosaico es mayor hacia los bordes, donde baja la respuesta del primary beam.
- **Factor 1.4826:** para X ~ N(0, σ), la mediana de |X| es 0.6745σ, así que σ = mediana(|X|)/0.6745 = **1.4826** × mediana(|X|). Es la **MAD** (*median absolute deviation*). La mediana es insensible a valores extremos: un pico raro no cambia σ.
- Supuesto: el ruido es gaussiano y simétrico. Con datos interferométricos con lóbulos negativos de la PSF podría fallar, pero con 12m+7m+TP los negativos de sidelobes son mínimos.

```python
sigma = np.where(np.isfinite(sigma) & (sigma > 0), sigma, np.inf)
```
- Si un píxel no tiene ningún negativo (p. ej. bordes que eran NaN y ahora son 0), `nanmedian` da NaN, o σ = 0. Se reemplaza por **∞**, así S/N = 0 y ese píxel nunca entra a la máscara. Evita divisiones por cero y falsos positivos.

```python
snr = data / sigma[:, :, None]
```
- S/N de cada vóxel. `[:, :, None]` convierte σ de forma `(x, y)` a `(x, y, 1)` para que numpy la repita en todos los canales (*broadcasting*).

### 2. Núcleo de alta confianza

```python
alto = snr > MASK_SNR_ALTO
par = alto[:, :, :-1] & alto[:, :, 1:]
nucleo = np.zeros_like(alto)
nucleo[:, :, :-1] |= par
nucleo[:, :, 1:] |= par
```
- `alto`: vóxeles con S/N > 4.
- `par`: `True` en el canal i si i **y** i+1 superan 4σ (dos canales **consecutivos**).
- `nucleo`: marca ambos canales del par (el i y el i+1).
- **Por qué dos canales:** la probabilidad de que el ruido gaussiano supere 4σ en un vóxel es ≈ 3.2 × 10⁻⁵. Con ~2.7 × 10⁷ vóxeles en el cubo eso daría ~850 falsos positivos. En dos canales seguidos (ruido independiente entre canales) es ≈ 10⁻⁹, o sea ~0.03 falsos en todo el cubo. Una línea real de CO, en cambio, tiene un ancho de varios km/s y abarca varios canales de 2.54 km/s. La condición explota esa diferencia entre línea y ruido.
- Nota: si los canales del cubo estuvieran correlacionados (p. ej. por la respuesta espectral del correlador), la probabilidad real sería algo mayor.

### 3. Crecimiento de región hasta el umbral bajo

```python
bajo = snr > MASK_SNR_BAJO
mascara = nucleo
for _ in range(100):
    nueva = _vecinos(mascara) & bajo
    if nueva.sum() == mascara.sum():
        break
    mascara = nueva
return mascara
```
- `bajo`: vóxeles con S/N > 2. Por sí solos no son confiables: el ruido supera 2σ el 2.3 % de las veces.
- En cada iteración la máscara crece 1 vóxel (`_vecinos`), pero solo hacia vóxeles con S/N > 2 (`& bajo`). Se detiene cuando ya no crece (mismo número de vóxeles).
- Es un **umbral por histéresis** (*hysteresis thresholding*, como en el detector de bordes de Canny): la señal se "siembra" con alta confianza (4σ) y se extiende por regiones **conectadas** de confianza menor (2σ). Así se recuperan las alas de la línea y los bordes de las nubes sin aceptar picos de ruido aislados de 2σ.
- `range(100)`: límite de seguridad. Como la máscara crece 1 vóxel por iteración, 100 iteraciones permiten extenderse hasta 100 vóxeles desde el núcleo (33 pc × 100 ≈ 3 kpc, o 254 km/s). En la práctica converge mucho antes.
- **Diferencia con PHANGS (Leroy et al. 2021):** su máscara estricta pide S/N > 2 **también en dos canales consecutivos** para la expansión; aquí basta un canal. Esta versión es algo más permisiva en las alas.

**Consecuencias físicas de enmascarar:**
- Se pierde la emisión difusa < 2σ (≈ 17 % del flujo en NGC 4303). El gas molecular difuso, extendido entre nubes, queda subrepresentado.
- En los bordes de cada línea de visión se cortan las alas débiles. Eso tiende a **subestimar** la dispersión intrínseca (M₂) del cubo "sin_ruido".
- Todo lo de afuera queda en cero exacto, y el cubo resultante es un modelo de cielo sin ruido.

---

## `limpiar_ruido_nativo(imagen)`

```python
def limpiar_ruido_nativo(imagen):
    data = leer_datos(imagen)
    mascara = mascara_senal(data)
    print(...)
    escribir_datos(imagen, data*mascara)
    return imagen
```
- Versión de "aplicar la máscara a una imagen CASA ya existente": lee, calcula la máscara, multiplica (`True` = 1, `False` = 0) y sobrescribe.
- El print reporta `% vóxeles` = fracción del cubo dentro de la máscara y `% flujo positivo` (ver la advertencia del inicio).
- **Actualmente no se usa:** `cargar_cubo` en `process.py` hace lo mismo internamente. Se conserva por si se quiere enmascarar otra imagen por separado.
