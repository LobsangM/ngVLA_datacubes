# Notas: `src/casa_utils.py`

Funciones pequeñas que envuelven las herramientas de CASA para leer y escribir imágenes. Todos los módulos las usan; así se evita repetir el patrón *abrir imagen → hacer algo → cerrar* en todos lados.

## Conceptos de CASA necesarios

- **Imagen CASA**: no es un archivo, es una **carpeta** (`*.image`) con los datos, la máscara, el sistema de coordenadas, el beam y metadatos. Por eso se borra con `shutil.rmtree`.
- **`image()` (alias `ia`)**: herramienta para abrir y manipular una imagen. Siempre `ia.open(...)` → operar → `ia.close()`. Si no se cierra, la imagen queda bloqueada (*table lock*) y otra tarea de CASA no puede usarla.
- **`quanta()` (alias `qa`)**: maneja cantidades con unidad, diccionarios `{"value": 1.8, "unit": "arcsec"}`, y convierte entre unidades.
- **`coordsys()` (alias `cs`)**: sistema de coordenadas de la imagen. Traduce **píxel ↔ mundo** (RA, Dec, frecuencia).
- **Orden de ejes en CASA**: `(RA, Dec, frecuencia[, Stokes])` = `(x, y, canal)`. Es el **inverso** de astropy/numpy al leer un FITS (`(canal, y, x)`). Todo el pipeline trabaja con `data[x, y, canal]`.

---

## Imports y objeto global

```python
import shutil
import numpy as np
from casatools import image, quanta

qa = quanta()
```
- `shutil`: borrar carpetas completas (imágenes CASA).
- `numpy`: arreglos de datos.
- `casatools`: herramientas de bajo nivel de CASA (`image`, `quanta`). Son distintas de `casatasks` (`immoments`, `imsmooth`, …), que son tareas de alto nivel.
- `qa = quanta()`: una sola instancia para todo el módulo. No tiene estado que importe, así que se puede reutilizar.

---

## `borrar(path)`

```python
def borrar(path):
    shutil.rmtree(str(path), ignore_errors=True)
```
- Borra una imagen CASA (carpeta) completa.
- `ignore_errors=True`: si no existe, no falla. Por eso se puede llamar "por si acaso" antes de crear una imagen nueva con el mismo nombre (las tareas de CASA fallan si la salida ya existe).
- `str(path)`: acepta tanto `Path` como string.

---

## `a_arcsec(q)`

```python
def a_arcsec(q):
    return qa.convert(q, "arcsec")["value"]
```
- Convierte una cantidad angular de CASA (en rad, deg, …) a **segundos de arco** y devuelve solo el número.
- 1″ = 1/3600° = 4.848 × 10⁻⁶ rad. A distancia D, 1″ corresponde a un tamaño ℓ = D × 4.848 × 10⁻⁶ (aproximación de ángulo pequeño). A 16.99 Mpc: 1″ ≈ 82 pc.

---

## `leer_beam(imagen)` → `(bmaj, bmin, bpa)`

```python
def leer_beam(imagen):
    ia = image()
    ia.open(str(imagen))
    b = ia.restoringbeam()
    ia.close()
    return a_arcsec(b["major"]), a_arcsec(b["minor"]), qa.convert(b["positionangle"], "deg")["value"]
```
- Lee el **restoring beam**: la gaussiana 2D que representa la resolución angular de la imagen (la PSF "limpia" después de CLEAN).
  - `bmaj`, `bmin`: FWHM de los ejes mayor y menor, en arcsec.
  - `bpa`: ángulo de posición del eje mayor, en grados, medido **de norte hacia el este**.
- **Física:** la resolución de un interferómetro es θ ≈ λ / B_max (B_max = línea de base más larga). Cada punto del cielo se observa "manchado" por esa gaussiana. Las unidades **Jy/beam** significan flujo por área de beam:

  $$\Omega_\text{beam} = \frac{\pi\,\theta_\text{maj}\,\theta_\text{min}}{4\ln 2} \approx 1.133\,\theta_\text{maj}\,\theta_\text{min}$$

- PHANGS NGC 4303: 1.813″ × 1.813″, PA = 0 (beam circular).
- Uso: decidir cuánto convolucionar, el tamaño del kernel de ruido (`fwhm_pix = bmaj / pixel`), la conversión K → Jy/beam y las métricas en unidades de beams.
- **Nota:** si la imagen tuviera un beam distinto por canal (*per-plane beams*), `restoringbeam()` devuelve otra estructura y esta función fallaría. Los cubos PHANGS tienen un solo beam.

---

## `leer_pixel(imagen)` → tamaño de píxel en arcsec

```python
def leer_pixel(imagen):
    ia = image()
    ia.open(str(imagen))
    cs = ia.coordsys()
    inc = cs.increment(type="direction", format="q")["quantity"]
    cs.done()
    ia.close()
    return abs(a_arcsec(inc["*1"]))
```
- `cs.increment(type="direction", format="q")`: incremento por píxel de los ejes de dirección (RA y Dec), como cantidades con unidad.
- `inc["*1"]`: el primer eje de dirección (RA). CASA etiqueta los elementos del diccionario como `"*1"`, `"*2"`, …
- `abs(...)`: el incremento en RA es **negativo** (CDELT1 = −0.4″) por convención astronómica: RA crece hacia el **este**, que en el cielo visto desde la Tierra está a la **izquierda**. Solo interesa el tamaño.
- `cs.done()`: libera el objeto de coordenadas (buena práctica en casatools).
- Se asume píxel cuadrado (|ΔRA| = |ΔDec|), como en PHANGS: 0.4″ ≈ 33 pc en NGC 4303.
- Uso: píxeles por beam (muestreo), área del píxel en pc² para L′_CO, extensión física de las figuras.

---

## `leer_datos(imagen)` → arreglo numpy

```python
def leer_datos(imagen):
    ia = image()
    ia.open(str(imagen))
    data = ia.getchunk(dropdeg=True)
    ia.close()
    return data
```
- `getchunk()`: lee **todos** los valores de la imagen a un arreglo numpy (en memoria).
- `dropdeg=True`: elimina los ejes **degenerados** (de longitud 1), normalmente Stokes (solo I). Resultado: `(x, y, canal)`.
- Los valores tienen las unidades de la imagen: **K** (temperatura de brillo) para PHANGS y después de `redshift.py`; **Jy/beam** después de `convolucion.py`.
- Lee los valores "crudos" e ignora la máscara de píxeles de CASA. Por eso `process.py` reemplaza antes los píxeles enmascarados y los NaN por 0.

---

## `escribir_datos(imagen, data)`

```python
def escribir_datos(imagen, data):
    ia = image()
    ia.open(str(imagen))
    ia.putchunk(data.reshape(ia.shape()))
    ia.close()
```
- Sobrescribe los valores de una imagen existente con `data` y conserva sus coordenadas, beam y metadatos.
- `data.reshape(ia.shape())`: `data` viene sin ejes degenerados (de `leer_datos`), pero la imagen puede tenerlos (p. ej. `(x, y, canal, 1)`). El reshape los restituye; el número total de elementos es el mismo.
- Patrón típico del pipeline: `escribir_datos(img, leer_datos(img) * factor)`, por ejemplo multiplicar por f_brillo o por el factor K → Jy/beam. Es la forma de hacer en numpy operaciones que no tienen tarea de CASA.
- **Requisito:** `data` debe tener exactamente la misma forma que la imagen. Si cambia la grilla (`imrebin`, `imsubimage`), hay que releer.

---

## `copiar(entrada, salida)`

```python
def copiar(entrada, salida):
    borrar(salida)
    ia = image()
    ia.open(str(entrada))
    out = ia.subimage(outfile=str(salida), overwrite=True)
    out.done()
    ia.close()
```
- Crea una copia completa de la imagen (datos, máscara, coordenadas, beam).
- Se usa `ia.subimage` sin región, que equivale a "toda la imagen" escrita en otro archivo. Es más confiable que copiar la carpeta a mano.
- `subimage` devuelve una nueva herramienta abierta sobre la copia; `out.done()` la cierra.
- Uso: cada paso físico (`llevar_a_z`, `agregar_ruido`, …) trabaja sobre una copia, así el cubo anterior queda intacto para los otros z o beams.

---

## `velocidades_kms(imagen)` → velocidad de cada canal en km/s

```python
def velocidades_kms(imagen):
    ia = image()
    ia.open(str(imagen))
    cs = ia.coordsys()
    nchan = ia.shape()[cs.findaxisbyname("spectral")] if "Spectral" in cs.axiscoordinatetypes() else ia.shape()[2]
    eje = cs.findaxisbyname("spectral")
    pix = cs.referencepixel()["numeric"].copy()
    v = np.empty(nchan)
    for i in range(nchan):
        pix[eje] = i
        mundo = cs.toworld(list(pix), "n")["numeric"]
        v[i] = mundo[eje]
    v = cs.frequencytovelocity(value=v, frequnit="Hz", doppler="radio", velunit="km/s")
    cs.done()
    ia.close()
    return np.asarray(v)
```

Línea por línea:
- `findaxisbyname("spectral")`: índice del eje espectral (normalmente 2).
- `nchan`: número de canales (204 en NGC 4303). El `if/else` es redundante (los dos casos dan lo mismo para un cubo normal), pero no causa error.
- `pix = referencepixel()`: un vector de píxel completo (todas las coordenadas). Solo se va cambiando la componente espectral; RA/Dec quedan en el píxel de referencia (no afectan la frecuencia).
- `toworld(pix, "n")`: convierte píxel → coordenadas de mundo numéricas. En CASA **el eje espectral se guarda siempre en frecuencia (Hz)**, aunque el FITS original tenga el eje en velocidad (`CTYPE3 = VRAD`): `importfits` lo convierte usando `RESTFRQ`.
- `frequencytovelocity(..., doppler="radio")`: convierte frecuencia a velocidad con la **convención radio**:

  $$v_\text{radio} = c\,\frac{\nu_0 - \nu}{\nu_0}$$

  con ν₀ = frecuencia en reposo guardada en la imagen (230.538 GHz). Es la convención de PHANGS (`VRAD`). Es lineal en ν, así que canales equiespaciados en frecuencia lo son también en velocidad (Δv constante = 2.54 km/s). La convención óptica, v = c(ν₀ − ν)/ν, no es lineal.
- El marco de referencia es el de la imagen (**LSRK**, *Local Standard of Rest* cinemático). Por eso las velocidades incluyen la velocidad sistémica de la galaxia (~1560 km/s para NGC 4303). Para la cinemática interna se usan diferencias de velocidad, que no dependen de esto.

**Física clave con el redshift:** `redshift.py` divide por (1+z) **todas** las frecuencias del eje espectral **y también** la frecuencia en reposo guardada. Como v_radio depende solo del cociente ν/ν₀:

$$\frac{\nu/(1+z)}{\nu_0/(1+z)} = \frac{\nu}{\nu_0}$$

las velocidades que devuelve esta función **no cambian** al pasar a z. Así debe ser: la velocidad física del gas en el marco de la galaxia es la misma; lo que cambia es el ancho de canal en Hz que ve el telescopio (Δν_obs = Δν_rest/(1+z)), y eso afecta al ruido.

Uso: definir los canales con línea (momentos), el Δv para L′_CO y M₀, y los rangos de velocidad en las figuras.
