# Notas: `src/processes/process.py`

**Primer paso del pipeline.** Carga el cubo PHANGS en CASA, recorta los bordes del mosaico, elimina NaN y aplica la máscara de señal. Devuelve la imagen CASA "nativa" (en K) de la que parten todos los z y beams.

Flujo de `cargar_cubo`:

```
FITS PHANGS ──importfits──▶ *_completa.image ──imsubimage(box)──▶ *_nativo.image
                                                                    │
                                          enmascarados/NaN → 0 ◀────┘
                                                    │
                                      mascara_senal → data × máscara
                                                    │
                                              *_nativo.image (K, sin ruido)
```

---

## Imports

```python
import numpy as np
from casatasks import importfits, imsubimage
from casatools import image
from src.config import archivo_cubo, RECORTES, OUT_CASA, LIMPIAR_RUIDO_NATIVO
from src.processes.mascara import mascara_senal
from src.casa_utils import borrar, leer_datos, escribir_datos
```
- `importfits`: tarea que convierte FITS → imagen CASA.
- `imsubimage`: tarea que extrae una subregión (el recorte).
- `image`: herramienta de bajo nivel, aquí para reemplazar píxeles enmascarados.
- De `config`: la ruta del FITS, las cajas de recorte, la carpeta temporal y el interruptor de la máscara.

---

## `cargar_cubo(galaxia)`

### 1. Verificar entrada y preparar nombres

```python
fits_in = archivo_cubo(galaxia)
if not fits_in.exists():
    raise FileNotFoundError(f"No existe {fits_in}")

completa = OUT_CASA / f"ngc{galaxia}_completa.image"
salida = OUT_CASA / f"ngc{galaxia}_nativo.image"
borrar(completa)
borrar(salida)
```
- Falla temprano y con un mensaje claro si falta el cubo, en vez de un error críptico de CASA.
- `completa`: imagen intermedia (cubo entero). `salida`: imagen final recortada.
- `borrar(...)`: elimina restos de una corrida anterior. Las tareas de CASA no siempre sobrescriben bien.

### 2. FITS → imagen CASA

```python
importfits(fitsimage=str(fits_in), imagename=str(completa), overwrite=True)
```
- Lee el header FITS y construye el sistema de coordenadas de CASA:
  - **Ejes de dirección:** `RA---SIN` / `DEC--SIN`, la proyección **ortográfica (SIN)**, la natural de un interferómetro (el plano del cielo es tangente al centro de fase). Píxel = 0.4″.
  - **Eje espectral:** en el FITS es `VRAD` (velocidad radio, 2.54 km/s por canal, marco LSRK). CASA lo guarda internamente **en frecuencia** usando `RESTFRQ = 230.538 GHz`: ν = ν₀(1 − v/c). Por eso después se puede "redshiftear" dividiendo frecuencias por (1+z).
  - **Beam:** de `BMAJ`/`BMIN`/`BPA` (1.813″ circular).
  - **Unidades:** `BUNIT = K`, temperatura de brillo en Rayleigh-Jeans, T_b = c² I_ν / (2 k ν²).
- Los píxeles NaN del FITS (bordes del mosaico sin datos, 3.3 % del cubo de NGC 4303) quedan **enmascarados** en la imagen CASA.

### 3. Recorte de bordes

```python
if galaxia in RECORTES:
    x_min, x_max, y_min, y_max = RECORTES[galaxia]
    box = f"{x_min},{y_min},{x_max - 1},{y_max - 1}"
else:
    box= ""
    print(...)
```
- `box` en formato CASA: `"blc_x,blc_y,trc_x,trc_y"` (esquina inferior izquierda, *bottom-left corner*; esquina superior derecha, *top-right corner*), en píxeles desde 0 y **ambas esquinas incluidas**.
- `RECORTES` guarda `x_max`, `y_max` como límites **excluyentes** (estilo Python `[x_min:x_max]`). Por eso el `−1`: así el recorte de CASA coincide con el slicing de numpy.
- NGC 4303: `box = "33,29,397,386"` → 433 × 419 → **365 × 358** píxeles (≈ 146″ × 143″ ≈ 12 × 12 kpc).
- `box = ""` (galaxia sin recorte) → CASA toma la imagen completa.
- **Por qué recortar:** en un mosaico la sensibilidad cae hacia los bordes (fuera de la cobertura del primary beam de las antenas). Ahí el ruido es alto y no hay señal útil. Además, una grilla más chica significa menos memoria y convoluciones más rápidas en todos los pasos siguientes.

```python
imsubimage(imagename=str(completa), outfile=str(salida), box=box, dropdeg=True, overwrite= True)
borrar(completa)
```
- Escribe la región recortada en `salida`. `dropdeg=True` quita ejes degenerados (p. ej. Stokes de longitud 1). El FITS de PHANGS ya es 3D, así que aquí no cambia nada, pero lo deja robusto para otros cubos.
- Se borra la imagen completa: ya no se necesita.

### 4. Eliminar NaN y píxeles enmascarados

```python
ia = image()
ia.open(str(salida))
try:
    ia.replacemaskedpixels(0.0, update=True)
except RuntimeError:
    pass
ia.close()
data= np.nan_to_num(leer_datos(salida), nan=0.0)
```
- `replacemaskedpixels(0.0, update=True)`: pone en 0 los píxeles enmascarados (los NaN originales) y `update=True` **quita la máscara**. Si la imagen no tiene máscara, CASA lanza `RuntimeError` y se ignora.
- `np.nan_to_num(..., nan=0.0)`: segunda red de seguridad por si queda algún NaN en el arreglo. (También convertiría ±∞ en el float más grande, lo que no ocurre en estos cubos.)
- **Por qué importa:** `imsmooth` trata los píxeles enmascarados como "sin dato" y renormaliza el kernel solo con los píxeles válidos. Cerca del borde de la región válida la convolución no reparte el flujo hacia afuera como lo haría el cielo real, y el borde de la galaxia **pierde brillo**. Con 0 la convolución es la física: fuera de la galaxia no hay emisión.
- En NGC 4303 el recorte ya elimina todos los NaN (0 % después del recorte), así que esto es una protección para las otras galaxias o recortes distintos.

### 5. Máscara de señal

```python
if LIMPIAR_RUIDO_NATIVO:
    mascara = mascara_senal(data)
    print(...)
    data = data * mascara
```
- Calcula la máscara de `mascara.py` y deja solo la emisión de CO. Todo lo demás se pone en 0 (ver `mascara.md`).
- En NGC 4303: 2.3 % de los vóxeles y ≈ 83 % del flujo neto. El print muestra el "% del flujo positivo" (≈ 25 %), que subestima lo conservado porque cuenta la parte positiva del ruido.
- Con `LIMPIAR_RUIDO_NATIVO = False` el cubo sigue con su ruido (σ ≈ 0.076 K), y ese ruido viaja amplificado a cada z.

### 6. Escribir y devolver

```python
escribir_datos(salida, data)
print(f"[cargar] NGC{galaxia}: box '{box}' -> forma {data.shape}")
return salida
```
- Sobrescribe la imagen con el cubo limpio y devuelve su ruta (`Path`).
- `main.py` usa esta imagen para:
  - los momentos de referencia "nativo" (resolución de PHANGS, ~150 pc);
  - L′_CO del cubo (K km s⁻¹ pc²), base del flujo esperado a cada z;
  - el punto de partida de `llevar_a_z` para cada redshift.
