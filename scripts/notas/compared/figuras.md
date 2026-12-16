# Notas: `src/compared/figuras.py`

Productos finales por galaxia: una **figura resumen** del campo de velocidades a todos los z y beams, y una **tabla resumen** con las métricas.

---

## Imports

```python
import numpy as np
import matplotlib.pyplot as plt
from src.config import OUT_FIG, OUT_TAB
from src.compared.metricas import _panel
```
- `_panel`: reutiliza el mismo estilo de panel que `figura_caso` (ejes en arcsec, beam dibujado).

---

## `figura_resumen(galaxia, resultados, redshifts, beams, nativo, pixel_nativo, beam_nativo)`

```python
fig, axes = plt.subplots(len(redshifts), len(beams) + 1,
                         figsize=(4.2 * (len(beams) + 1), 3.8 * len(redshifts)), squeeze=False)
vmin, vmax = np.nanpercentile(nativo["mom1"], [2, 98])
```
- Cuadrícula de filas = z (3) × columnas = nativo + beams (4).
- `squeeze=False`: `axes` siempre es 2D, aunque haya un solo z o un solo beam.
- **Escala de color fija** = percentiles 2–98 del M₁ **nativo**, para todos los paneles. Es la clave de la figura: si el beam aplana el campo de velocidades, los paneles de beam grande se ven "desteñidos" (colores cerca de v_sys), y la pérdida de amplitud se lee a ojo.

```python
for i, z in enumerate(redshifts):
    _panel(axes[i, 0], nativo["mom1"], "mom1 nativo (PHANGS)", pixel_nativo, beam_nativo, ...)
```
- Primera columna: el M₁ nativo, repetido en cada fila como referencia. Sus ejes están en arcsec **de la galaxia local** (≈ 146″ de lado), mientras que los demás paneles están en arcsec a z (~1–2″). La forma es comparable, pero los ejes no.

```python
for j, b in enumerate(beams):
    r = resultados.get((z, b))
    if r is None:
        ax.axis("off"); continue
    caso = r["ruido"] if r["ruido"] is not None else r["sin_ruido"]
    tipo = "con ruido" if r["ruido"] is not None else "sin ruido"
    _panel(ax, caso["mom1"], f"z={z}, beam={b}\" ({tipo})", r["pixel"], b, ...)
```
- Para cada caso muestra el M₁ **con ruido** (lo observable) si existe. Si no (ruido `None` en `config` o no detección), muestra el cubo sin_ruido y lo indica en el título.
- Caso faltante → panel vacío.

```python
fig.suptitle(...)
fig.tight_layout()
fig.savefig(OUT_FIG / f"ngc{galaxia}_resumen_mom1.png", dpi=130)
plt.close(fig)
```
- `plt.close(fig)`: libera memoria. Importante dentro de bucles, porque matplotlib mantiene las figuras abiertas.

**Qué buscar en la figura:**
- Por fila (z fijo): cómo se degrada la rotación al crecer el beam.
- Por columna (beam fijo): a z = 4 la galaxia es más grande en el cielo que a z = 2 (D_A menor), así que con el mismo beam está **algo mejor resuelta**. Con ruido, en cambio, es más débil.

---

## `tabla_resumen(galaxia, filas)`

```python
claves = []
for f in filas:
    for k in f:
        if k not in claves:
            claves.append(k)
```
- Une las columnas de todas las filas manteniendo el orden de aparición. Las filas sin ruido no tienen las claves `flujo_rec`, `dv_rms`, etc.; así la tabla incluye todas.

```python
csv = [",".join(claves)]
for f in filas:
    csv.append(",".join(f"{f.get(k, '')}" if isinstance(f.get(k), str) else f"{f.get(k, np.nan):.4g}" for k in claves))
(OUT_TAB / f"ngc{galaxia}_resumen.csv").write_text(...)
```
- **CSV** (para analizar con pandas o Excel): números con 4 cifras significativas (`.4g`). Las claves faltantes salen como `nan`.

```python
txt.append("".join(f"{k:>{ancho}}" for k in claves))
... f"{f.get(k, np.nan):>{ancho}.3g}" ...
(OUT_TAB / f"ngc{galaxia}_resumen.txt").write_text(texto + "\n", encoding="utf-8")
print(texto)
```
- **TXT** con columnas alineadas a la derecha (16 caracteres) y 3 cifras significativas, para leer rápido. También se imprime en consola.

Columnas de la tabla: `z`, `beam`, `ruido_uJy` (agregadas por `main.py`) + todas las de `metricas()` (ver `metricas.md`).
