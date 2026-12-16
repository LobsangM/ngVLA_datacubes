# Notas: `src/main.py`

Orquestador del pipeline. Para cada galaxia → cada z → cada beam genera el cubo simulado, calcula momentos y métricas, y produce figuras y tablas. Se corre desde `scripts/`:

```
exec(open('src/main.py').read())      # dentro de CASA
../casa_venv/bin/python src/main.py   # con el venv
```

## Flujo completo

```
FITS PHANGS (K, 1.8″)
  └─ cargar_cubo ─────────── recorte + NaN→0 + máscara de señal         [processes/process.py]
       ├─ momentos "nativo" (referencia)                                [momentos/]
       ├─ L′_CO del cubo
       └─ para cada z:
            llevar_a_z ───── T×f_evol/(1+z), θ×D/D_A, ν÷(1+z)            [analysis/redshift.py]
            └─ para cada beam:
                 convolucionar ── beam objetivo + rebin + K→Jy/beam     [analysis/convolucion.py]
                 ├─ FITS "sin_ruido" + momentos sin_ruido
                 ├─ agregar_ruido (si hay σ) → FITS "ruido" + momentos  [analysis/ruido.py]
                 └─ figura_caso + métricas                              [compared/metricas.py]
       └─ figura_resumen + tabla_resumen                                [compared/figuras.py]
```

---

## Preparación

```python
import os, sys
from time import time
import matplotlib
import numpy as np
import astropy.units as u
from casatasks import casalog, exportfits
```
- `time`: medir cuánto tarda cada galaxia y la corrida completa.
- `casalog`: controla el log de CASA. `exportfits`: guarda los cubos en FITS.

```python
BASE = os.getcwd()
if not os.path.isdir(os.path.join(BASE, "src")):
    raise RuntimeError("Correr main.py desde scripts/")
if BASE in sys.path:
    sys.path.remove(BASE)
sys.path.insert(0, BASE)
```
- Todas las rutas (`config.py`) son relativas al directorio actual. Si no se corre desde `scripts/`, fallaría al buscar los datos, así que se detiene con un mensaje claro.
- Pone `scripts/` **primero** en `sys.path`, para que `import src...` encuentre `scripts/src` y no otra carpeta `src` (p. ej. `scripts_claude/src`).

```python
from src import config as cfg
from src.casa_utils import ...
...
from src.compared.figuras import figura_resumen, tabla_resumen
```
- Importa cada paso del pipeline. `cfg.` da acceso a todos los parámetros.

```python
matplotlib.use("Agg")
```
- Backend sin ventanas: las figuras solo se guardan como PNG (necesario en CASA o en un servidor sin pantalla).

```python
for _nombre in list(sys.modules):
    if _nombre == "src" or _nombre.startswith("src."):
        del sys.modules[_nombre]
```
- Python guarda los módulos importados en `sys.modules`. Dentro de una sesión de CASA, un segundo `exec(...)` reutilizaría las versiones viejas aunque se hayan editado los archivos. Borrarlos aquí obliga a que el **siguiente** `exec` los importe de nuevo desde disco.

```python
os.makedirs(os.path.join(BASE, "output", "logs"), exist_ok=True)
casalog.setlogfile(os.path.join(BASE, "output", "logs", "casa.log"))
```
- El log de CASA va a `output/logs/casa.log`, en vez de llenar `scripts/` de archivos `casa-*.log`.

---

## `calcular_momentos(imagen, nombre, carpeta_salida, con_ruido=False)`

```python
r = calcular_mom0(imagen, nombre, carpeta_salida, con_ruido)
r["mom1"] = calcular_mom1(imagen, nombre, carpeta_salida, r["chans"], r["clip"], r["mascara"])
r["mom2"] = calcular_mom2(imagen, nombre, carpeta_salida, r["chans"], r["clip"], r["mascara"])
return r
```
- Une los tres momentos en un dict. M₀ va primero porque define los canales, el recorte y la máscara que usan M₁ y M₂.

---

## `correr_galaxia(galaxia)`

### Cubo nativo y referencia

```python
nativa = cargar_cubo(galaxia)
nativo = calcular_momentos(nativa, f"ngc{galaxia}_nativo", cfg.OUT_MOM / f"ngc{galaxia}" / "nativo")
pixel_nat, beam_nat = leer_pixel(nativa), leer_beam(nativa)[0]
```
- Carga, recorta y limpia el cubo (en K), y calcula los momentos a la resolución de PHANGS (≈ 150 pc). Es la referencia física contra la que se compara todo.
- `con_ruido=False`: el cubo ya está enmascarado (sin ruido), así que los umbrales son relativos al pico.

### Luminosidad de línea L′_CO

```python
pc_por_arcsec = cfg.DISTANCIAS_MPC[galaxia] * 1e6 * u.arcsec.to(u.rad)
v_nat = velocidades_kms(nativa)
Lprima = leer_datos(nativa).sum() * abs(v_nat[1] - v_nat[0]) * (pixel_nat * pc_por_arcsec) ** 2
```
- `pc_por_arcsec` = D[pc] × (1″ en rad) ≈ 82.4 pc/″ a 16.99 Mpc (aproximación de ángulo pequeño).
- **Definición de L′:**

  $$L'_\text{CO} = \int\!\!\int T_b\,dv\,dA = \sum_\text{vóxeles} T_i\;\Delta v\;A_\text{píxel}\quad[\text{K km s}^{-1}\,\text{pc}^2]$$

  con A_píxel = (0.4″ × 82.4 pc/″)² ≈ 1086 pc².
- NGC 4303 (enmascarado): **L′_CO(2-1) ≈ 7.95 × 10⁸ K km s⁻¹ pc²**. Como referencia, con R₂₁ ≈ 0.65 y α_CO = 4.35 M_☉ (K km s⁻¹ pc²)⁻¹, M_mol = α_CO L′(2-1)/R₂₁ ≈ 5 × 10⁹ M_☉ (orden de magnitud; depende de α_CO y R₂₁).
- L′ no depende de la distancia (es intrínseco). Sirve para predecir el flujo a cada z con Solomon et al. (`flujo_esperado_jykms`).

### Bucle z → beam

```python
for z in cfg.REDSHIFTS:
    imagen_z = llevar_a_z(nativa, galaxia, z)
    for beam in cfg.BEAMS:
```
- `llevar_a_z` se hace una vez por z (no depende del beam). La convolución se repite para cada beam partiendo de `imagen_z`.

```python
etiqueta = f"ngc{galaxia}_z{z}_b{beam}"
carpeta_fits = cfg.OUT_FITS / f"ngc{galaxia}" / f"z{z}"
carpeta_mom = cfg.OUT_MOM / f"ngc{galaxia}" / f"z{z}" / f"b{beam}"
```
- Nombres y carpetas ordenados por galaxia/z/beam (p. ej. `ngc4303_z2.0_b0.5`).

```python
sin_ruido_img = convolucionar(imagen_z, galaxia, z, beam)
exportfits(...sin_ruido.fits...)
sin_ruido = calcular_momentos(sin_ruido_img, f"{etiqueta}_sin_ruido", carpeta_mom)
pixel = leer_pixel(sin_ruido_img)
```
- Cubo sin_ruido (Jy/beam) → FITS → momentos. `pixel` es el de la grilla final (después del rebin), necesario para las métricas.

```python
sigma_u = cfg.RUIDO_uJy.get(z, {}).get(beam)
if sigma_u is not None:
    ruido_img = agregar_ruido(sin_ruido_img, galaxia, z, beam, sigma_u * 1e-6)
    exportfits(...ruido.fits...)
    try:
        ruido = calcular_momentos(ruido_img, ..., con_ruido=True)
    except RuntimeError as e:
        print(... NO DETECTADA ...)
    borrar(ruido_img)
```
- `.get(z, {}).get(beam)`: si falta el z o el beam en el diccionario, da `None` en vez de error.
- μJy → Jy (`× 1e-6`).
- `con_ruido=True`: los umbrales se calculan con σ medida.
- Si `canales_linea` no encuentra la línea, se lanza `RuntimeError`. El caso queda como **no detección** (`ruido = None`) y el pipeline sigue. Saber dónde deja de detectarse es en sí un resultado.

```python
borrar(sin_ruido_img)
figura_caso(...)
fila = {"z": z, "beam": beam, "ruido_uJy": np.nan if sigma_u is None else sigma_u}
fila.update(metricas(nativo, sin_ruido, ruido, beam, pixel, factor_evolucion(z) * flujo_esperado_jykms(Lprima, z)))
filas.append(fila)
resultados[(z, beam)] = {"sin_ruido": sin_ruido, "ruido": ruido, "pixel": pixel}
```
- Ya exportados los FITS y calculados los momentos, se borran las imágenes CASA para ahorrar disco.
- **Flujo esperado = f_evol × Solomon(L′, z):** se multiplica por f_evol porque el cubo simulado tiene f_evol veces más gas que el local. El 1/(1+z) de Tolman ya está dentro de la fórmula de Solomon (ver `redshift.md`).
- `resultados` guarda los momentos para la figura resumen y `filas` para la tabla.

```python
borrar(imagen_z)
...
borrar(nativa)
figura_resumen(...)
tabla_resumen(galaxia, filas)
```
- Limpieza y productos finales por galaxia.

---

## `elegir_galaxias(argumentos)`

```python
disponibles = sorted(cfg.DISTANCIAS_MPC)
pedidas = [a.lower().replace("ngc", "") for a in argumentos if not a.startswith("-")]
```
- Galaxias disponibles: las que tienen distancia en `config.py`, en orden numérico (1087, 1300, 1433, 3351, 4303, 4321, 4951).
- Los argumentos de la terminal (`sys.argv[1:]`) que no empiezan con `-` son galaxias. Se ignoran las opciones tipo `--nologger` que CASA puede tener en `sys.argv`. Acepta `4303` o `NGC4303`.
- Sin argumentos → todas, en orden. Con argumentos → solo esas. Si alguna no existe, se detiene antes de empezar y muestra la lista válida.

```
python src/main.py              # las 7 galaxias
python src/main.py 4303         # solo NGC 4303
python src/main.py 4303 1087    # varias
```

## `correr(galaxias)` y ejecución

```python
for carpeta in (cfg.OUT_CASA, cfg.OUT_FITS, cfg.OUT_MOM, cfg.OUT_FIG, cfg.OUT_TAB, cfg.OUT_LOG):
    carpeta.mkdir(parents=True, exist_ok=True)
for galaxia in galaxias:
    correr_galaxia(galaxia)
if cfg.LIMPIAR_TEMPORALES:
    borrar(cfg.OUT_CASA)
```
- Crea las carpetas de salida, procesa cada galaxia y al final borra las imágenes temporales de CASA.

```python
inicio = time()
correr(elegir_galaxias(sys.argv[1:]))
print(f"Tiempo en ejecutarse todo: ...")
```
- El script se ejecuta al cargarlo (sin `if __name__ == "__main__"`), que es lo que se necesita para `exec(...)` en CASA.

## Productos en `output/`

| Carpeta | Archivos |
|---|---|
| `fits/ngcXXXX/zZ/` | `*_sin_ruido.fits`, `*_ruido.fits` (cubos Jy/beam) |
| `momentos/ngcXXXX/...` | `*_mom0.fits`, `*_mom1.fits`, `*_mom2.fits` (nativo, sin_ruido, ruido) |
| `figuras/` | `ngcXXXX/<caso>.png`, `ngcXXXX_resumen_mom1.png` |
| `tablas/` | `ngcXXXX_resumen.csv`, `ngcXXXX_resumen.txt` |
| `logs/` | `casa.log` |
