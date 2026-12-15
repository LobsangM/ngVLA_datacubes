# Resumen: guía de spectral-cube para usuarios de CASA

Resumen del notebook `casa_to_spectralcube_guide_es.ipynb` (original de E. Koch, A. Ginsburg y T. Robitaille, [radio-astro-tools/tutorials](https://github.com/radio-astro-tools/tutorials)).

La guía compara, paso a paso, cómo hacer las mismas operaciones sobre un cubo de línea espectral con **CASA** (`casatools` / `casatasks`) y con **spectral-cube** (+ `astropy`), y muestra que los resultados son prácticamente idénticos.

---

## 1. Instalación (lo que funcionó aquí)

`casatools` solo tiene wheels para **Python 3.12 y 3.13** (no 3.14), así que se usa un venv aparte:

```bash
sudo dnf install python3.13
cd ~/EPS
python3.13 -m venv casa_venv
source casa_venv/bin/activate
pip install astropy spectral-cube radio-beam dask aplpy casatools casatasks casadata ipykernel
pip install six ipywidgets   # six: casatasks lo necesita pero no lo declara
python -m ipykernel install --user --name casa_venv --display-name "Python 3.13 (CASA)"
```

En el notebook, elegir el kernel **Python 3.13 (CASA)** y saltar la celda `! pip install` (es para Colab).

Avisos que se pueden ignorar: `SyntaxWarning: invalid escape sequence '\d'` (código interno de CASA) y los `WARN imfit ... K.km/s` (unidades, ver §5.2).

---

## 2. Datos y preparación

- **Datos:** un recorte pequeño de **M33** en la línea **CO(2-1)**, del mosaico de ALMA con el arreglo de 7 m del ACA (proyecto 2019.1.01182.S). Se descarga de Zenodo con `download_file`.
- **CASA:** se usa la *image tool* `ia = image()` (nivel tool) y las tasks `immoments`, `specfit`, `imfit`.
- **spectral-cube:** se lee el cubo con dask habilitado y se pasa el eje espectral a km/s:

```python
cube = SpectralCube.read(filename, format='fits', use_dask=True)
cube = cube.with_spectral_unit(u.km / u.s)
```

Patrón típico en CASA (tool): `ia.open(...)` → operación → `ia.done(); ia.close()`, y `getchunk()` para obtener un array de numpy.

---

## 3. Tabla de equivalencias

| Operación | CASA | spectral-cube |
|---|---|---|
| Estadísticas del cubo | `ia.statistics()` | `cube.statistics()` (solo `DaskSpectralCube`) |
| Momento 0 | `ia.moments(moments=0)` / `immoments(..., moments=0)` | `cube.moment0()` o `cube.moment(order=0)` |
| Momento 1 | `moments=1` | `cube.moment1()` |
| Momento 2 | `moments=2` (**ya es el ancho de línea**, σ) | `cube.moment2()` (**varianza**, unidades²) |
| Ancho de línea σ | `moments=2` | `cube.linewidth_sigma()` |
| Ancho de línea FWHM | — | `cube.linewidth_fwhm()` (= σ·√(8 ln 2) ≈ 2.35σ) |
| Intensidad pico | `moments=8` | `cube.max(axis=0)` |
| Velocidad del pico | `moments=9` | `cube.argmax_world(axis=0)` |
| Rango espectral | `chans='lo~hi'` | `cube.spectral_slab(v1, v2)` |
| Máscara | `mask='"img">0.12'` | `cube.with_mask(cube > 0.12*u.K)` |
| Recorte espacial | `region='box [[...]]'` | slicing: `moment0[y0:y1, x0:x1]` |
| Ajuste espectral | `specfit` | `astropy.modeling` (`Gaussian1D` + `LevMarLSQFitter`) |
| Ajuste espacial | `imfit` | `astropy.modeling` (`Gaussian2D` + `LevMarLSQFitter`) |

---

## 4. Mapas de momentos

**Definiciones:**
- **Momento 0:** intensidad integrada (p. ej. K km/s).
- **Momento 1:** centroide ponderado por intensidad (km/s).
- **Momento 2:** dispersión ponderada por intensidad; su raíz es el ancho de línea.
- **Intensidad pico:** máximo de cada espectro (K o Jy/beam).
- **Velocidad del pico:** posición espectral de ese máximo.

**Puntos clave:**

1. **Ejes transpuestos:** el array que sale de CASA tiene los ejes transpuestos respecto al FITS; hay que hacer `.T` (y `.squeeze()` cuando sobra un eje) para compararlo con spectral-cube.
2. **Momento 0:** idénticos salvo diferencias ~1e-7 (redondeo). Con beams variables por canal: spectral-cube permite variaciones <1% y si no lanza error; CASA convoluciona todo al beam más grande.
3. **Enmascarar:** los momentos de orden alto son muy sensibles al ruido. La guía aplica una máscara espacial simple:
   ```python
   spatial_mask = sc_moment0 > 8 * u.K * u.km / u.s
   masked_cube = cube.with_mask(spatial_mask)
   ```
   (El pico brillante en una esquina es ruido: está en el borde del mosaico, con poca cobertura del primary beam.)
4. **Momento 1:** esencialmente idénticos (ancho de canal 0.7 km/s).
5. **Momento 2 – la diferencia importante:**
   - CASA devuelve directamente σ y además **toma el valor absoluto** de la varianza antes de la raíz.
   - spectral-cube no lo hace: donde la varianza es negativa (por ruido) queda **NaN**.
   - Para reproducir CASA: `np.sqrt(np.abs(sc_moment2.value))`.
   - Pero una varianza negativa indica que **falta enmascarar**; tomar el valor absoluto **sobreestima el ancho de línea**.
   - Restringiendo al rango con señal (−230 a −190 km/s) con `spectral_slab`, el ancho de línea baja **~5 veces**.
6. **Intensidad pico / velocidad del pico:** `moments=8` y `moments=9` en CASA son solo etiquetas (no son “momentos” formales). Se ven dos fuentes brillantes y posiblemente un puente de emisión débil entre ellas.

**Rendimiento:** para este cubo pequeño, CASA y spectral-cube tardan lo mismo.

---

## 5. Ajustes (fitting)

### 5.1 Ajuste espectral (1 gaussiana, píxel `(y, x) = (32, 32)`)

- **CASA:** `specfit(imagename=filename, ngauss=1, box='x,y,x,y', wantreturn=True)`. Devuelve FWHM, que se convierte a σ dividiendo por √(8 ln 2).
- **spectral-cube + astropy:**
  ```python
  spec = cube[:, y, x]
  g_init = models.Gaussian1D(amplitude=1.0*u.K, mean=-210*u.km/u.s, stddev=4.*u.km/u.s)
  g_fit = fitting.LevMarLSQFitter()(g_init, spec.spectral_axis, spec)
  ```
- **Resultado:** idénticos (amplitud ≈ 1.097 K, centro ≈ −211.56 km/s, σ ≈ 4.19 km/s).

### 5.2 Ajuste espacial (gaussiana 2D sobre el momento 0)

- **CASA:** se crea un momento 0 recortado (13 px alrededor de la fuente), enmascarado (>0.12 K) y en el rango −230 a −190 km/s con `immoments(..., mask=, chans=, region=)`, y se ajusta con `imfit`.
  - Se usan las coordenadas en píxeles de la salida y se pasa FWHM → σ.
  - CASA etiqueta la amplitud como “Jy/pix”, pero en realidad está en K km/s (de ahí los `WARN`).
- **spectral-cube + astropy:** mismo momento 0 con `with_mask` + `spectral_slab` + `moment0()`, recorte por slicing, NaN → 0 con peso 0, y ajuste de `models.Gaussian2D` con `LevMarLSQFitter`.
- **Píxeles → unidades angulares:** astropy ajusta en la grilla de píxeles; se convierte con `proj_plane_pixel_scales(wcs.celestial)`:

  $$ \sigma_y^{\rm ang} = \sigma_y \left( \Delta_y^2 \sin^2\theta + \Delta_x^2 \cos^2\theta \right)^{1/2}, \qquad
     \sigma_x^{\rm ang} = \sigma_x \left( \Delta_y^2 \cos^2\theta + \Delta_x^2 \sin^2\theta \right)^{1/2} $$

  `x_stddev`/`y_stddev` son los semiejes de la elipse, **no** los tamaños a lo largo de los ejes x e y. En este dataset 1 px = 1″, así que los valores no cambian.
- **Resultado:** amplitud ≈ 12.868 K km/s en ambos, semiejes ≈ 4.441″ y 3.467″, ángulo de posición ≈ 131.9°. Diferencias en los modelos de solo ~0.25 % del pico.

---

## 6. Conclusiones

- Ambos paquetes producen los mismos mapas de momentos y ajustes; con cubos pequeños el rendimiento es similar.
- Diferencias a recordar: **ejes transpuestos** en la salida de CASA, **momento 2** (σ con valor absoluto en CASA vs. varianza en spectral-cube) y la **conversión FWHM ↔ σ**.
- Con cubos grandes, ambos quedan limitados por la **I/O**; en spectral-cube conviene usar **dask** (`use_dask=True`) para cargar por bloques y en paralelo ([docs de dask en spectral-cube](https://spectral-cube.readthedocs.io/en/latest/dask.html)).
