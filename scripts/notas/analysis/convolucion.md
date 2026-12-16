# Notas: `src/analysis/convolucion.py`

Degrada la resolución del cubo a z (beam ≈ 20 mas) hasta el beam del ngVLA (0.1″, 0.5″ o 1″), lo regrilla a un tamaño de píxel adecuado y convierte K → Jy/beam. El resultado es el cubo **"sin_ruido"**: lo que vería un telescopio perfecto (sin ruido) con esa resolución.

## Física de la convolución

Un telescopio con beam B observa el cielo convolucionado: I_obs = I_cielo ∗ B. Si el cielo ya está convolucionado con un beam θ₁ (el modelo nativo encogido) y se convoluciona con un kernel gaussiano θ_k, el resultado es una gaussiana de:

$$\theta_\text{final}^2 = \theta_1^2 + \theta_k^2 \quad\Rightarrow\quad \theta_k = \sqrt{\theta_\text{obj}^2 - \theta_1^2}$$

`imsmooth` con `targetres=True` calcula θ_k solo: se le da el beam **final** deseado.

**Supuesto implícito:** el beam del ngVLA es una gaussiana limpia. Un interferómetro real tiene lóbulos laterales (*sidelobes*) y filtra escalas grandes. Aquí no se simula la observación en el plano uv (visibilidades, CLEAN); se supone una imagen ideal ya restaurada.

---

## `k_a_jy_por_beam(nu_ghz, bmaj_arcsec, bmin_arcsec)`

```python
area_beam = np.pi * bmaj_arcsec * bmin_arcsec / (4 * np.log(2)) * u.arcsec ** 2
equiv = u.brightness_temperature(nu_ghz * u.GHz, beam_area=area_beam)
return (1 * u.K).to_value(u.Jy / u.beam, equivalencies=equiv)
```
- **Área del beam gaussiano:** integral de una gaussiana 2D de pico 1 con FWHM θ_maj, θ_min: Ω = π θ_maj θ_min/(4 ln 2) ≈ 1.133 θ_maj θ_min.
- **Rayleigh-Jeans** (hν ≪ kT, válido a ~100 GHz y T ≳ 5 K):

  $$S_\nu\,[\text{Jy/beam}] = \frac{2k\nu^2}{c^2}\,T_b\,\Omega_\text{beam}$$

  astropy hace la cuenta con `brightness_temperature`. Devuelve los Jy/beam que corresponden a 1 K.
- Se usa ν_obs (no ν_rest) y el beam final, ambos del marco del observador. La atenuación cosmológica ya entró en T vía 1/(1+z).
- Factor ∝ ν² θ²: a mayor beam, más Jy/beam por K, porque el beam abarca más cielo.

  | z | 0.1″ | 0.5″ | 1.0″ |
  |---|---|---|---|
  | 1 (115.3 GHz) | 1.09 × 10⁻⁴ | 2.72 × 10⁻³ | 1.09 × 10⁻² |
  | 2 (76.8 GHz) | 4.83 × 10⁻⁵ | 1.21 × 10⁻³ | 4.83 × 10⁻³ |
  | 4 (46.1 GHz) | 1.74 × 10⁻⁵ | 4.35 × 10⁻⁴ | 1.74 × 10⁻³ |

  (Jy/beam por K)

---

## `_pad(entrada, salida, npix)`

```python
out = ia.pad(outfile=str(salida), npixels=int(npix), value=0.0, padmask=True, overwrite=True)
```
- Agrega `npix` píxeles con valor 0 a cada lado en x e y (no en canales).
- `padmask=True`: los píxeles agregados son **válidos** (no enmascarados), así `imsmooth` los trata como cielo vacío y no como "sin dato".
- **Por qué:** la convolución esparce la emisión del borde hacia afuera una distancia ~θ. Sin espacio, ese flujo se perdería. Con 3 beams de margen (`PAD_BEAMS`) la cola gaussiana es < 10⁻¹⁰.

---

## `convolucionar(imagen_z, galaxia, z, beam)`

### 1. Estado inicial y verificación

```python
b_actual = leer_beam(actual)[0]
p = leer_pixel(actual)
if b_actual >= beam:
    raise ValueError(...)
```
- No se puede **mejorar** la resolución con una convolución (deconvolucionar requiere información que el modelo no tiene). Si el beam nativo a z ya fuera mayor que el objetivo, el caso no es simulable. Con PHANGS (~20 mas a z ≥ 1) siempre se cumple.

### 2. Bucle por etapas

```python
while b_actual < beam * (1-1e-6):
    etapa += 1
    b_sig = min(beam, FACTOR_ETAPA * b_actual)
```
- En cada etapa el beam crece como máximo ×4 (`FACTOR_ETAPA`), sin pasarse del objetivo.
- `(1 − 1e-6)`: tolerancia numérica, para no hacer una etapa extra por un error de redondeo (0.99999999 < 1).

```python
_pad(actual, relleno, math.ceil(PAD_BEAMS * b_sig / p))
imsmooth(imagename=str(relleno), kernel="gauss", targetres=True,
         major=f"{b_sig}arcsec", minor=f"{b_sig}arcsec", pa="0deg", outfile=str(suave), overwrite=True)
```
- Padding de 3 × b_sig, en píxeles actuales.
- Convolución gaussiana hasta un beam **circular** b_sig. Para imágenes en K (no Jy/beam), CASA normaliza el kernel a suma 1. Así se conserva el brillo superficial medio y ∫T dΩ, que es lo físicamente correcto para una temperatura de brillo.

```python
factor = max(1, int((b_sig / PIX_POR_BEAM) // p))
if factor > 1:
    imrebin(imagename=str(suave), outfile=str(rebin), factor=[factor, factor], crop=True, overwrite=True)
```
- **Regrillado:** se agrupan `factor × factor` píxeles en uno (promedio). El promedio conserva T_b y el flujo. Se elige `factor` para que queden ≥ `PIX_POR_BEAM` (4) píxeles por beam (muestreo Nyquist con margen).
- `crop=True`: si el número de píxeles no es múltiplo de `factor`, se descartan los sobrantes del borde. Solo son ceros del padding.
- **Por qué rebinar:** el cubo a z tiene píxeles de ~4 mas. Llevarlo a 1″ con esa grilla requeriría kernels de ~240 píxeles de FWHM y cubos enormes. Rebinar después de cada etapa mantiene el kernel siempre de ~4–16 píxeles. Al final la grilla es apropiada para el beam observado, como en una imagen real.

Etapas reales para NGC 4303 (beam / píxel después de cada etapa):

| z | 0.1″ | 0.5″ | 1.0″ |
|---|---|---|---|
| 1 | 75 mas → 100 mas, píxel 16.5 mas | 75 → 298 → 500 mas, píxel 66 mas | 75 → 298 → 1000 mas, píxel 198 mas |
| 2 | 71 → 100 mas, píxel 15.7 mas | 71 → 285 → 500 mas, píxel 63 mas | 71 → 285 → 1000 mas, píxel 189 mas |
| 4 | 86 → 100 mas, píxel 19.0 mas | 86 → 344 → 500 mas, píxel 76 mas | 86 → 344 → 1000 mas, píxel 228 mas |

Al final quedan 5–8 píxeles por beam.

```python
temporales += [relleno, suave, rebin]
actual = siguiente
b_actual = leer_beam(actual)[0]
p = leer_pixel(actual)
```
- La salida de una etapa es la entrada de la siguiente. Se lee el beam y el píxel **de la imagen**, no se suponen: así cualquier ajuste de CASA queda registrado.

### 3. Conversión K → Jy/beam

```python
salida = OUT_CASA / f"{etiqueta}_convertida.image"
copiar(actual, salida)
for t in temporales:
    borrar(t)
nu_obs = ia.miscinfo()["NU_OBS"] / 1e9
f = k_a_jy_por_beam(nu_obs, bmaj, bmin)
escribir_datos(salida, leer_datos(salida) * f)
ia.setbrightnessunit("Jy/beam")
```
- Copia el resultado final y borra las imágenes de las etapas.
- Lee ν_obs de los metadatos que escribió `redshift.py` y multiplica todo el cubo por el factor K → Jy/beam del beam **final**.
- Actualiza la unidad en el header. Si no, CASA (`immoments`, `exportfits`) seguiría diciendo K.
- **Por qué Jy/beam:** el ruido del ngVLA (ETC) y las sensibilidades de radio se dan en Jy/beam. Así la señal y el ruido quedan en las mismas unidades.
- Devuelve el cubo "sin_ruido" (Jy/beam).
