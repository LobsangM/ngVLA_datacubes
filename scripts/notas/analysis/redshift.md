# Notas: `src/analysis/redshift.py`

"Mueve" la galaxia local (NGC 4303, D = 16.99 Mpc) a un redshift z. Cambia tres cosas del cubo:

| Qué | Cómo | Física |
|---|---|---|
| Brillo (T_b) | × f_evol/(1+z) | más gas a alto z + atenuación de Tolman |
| Tamaño angular (píxel y beam) | × D_gal/D_A(z) | distancia de diámetro angular |
| Eje espectral (frecuencias) | ÷ (1+z) | corrimiento al rojo de la línea |

La velocidad del gas, la forma de la galaxia y el número de píxeles **no cambian**: es la misma galaxia vista más lejos y más joven.

---

## Imports y objeto global

```python
import numpy as np
import astropy.units as u
from casatools import image, quanta
from src.config import DISTANCIAS_MPC, OUT_CASA, COSMO, NU_REST_GHZ, TACCONI, APLICAR_EVOLUCION
from src.casa_utils import copiar, leer_datos, escribir_datos, leer_beam

qa = quanta()
```
- `astropy.units`: para pedir las distancias en Mpc (`to_value(u.Mpc)`).
- `qa`: para leer y escribir la frecuencia en reposo como cantidad con unidad.

---

## `nu_obs_ghz(z)`

```python
return NU_REST_GHZ / (1.0 + z)
```
- Definición de redshift: 1 + z = ν_emit/ν_obs = λ_obs/λ_emit. CO(2-1) a z = 1, 2, 4 → 115.27, 76.85, 46.11 GHz.

---

## `factor_evolucion(z)`

```python
if not APLICAR_EVOLUCION:
    return 1.0
B, F = TACCONI["B"], TACCONI["F"]
return 10 ** (B * ((np.log10(1 + z) - F)** 2 - F ** 2))
```
- μ_gas(z)/μ_gas(0) de Tacconi et al. (2018), con M_* y δ_MS fijos:

  $$\frac{\mu(z)}{\mu(0)} = 10^{\,B\,[(\log(1+z)-F)^2 - F^2]}$$

  En z = 0, log(1) = 0 y el exponente es B(F² − F²) = 0 → factor 1, como debe ser.
- Resultado: 12.9 (z = 1), 28.6 (z = 2), 37.3 (z = 4). Detalle en `config.md` §3.

---

## `factor_brillo(z)`

```python
return factor_evolucion(z) / (1.0 + z)
```
- Factor total sobre la temperatura de brillo:
  - **f_evol:** más gas molecular → más emisión de CO. Se supone T_b ∝ Σ_gas, es decir α_CO y la razón R₂₁ constantes, lo cual es una simplificación.
  - **1/(1+z), atenuación de Tolman en T_b:** la intensidad específica cumple I_ν/ν³ = constante a lo largo del rayo (conservación del número de fotones en el espacio de fases). Entonces I_ν,obs = I_ν,emit/(1+z)³. En Rayleigh-Jeans, T_b = c² I_ν/(2kν²):

  $$T_\text{obs} = \frac{c^2}{2k}\frac{I_{\nu,\text{emit}}/(1+z)^3}{\nu_\text{emit}^2/(1+z)^2} = \frac{T_\text{emit}}{1+z}$$

  (En flujo bolométrico la atenuación es (1+z)⁴. En T_b es solo (1+z) porque T_b ya "divide" por ν².)
- Resultado: 6.45, 9.52, 7.45. El pico de NGC 4303 pasa de 4.97 K a 32, 47 y 37 K (antes de convolucionar).

---

## `flujo_esperado_jykms(Lprima, z)`

```python
d_l = COSMO.luminosity_distance(z).to_value(u.Mpc)
return Lprima * nu_obs_ghz(z) ** 2 * (1 + z) ** 3 / (3.25e7 * d_l ** 2)
```
- Relación de **Solomon et al. (1997)** entre luminosidad de línea y flujo integrado:

  $$L'_\text{CO} = 3.25\times10^{7}\; S_\text{CO}\Delta v\;\nu_\text{obs}^{-2}\;D_L^{2}\;(1+z)^{-3}$$

  con L′ en K km s⁻¹ pc², SΔv en Jy km s⁻¹, ν_obs en GHz y D_L en Mpc. Aquí se despeja SΔv.
- **3.25 × 10⁷** = c²/(2k) con las conversiones de unidades (Jy, GHz, Mpc → pc). Viene de la misma relación de Rayleigh-Jeans que la conversión K ↔ Jy.
- Para NGC 4303 enmascarado (L′ = 7.95 × 10⁸ K km s⁻¹ pc²) y multiplicando por f_evol (como hace `main.py`):

  | z | D_L (Mpc) | SΔv esperado |
  |---|---|---|
  | 1 | 6608 | 768 mJy km/s |
  | 2 | 15540 | 461 mJy km/s |
  | 4 | 35852 | 188 mJy km/s |

- **Por qué es una verificación:** como D_L = (1+z)² D_A, el factor (1+z)³/D_L² = 1/[(1+z) D_A²]. Es exactamente lo que hace el pipeline a mano: T × 1/(1+z), área × 1/D_A², conversión K → Jy con ν_obs. Si `SdV_sin_ruido` (medido en el cubo simulado) ≈ `SdV_esp`, se confirma que redshift + convolución + conversión de unidades conservan el flujo.

---

## `llevar_a_z(imagen_nativa, galaxia, z)`

### 1. Copia y factores

```python
salida = OUT_CASA / f"ngc{galaxia}_z{z}.image"
copiar(imagen_nativa, salida)
escala = DISTANCIAS_MPC[galaxia] / COSMO.angular_diameter_distance(z).to_value(u.Mpc)
f_brillo = factor_brillo(z)
```
- Se trabaja sobre una copia: el cubo nativo se reutiliza para los otros z.
- **`escala` = D_gal/D_A(z):** un objeto de tamaño ℓ subtiende θ = ℓ/D. Mismo ℓ, otra distancia → θ_z/θ_local = D_gal/D_A. Vale ≈ 0.0103, 0.0098 y 0.0118 a z = 1, 2, 4, es decir la galaxia se ve ~100× más pequeña.
- Se usa D_gal (distancia real de la galaxia local) en vez de una D_A(z_local). A 17 Mpc la expansión es despreciable y D_A ≈ D_L ≈ D.

### 2. Brillo

```python
escribir_datos(salida, leer_datos(salida) * f_brillo)
```
- Todos los vóxeles se multiplican por el mismo factor. Las unidades siguen siendo K.

### 3. Escala angular

```python
inc = cs.increment(type="direction")["numeric"]
cs.setincrement(value=list(np.asarray(inc)* escala), type="direction")
```
- El píxel pasa de 0.4″ a 0.4″ × escala (≈ 4.1, 3.9, 4.7 mas). Los **datos no se tocan**: el mismo arreglo de 365 × 358 píxeles ahora representa un área ~10⁴ veces menor en el cielo.
- **Física:** el brillo superficial no depende del tamaño angular (salvo Tolman), así que encoger la galaxia es solo reetiquetar las coordenadas. El flujo total sí baja (∝ área angular ∝ 1/D_A²), pero eso aparece al convertir a Jy, que integra T_b sobre el ángulo sólido.

### 4. Eje espectral al marco observado

```python
ref = cs.referencevalue(type="spectral")["numeric"]
inc_s = cs.increment(type="spectral")["numeric"]
cs.setreferencevalue(value=list(np.asarray(ref) / (1 + z)), type="spectral")
cs.setincrement(value=list(np.asarray(inc_s) / (1 + z)), type="spectral")
```
- Frecuencia de referencia y ancho de canal ÷ (1+z). El canal pasa de Δν = 1.95 MHz a 0.98, 0.65, 0.39 MHz. Todo el eje es lineal (ν = ref + (i − i_ref) × inc), así que ajustar estos dos valores corre **todas** las frecuencias.

```python
rest = qa.convert(cs.restfrequency(), "Hz")["value"]
rest = float(np.atleast_1d(rest)[0])
cs.setrestfrequency(value=qa.quantity(rest / (1 + z), "Hz"))
```
- La "frecuencia en reposo" guardada también ÷ (1+z), así queda en 115.27 GHz para z = 1.
- `np.atleast_1d(...)[0]`: CASA puede devolver el valor como número o como lista; esto toma siempre el primer valor como float.
- **Por qué:** con v_radio = c(1 − ν/ν₀), si ν y ν₀ se dividen por lo mismo, **v no cambia**. Las velocidades del cubo a z siguen siendo las del marco de la galaxia (Δv = 2.54 km/s), que es lo que se mide en un espectro de alto z una vez que se toma la frecuencia de la línea redshifteada como referencia.

```python
ia.setcoordsys(cs.torecord())
cs.done()
```
- Escribe el sistema de coordenadas modificado en la imagen.

### 5. Beam y metadatos

```python
bmaj, bmin, bpa = leer_beam(imagen_nativa)
ia.setrestoringbeam(major=f"{bmaj * escala}arcsec", minor=f"{bmin * escala}arcsec", pa=f"{bpa}deg")
```
- El beam de PHANGS (1.813″ ≈ 149 pc) también se encoge. Ahora mide 18.6, 17.8 y 21.5 mas, pero sigue siendo los mismos ~150 pc físicos. Es la **resolución intrínseca del modelo**: el cubo no tiene información en escalas menores. La convolución posterior requiere que el beam objetivo sea mayor (0.1″ ≫ 20 mas ✓).
- El PA no cambia (la orientación en el cielo se conserva).

```python
ia.setmiscinfo({"REDSHIFT": z, "NU_OBS": ..., "F_EVOL": ..., "F_BRILLO": ..., "GALAXIA": ...})
```
- Guarda metadatos en la imagen. `NU_OBS` (Hz) lo lee `convolucion.py` para la conversión K → Jy/beam. Los demás quedan como registro de cómo se generó el cubo.
- Devuelve la ruta de la imagen a z, en K, con el beam nativo encogido.
