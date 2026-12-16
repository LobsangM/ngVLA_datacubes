# Notas: `src/momentos/moment2.py`

Calcula el **momento 2**: la dispersión de velocidades de la línea en cada píxel.

$$M_2(x,y) = \sqrt{\frac{\sum_i T_i\,(v_i - M_1)^2}{\sum_i T_i}}$$

Para un perfil gaussiano, M₂ = σ_v (la desviación estándar de la gaussiana; FWHM = 2.355 σ_v).

## Física

M₂ observado combina varias contribuciones (en cuadratura, si todas son aproximadamente gaussianas):

$$\sigma_\text{obs}^2 \approx \sigma_\text{turb}^2 + \sigma_\text{térmica}^2 + \sigma_\text{beam}^2 + \sigma_\text{canal}^2$$

- **σ_turb:** movimientos turbulentos del gas molecular. Es la cantidad física de interés. En discos locales ~5–15 km/s; a z ~ 1–2 se miden 30–50 km/s.
- **σ_térmica:** para CO a 10–20 K, √(kT/m_CO) ≈ 0.06–0.08 km/s. Despreciable.
- **σ_beam (beam smearing):** gradientes de velocidad no resueltos dentro del beam. Mezclar velocidades distintas ensancha la línea. Crece con el beam y es máximo en el centro de la galaxia. Es el efecto principal que este proyecto cuantifica: con beam 1″ (~8 kpc) σ_obs puede crecer muchísimo sin que el gas sea más turbulento.
- **σ_canal:** el ancho de canal (2.54 km/s) equivale a σ ≈ 2.54/√12 ≈ 0.7 km/s. Pequeño.

**Ojo para la interpretación:** la galaxia simulada tiene la σ_turb de NGC 4303 (local). Todo aumento de M₂ en los cubos a z viene del beam (y del ruido), no de una mayor turbulencia.

---

## Código

```python
from src.momentos.moment0 import _momento, _exportar

def calcular_mom2(imagen, nombre, carpeta_salida, chans, clip, mascara):
    out2, m2 = _momento(imagen, 2, chans, clip, nombre)
    m2[~mascara] = np.nan
    _exportar(out2, 2, nombre, carpeta_salida)
    return m2
```
- Misma estructura que `moment1.py`: mismos canales, mismo recorte, misma máscara.
- `clip = [3σ, 10³⁰]`: M₂ es **el momento más sensible al ruido**, porque pondera por (vᵢ − M₁)². Un vóxel de ruido a 100 km/s de la línea pesa (100)² veces más que uno cercano. Sin recorte, el ruido infla M₂ artificialmente. Con el recorte en 3σ hay un sesgo hacia abajo: se cortan las alas débiles de la línea, que son justamente las que llevan la información del ancho.
- `m2[~mascara] = np.nan`: fuera de la detección, M₂ no tiene sentido.
- Igual que en M₁, el FITS exportado no lleva la máscara; el arreglo devuelto sí.
