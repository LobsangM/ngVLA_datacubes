# Notas: `src/momentos/moment1.py`

Calcula el **momento 1**: la velocidad media de la línea en cada píxel, es decir el **campo de velocidades**.

$$M_1(x,y) = \frac{\sum_i T_i\, v_i}{\sum_i T_i}$$

## Física

- En un disco en rotación, la velocidad en la línea de visión es:

  $$v_\text{los} = v_\text{sys} + v_\text{rot}(R)\,\sin i\,\cos\phi \;(+\ \text{movimientos no circulares})$$

  con i = inclinación y φ = ángulo azimutal en el plano del disco. M₁ muestra el clásico "diagrama de araña": un lado se acerca (azul) y el otro se aleja (rojo).
- NGC 4303 (M61) tiene barra, así que también aparecen movimientos no circulares a lo largo de la barra.
- **Beam smearing:** dentro de un beam grande se mezclan velocidades de lados distintos del gradiente. M₁ se promedia hacia v_sys y el campo se **aplana**, sobre todo en el centro, donde la curva de rotación sube rápido. Esto es lo que mide la métrica `amp_v`.

---

## Código

```python
from src.momentos.moment0 import _momento, _exportar

def calcular_mom1(imagen, nombre, carpeta_salida, chans, clip, mascara):
    out1, m1 = _momento(imagen, 1, chans, clip, nombre)
    m1[~mascara] = np.nan
    _exportar(out1, 1, nombre, carpeta_salida)
    return m1
```
- Reutiliza `_momento` y `_exportar` de `moment0.py`.
- `chans`: mismos canales que M₀ (rango de la línea + margen).
- `clip = [3σ, 10³⁰]`: solo vóxeles con T > 3σ. Es crucial porque M₁ es un cociente:
  - Vóxeles de ruido lejos de la línea, con |vᵢ − v_línea| grande, jalan M₁ hacia el centro del rango de canales.
  - Valores negativos en el denominador pueden hacerlo casi cero y producir velocidades absurdas.
  - El recorte positivo garantiza pesos > 0. A cambio introduce un sesgo leve: en espectros débiles se pierden las alas.
- `m1[~mascara] = np.nan`: fuera de la máscara de M₀ (sin detección significativa) la velocidad no tiene sentido. Se pone NaN para que las métricas (`np.isfinite`) y las figuras la ignoren.
- **Nota:** el FITS exportado es el de CASA, sin la máscara. El NaN se aplica solo al arreglo que se devuelve en memoria (el que usan métricas y figuras).
- Las velocidades son radio, en el marco LSRK, e incluyen v_sys (~1560 km/s en NGC 4303). Para cinemática interna importan las diferencias.
