# Momento 1 (velocidad media) con CASA (immoments)
#
# Usa los canales de la línea, el umbral (clip) y la máscara espacial
# que calcula calcular_mom0 en moment0.py.

import numpy as np

from src.momentos.moment0 import _momento, _exportar


# Momento 1 con includepix = clip; fuera de la máscara queda en NaN
def calcular_mom1(imagen, nombre, carpeta_salida, chans, clip, mascara):
    out1, m1 = _momento(imagen, 1, chans, clip, nombre)
    m1[~mascara] = np.nan
    _exportar(out1, 1, nombre, carpeta_salida)
    return m1
