# Momento 2 (dispersión de velocidades) con CASA (immoments)
#
# Usa los canales de la línea, el umbral (clip) y la máscara espacial
# que calcula calcular_mom0 en moment0.py.

import numpy as np

from src.momentos.moment0 import _momento, _exportar


# Momento 2 con includepix = clip; fuera de la máscara queda en NaN
def calcular_mom2(imagen, nombre, carpeta_salida, chans, clip, mascara):
    out2, m2 = _momento(imagen, 2, chans, clip, nombre)
    m2[~mascara] = np.nan
    _exportar(out2, 2, nombre, carpeta_salida)
    return m2
