# vamos a calcular las velocidades
# las cuales servirán para poder hacer la máscara

import warnings
import numpy as np
from astropy.stats import mad_std

from src.processes import cube


# Rango de velocidad de la emisión (estas no cambian)
umbral_snr = 4
min_det = 5
margen = 20.0


v = cube.spectral_axis.value
data = cube.unmasked_data[:].value

with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    sigma_map = mad_std(data, axis=0, ignore_nan=True)
    snr = data / sigma_map


# S/N > umbral en dos canales seguidos
par = (snr[:-1] > umbral_snr) & (snr[1:] > umbral_snr)
det = np.zeros(snr.shape, dtype=bool)
det[:-1] |= par
det[1:] |= par

cuenta = det.sum(axis=(1,2))
con_senal = cuenta >= min_det

#bloque continuo de canales alrededor del canal con mas detecciones
i_max = np.argmax(cuenta)
lo = hi = i_max
while lo > 0 and con_senal[lo - 1]:
    lo -= 1
while hi < len(v) -1 and con_senal[hi + 1]:
    hi += 1



v_ini, v_fin = sorted([v[lo], v[hi]])
v_centro = (v_ini + v_fin)/2
v_min_sug = v_ini - margen
v_max_sug = v_fin + margen
sigma_med = np.nanmedian(sigma_map)

# liberamos los arrays grandes (del tamaño del cubo) que ya no se usan,
# para que los momentos que corren después tengan memoria disponible
del data, snr, par, det

#armamos la variable v_report que se mandará a statistics.py

lines = []
lines.append("")
lines.append("Rango de velocidades de la emisión")
lines.append("")
lines.append(f"Rango del cubo:                       {v.min():.1f}-{v.max():.1f} km/s ({len(v)} canales)")
lines.append(f"Ancho de canal:                       {abs(v[1] - v[0]):.3f} km/s")
lines.append(f"Ruido por canal (mediana):            {sigma_med:.4f} {cube.unit}")
lines.append(f"Emisión detectada:                    {v_ini:.1f} - {v_fin:.1f} km/s")
lines.append(f"Ancho de la emisión:                  {v_fin - v_ini:.1f} km/s")
lines.append(f"Velocidad central:                    {v_centro:.1f} km/s")
lines.append(f"Rango sugerido (±{margen:.0f} km/s):            v_min = {v_min_sug:.0f}, v_max = {v_max_sug:.0f} km/s")

v_report = "\n".join(lines)