# Momento 0 con CASA (immoments) + utilidades comunes a los 3 momentos
#
# Misma lógica que scripts_guide (velocities.py + moment_0.py), sin spectral-cube:
#  1. sigma por canal: con los valores negativos (el CO solo emite, lo
#     negativo es ruido).
#  2. canales de la línea: S/N > UMBRAL_SNR en dos canales seguidos,
#     bloque continuo alrededor del canal con más detecciones, + margen.
#  3. momento 0 sin recorte de intensidad sobre esos canales.
#  4. máscara espacial: mom0 > N_SIGMA_MASK * sigma_mom0.
#  5. umbral (includepix) para los momentos 1 y 2: > N_SIGMA_CLIP * sigma.
# Si el cubo no tiene ruido (cubo "sin_ruido"), los umbrales se fijan como
# una fracción pequeña (FRAC_SIN_RUIDO) del máximo.

import numpy as np
from casatasks import immoments, exportfits

from src.config import (OUT_CASA, UMBRAL_SNR, MIN_DET, MARGEN_KMS,
                        N_SIGMA_MASK, N_SIGMA_CLIP, FRAC_SIN_RUIDO)
from src.casa_utils import borrar, leer_datos, velocidades_kms

MAD_A_SIGMA = 1.4826


# Sigma por canal a partir de los valores negativos (MAD)
def sigma_por_canal(data):
    neg = data[data < 0]
    if neg.size < 100:
        return 0.0
    return MAD_A_SIGMA * np.median(np.abs(neg))


# Índices (i1, i2) de los canales con emisión, con margen
def canales_linea(data, v, sigma):
    umbral = UMBRAL_SNR * sigma if sigma > 0 else FRAC_SIN_RUIDO * np.nanmax(data)
    sobre = data > umbral
    par = sobre[:, :, :-1] & sobre[:, :, 1:]
    det = np.zeros_like(sobre)
    det[:, :, :-1] |= par
    det[:, :, 1:] |= par
    cuenta = det.sum(axis=(0, 1))
    con_senal = cuenta >= MIN_DET
    if not con_senal.any():
        raise RuntimeError("No se detectó la línea en ningún canal")

    i_max = int(np.argmax(cuenta))
    lo = hi = i_max
    while lo > 0 and con_senal[lo - 1]:
        lo -= 1
    while hi < len(v) - 1 and con_senal[hi + 1]:
        hi += 1

    dv = abs(v[1] - v[0])
    m = int(np.ceil(MARGEN_KMS / dv))
    return max(0, lo - m), min(len(v) - 1, hi + m), dv


# Corre immoments para el momento n y devuelve (imagen CASA, mapa x,y)
def _momento(imagen, n, chans, includepix, nombre):
    out = OUT_CASA / f"{nombre}_mom{n}.image"
    borrar(out)
    immoments(imagename=str(imagen), moments=[n], chans=chans,
              includepix=includepix, outfile=str(out))
    mapa = np.squeeze(leer_datos(out)).astype(float)
    return out, mapa


# Exporta la imagen CASA del momento n a FITS y borra la imagen CASA
def _exportar(out, n, nombre, carpeta_salida):
    carpeta_salida.mkdir(parents=True, exist_ok=True)
    exportfits(imagename=str(out), fitsimage=str(carpeta_salida / f"{nombre}_mom{n}.fits"),
               overwrite=True, dropdeg=True)
    borrar(out)


# Momento 0, máscara espacial y umbral para los momentos 1 y 2
def calcular_mom0(imagen, nombre, carpeta_salida, con_ruido=False):
    """Devuelve dict con mom0, máscara, clip (includepix de mom1/mom2) y metadatos."""
    data = leer_datos(imagen)
    v = velocidades_kms(imagen)
    sigma = sigma_por_canal(data) if con_ruido else 0.0
    i1, i2, dv = canales_linea(data, v, sigma)
    nchan = i2 - i1 + 1
    chans = f"{i1}~{i2}"

    out0, m0 = _momento(imagen, 0, chans, -1, nombre)

    if sigma > 0:
        sigma_m0 = sigma * dv * np.sqrt(nchan)
        mascara = m0 > N_SIGMA_MASK * sigma_m0
        clip = [N_SIGMA_CLIP * sigma, 1e30]
    else:
        sigma_m0 = 0.0
        mascara = m0 > FRAC_SIN_RUIDO * np.nanmax(m0)
        clip = [FRAC_SIN_RUIDO * np.nanmax(data), 1e30]

    _exportar(out0, 0, nombre, carpeta_salida)

    v1, v2 = sorted([v[i1], v[i2]])
    print(f"[momentos] {nombre}: canales {chans} ({v1:.0f} a {v2:.0f} km/s), "
          f"sigma canal = {sigma:.3e}, píxeles en máscara = {mascara.sum()}")
    return {"mom0": m0, "mascara": mascara, "clip": clip,
            "sigma": sigma, "sigma_m0": sigma_m0, "chans": chans,
            "v_rango": (v1, v2), "dv": dv}
