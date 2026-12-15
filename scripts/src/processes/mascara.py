# Funciones para máscara (quitar ruido de PHANGS)

import numpy as np
from src.config import MASK_SNR_ALTO, MASK_SNR_BAJO
from src.casa_utils import leer_datos, escribir_datos

# Dilatación de 1 vóxel (6 vecinos)
def _vecinos(m):
    d = m.copy()
    d[1:] |= m[:-1]
    d[:-1] |= m[1:]
    d[:, 1:] |= m[:, :-1]
    d[:, :-1] |= m[:, 1:]
    d[:, :, 1:] |= m[:, :, :-1]
    d[:, :, :-1] |= m[:, :, 1:]
    return d


# Mascara de emision real del cubo PHANGS
def mascara_senal(data):
    neg = np.where(data < 0, -data, np.nan)
    sigma = 1.4826 * np.nanmedian(neg, axis=2) #ruido por pixel (x,y)
    sigma = np.where(np.isfinite(sigma) & (sigma > 0), sigma, np.inf)
    snr = data / sigma[:, :, None]

    alto = snr > MASK_SNR_ALTO
    par = alto[:, :, :-1] & alto[:, :, 1:]
    nucleo = np.zeros_like(alto)
    nucleo[:, :, :-1] |= par
    nucleo[:, :, 1:] |= par

    bajo = snr > MASK_SNR_BAJO
    mascara = nucleo
    for _ in range(100):
        nueva = _vecinos(mascara) & bajo
        if nueva.sum() == mascara.sum():
            break
        mascara = nueva
    return mascara


#limpiamos el ruido nativo
# Aplica la mascara_senal() a una imagen de CASA
def limpiar_ruido_nativo(imagen):
    data = leer_datos(imagen)
    mascara = mascara_senal(data)
    print(f"máscara de señal: {mascara.mean() * 100:.2f}% de los vóxeles, "
          f"{data[mascara].sum() / data[data > 0].sum() * 100:.1f}% del flujo positivo")

    escribir_datos(imagen, data*mascara)
    return imagen