# Aqui agregamos el ruido por canal de ngVLA

import numpy as np
from casatools import image

from src.config import OUT_CASA, SEMILLA
from src.casa_utils import copiar, leer_beam, leer_pixel, leer_datos, escribir_datos

# Genera ruido de forma std=sigma
def generar_ruido(forma, sigma, fwhm_pix, semilla=SEMILLA):
    rng = np.random.default_rng(semilla)
    nx , ny , nchan = forma
    blanco = rng.standard_normal((nx, ny, nchan))

    s = fwhm_pix / (2 * np.sqrt(2 * np.log(2)))
    kx = np.fft.fftfreq(nx)[:, None]
    ky = np.fft.fftfreq(ny)[None, :]
    H = np.exp(-2 * (np.pi * s) ** 2 * (kx ** 2 + ky **2))[:, :, None]

    ruido = np.fft.ifft2(np.fft.fft2(blanco, axes=(0,1)) * H, axes=(0,1)).real
    return ruido * (sigma / np.std(ruido))

def agregar_ruido(imagen_convertida, galaxia, z, beam, sigma_jy):
    salida = OUT_CASA / f"ngc{galaxia}_z{z}_b{beam}_ruido.image"
    copiar(imagen_convertida, salida)

    data = leer_datos(salida)
    fwhm_pix = leer_beam(salida)[0] / leer_pixel(salida)
    ruido = generar_ruido(data.shape, sigma_jy, fwhm_pix)
    escribir_datos(salida, data + ruido)

    ia = image()
    ia.open(str(salida))
    info = ia.miscinfo()
    info["RMS_JYB"] = sigma_jy
    ia.setmiscinfo(info)
    ia.close()

    print(f"[ruido] NGC{galaxia} z={z} b={beam}: sigma = {sigma_jy * 1e6:.3f} uJy/beam "
          f"(medido {np.std(ruido) * 1e6:.3f}), beam = {fwhm_pix:.1f} px")
    return salida
