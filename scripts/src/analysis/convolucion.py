# Convolucionar al beam objetivo y regrillar

# Aqui simulamos el beam que vería ngVLA "degradando el beam."
# y lo dejamos en una grilla de píxeles razonable
# Lo haremos por 3 etapas principales: pad, suavizar y rebin

import math
import numpy as np
import astropy.units as u
from casatools import image
from casatasks import imsmooth, imrebin

from src.config import OUT_CASA, FACTOR_ETAPA, PAD_BEAMS, PIX_POR_BEAM
from src.casa_utils import borrar, copiar, leer_beam, leer_pixel, leer_datos, escribir_datos


# Factor S[Jy/beam] = factor * T[K] (Rayleigh-Jeans)
def k_a_jy_por_beam(nu_ghz, bmaj_arcsec, bmin_arcsec):
    area_beam = np.pi * bmaj_arcsec * bmin_arcsec / (4 * np.log(2)) * u.arcsec ** 2
    equiv = u.brightness_temperature(nu_ghz * u.GHz, beam_area=area_beam)
    return (1 * u.K).to_value(u.Jy / u.beam, equivalencies=equiv)


def _pad(entrada, salida, npix):
    borrar(salida)
    ia = image()
    ia.open(str(entrada))
    out = ia.pad(outfile=str(salida), npixels=int(npix), value=0.0,
                 padmask=True, overwrite=True)
    out.done()
    ia.close()


def convolucionar(imagen_z, galaxia, z, beam):
    etiqueta = f"ngc{galaxia}_z{z}_b{beam}"
    actual = imagen_z
    temporales = []

    b_actual = leer_beam(actual)[0]
    p = leer_pixel(actual)
    if b_actual >= beam:
        raise ValueError(f"El beam nativo a z={z} ({b_actual:.3f}\") ya es mayor "
                         f"que el objetivo ({beam}\")")

    etapa = 0
    while b_actual < beam * (1-1e-6):
        etapa += 1
        b_sig = min(beam, FACTOR_ETAPA * b_actual)

        relleno = OUT_CASA / f"{etiqueta}_e{etapa}_pad.image"
        suave = OUT_CASA / f"{etiqueta}_e{etapa}_smooth.image"
        rebin = OUT_CASA / f"{etiqueta}_e{etapa}_rebin.image"
        for t in (relleno, suave, rebin):
            borrar(t)

        _pad(actual, relleno, math.ceil(PAD_BEAMS * b_sig / p))
        imsmooth(imagename=str(relleno), kernel="gauss", targetres=True,
                 major=f"{b_sig}arcsec", minor=f"{b_sig}arcsec", pa="0deg",
                 outfile=str(suave), overwrite=True)

        factor = max(1, int((b_sig / PIX_POR_BEAM) // p))
        if factor > 1:
            imrebin(imagename=str(suave), outfile=str(rebin),
                    factor=[factor, factor], crop=True, overwrite=True)
            siguiente = rebin
        else:
            siguiente = suave

        temporales += [relleno, suave, rebin]
        actual = siguiente
        b_actual = leer_beam(actual)[0]
        p = leer_pixel(actual)
        print(f"[convolucion]{etiqueta} etapa {etapa}: beam {b_actual:.4f}\", "
              f"pixel {p * 1e3:.2f} mas ({b_actual / p:.1f} px/beam)")

    #Resultado final en K por lo que convertimos a Jy/beam
    salida = OUT_CASA / f"{etiqueta}_convertida.image"
    copiar(actual, salida)
    for t in temporales:
        borrar(t)

    ia = image()
    ia.open(str(salida))
    nu_obs = ia.miscinfo()["NU_OBS"] / 1e9
    ia.close()
    bmaj, bmin, _ = leer_beam(salida)
    f = k_a_jy_por_beam(nu_obs, bmaj, bmin)
    escribir_datos(salida, leer_datos(salida) * f)
    ia.open(str(salida))
    ia.setbrightnessunit("Jy/beam")
    ia.close()

    print(f"[convolucion] {etiqueta}: K a Jy/beam (x{f:.3e}), forma {leer_datos(salida).shape}")
    return salida