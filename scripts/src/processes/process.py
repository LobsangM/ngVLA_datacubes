# Este archivo sube el cubo en CASA
# realiza el recorte de bordes
# y quita Nan de la máscara

# procesar.py
# 07/12/2026

import numpy as np
from casatasks import importfits, imsubimage
from casatools import image
from src.config import archivo_cubo, RECORTES, OUT_CASA, LIMPIAR_RUIDO_NATIVO
from src.processes.mascara import mascara_senal
from src.casa_utils import borrar, leer_datos, escribir_datos

def cargar_cubo(galaxia):
    fits_in = archivo_cubo(galaxia)
    if not fits_in.exists():
        raise FileNotFoundError(f"No existe {fits_in}")

    completa = OUT_CASA / f"ngc{galaxia}_completa.image"
    salida = OUT_CASA / f"ngc{galaxia}_nativo.image"
    borrar(completa)
    borrar(salida)

    importfits(fitsimage=str(fits_in), imagename=str(completa), overwrite=True)

    # Aqui realizamos el recorte
    if galaxia in RECORTES:
        x_min, x_max, y_min, y_max = RECORTES[galaxia]
        # CASA incluye el píxel final, por eso -1
        box = f"{x_min},{y_min},{x_max - 1},{y_max - 1}"
    else:
        box= ""
        print(f"La galaxia NGC{galaxia} no se le hizo recortes, se usa completo")

    imsubimage(imagename=str(completa), outfile=str(salida), box=box, dropdeg=True, overwrite= True)
    borrar(completa)

    # Borramos los bordes NaN del mosaico, si no se tratan como pixeles normales
    ia = image()
    ia.open(str(salida))
    try:
        ia.replacemaskedpixels(0.0, update=True)
    except RuntimeError:
        pass
    ia.close()
    data= np.nan_to_num(leer_datos(salida), nan=0.0)

    if LIMPIAR_RUIDO_NATIVO:
        mascara = mascara_senal(data)
        print(f"[cargar] máscara de señal: {mascara.mean() * 100:.2f}% de los vóxeles, "
              f"{data[mascara].sum() / data[data > 0].sum() * 100:.1f}% del flujo positivo")
        data = data * mascara

    escribir_datos(salida, data)
    print(f"[cargar] NGC{galaxia}: box '{box}' -> forma {data.shape}")
    return salida