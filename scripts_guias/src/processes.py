# llamar y procesar las imagenes

import astropy.units as u
from spectral_cube import SpectralCube

#Nombre de imagen y rutas
from src.utils import CUBE_PATH, number, RECORTES

# spectral-cube (acepta Path directamente)
cube = SpectralCube.read(CUBE_PATH, format='fits', use_dask=True)

#Convertir a spectral unit
cube = cube.with_spectral_unit(u.km / u.s)
print(f"SpectralCube: {cube}")

#recortar bordes de imagen (a ojo jaja)
# Los límites de cada galaxia están en el diccionario RECORTES de utils.py


def recortar_bordes(cube, x_min, x_max, y_min, y_max):
    """Recorta el cubo espacialmente (se conservan todos los canales)."""
    ny, nx = cube.shape[1:]
    if not (0 <= x_min < x_max <= nx and 0 <= y_min < y_max <= ny):
        raise ValueError(f"Recorte de NGC{number} fuera del cubo: x debe estar "
                         f"en 0..{nx}, y en 0..{ny}. Revisa RECORTES en utils.py")
    # orden de ejes del cubo: (canal, y, x)
    return cube[:, y_min:y_max, x_min:x_max]


forma_original = cube.shape
ny, nx = forma_original[1:]

if number in RECORTES:
    x_min, x_max, y_min, y_max = RECORTES[number]
else:
    # galaxia sin límites definidos: se usa el cubo completo
    x_min, x_max, y_min, y_max = 0, nx, 0, ny
    print(f"AVISO: NGC{number} no está en RECORTES (utils.py), "
          f"se usa el cubo completo sin recortar")

cube = recortar_bordes(cube, x_min, x_max, y_min, y_max)

# El mismo recorte para CASA, que abre el FITS original por su cuenta.
# Formato "x_inicio,y_inicio,x_fin,y_fin" en píxeles; CASA SÍ incluye el final,
# por eso se resta 1.
box_casa = f"{x_min},{y_min},{x_max - 1},{y_max - 1}"

print(f"Recorte NGC{number}: x {x_min}:{x_max}, y {y_min}:{y_max} | "
      f"forma {forma_original} -> {cube.shape} | CASA box = '{box_casa}'")
