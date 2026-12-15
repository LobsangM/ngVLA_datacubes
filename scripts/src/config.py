# config central

import os
from pathlib import Path
from astropy.cosmology import FlatLambdaCDM

#config

GALAXIAS = ["1087"]
REDSHIFTS = [1.0, 2.0, 4.0]
BEAMS = [0.1, 0.5, 1.0]
NU_REST_GHZ = 230.538
COSMO = FlatLambdaCDM(H0=70.0, Om0=0.3)

#Evolución gas molecular con z
APLICAR_EVOLUCION = True
TACCONI = {"A": 0.12, "B": -3.62, "F": 0.66}


# Datos de galaxias
def archivo_cubo(galaxia):
    return DATA_DIR / f"ngc{galaxia}_12m+7m+tp_co21.fits"


# Ruido por canal (descomentar para correr sin ruido)
# RUIDO_uJy = {
#     1.0: {0.1: None, 0.5: None, 1.0: None},
#     2.0: {0.1: None, 0.5: None, 1.0: None},
#     4.0: {0.1: None, 0.5: None, 1.0: None},
# }

# Ruido por canal calculado en la calculadora del ngVLA
RUIDO_uJy = {
    1.0: {0.1: 49.81, 0.5: 120.0, 1.0: 210.0},
    2.0: {0.1: 18.10, 0.5: 32.49, 1.0: 57.58},
    4.0: {0.1: 17.57, 0.5: 24.93, 1.0: 39.50},
}


# Distancias Mpc
DISTANCIAS_MPC = {
    "1087": 15.85,
    "1300": 18.99,
    "1433": 18.63,
    "3351": 9.96,
    "4303": 16.99,
    "4321": 15.21,
    "4951": 15.00,
}

# Recortes de bordes: x_min, x_max, y_min, y_max en píxeles
RECORTES = {
    "1087": (42, 444, 0, 536),
    "1300": (35, 797, 45, 578),
    "1433": (43, 793, 43, 533),
    "3351": (34, 397, 31, 385),
    "4303": (33, 398, 29, 387),
    "4321": (33, 561, 26, 492),
    "4951": (40, 408, 35, 227),
}


# Parámetros numéricos
PIX_POR_BEAM = 4
FACTOR_ETAPA = 4
PAD_BEAMS = 3
SEMILLA = 1234

# Momentos
UMBRAL_SNR = 4
MIN_DET = 3
MARGEN_KMS = 20.0
N_SIGMA_MASK = 4
N_SIGMA_CLIP = 3
FRAC_SIN_RUIDO = 1e-3

# Quitar el ruido propio de PHANGS antes de mover la galaxia a z
LIMPIAR_RUIDO_NATIVO = True
MASK_SNR_ALTO = 4
MASK_SNR_BAJO = 2

# Limpiar archivos temporales
LIMPIAR_TEMPORALES = True



# Rutas
BASE_DIR = Path(os.getcwd())
DATA_DIR = BASE_DIR / "data_cubes"
OUTPUT_DIR = BASE_DIR / "output"
OUT_CASA = OUTPUT_DIR / "casa_images"
OUT_FITS = OUTPUT_DIR / "fits"
OUT_MOM = OUTPUT_DIR / "momentos"
OUT_FIG = OUTPUT_DIR / "figuras"
OUT_TAB = OUTPUT_DIR / "tablas"
OUT_LOG = OUTPUT_DIR / "logs"

