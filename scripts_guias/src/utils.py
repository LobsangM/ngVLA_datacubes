from pathlib import Path

# galaxia a usar
number = "4303"
filename = f"ngc{number}_12m+7m+tp_co21.fits"

# Parámetros de la máscara
n_sigma = 4
mad_a_sigma = 1.4826

# Recorte de bordes (a mano) para cada galaxia
RECORTES = {
    "1087": (42, 444, 0, 536),
    "1300": (35, 797, 45, 578),
    "1433": (43, 793, 43, 533),
    "3351": (34, 397, 31, 385),
    "4303": (33, 398, 29, 387),
    "4321": (33, 561, 26, 492),
    "4951": (40, 408, 35, 227),
}


# Rutas relativas a la ubicación
SCRIPTS_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = SCRIPTS_DIR / "data_cubes"
OUTPUT_DIR = SCRIPTS_DIR / "output"
OUTPUT_CASA = OUTPUT_DIR / "output_casa"
OUTPUT_SC = OUTPUT_DIR / "output_spectral_cube"
OUTPUT_COMPARED = OUTPUT_DIR / "output_compared"

# Ruta completa al cubo
CUBE_PATH = DATA_DIR / filename