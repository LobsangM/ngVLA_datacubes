
from time import time
import numpy as np
import matplotlib.pyplot as plt

from src.utils import CUBE_PATH, number, OUTPUT_CASA, OUTPUT_SC, OUTPUT_COMPARED
from src.statistics import ia
from src.moment_0 import spatial_mask, masked_cube, region_casa
#Usando CASA

t0 = time()

ia.open(str(CUBE_PATH))
moment2 = ia.moments(moments=2, region=region_casa, drop=True)
ia.done()
ia.close()

t1 = time()
time_casa_moment2 = t1 - t0

print(f"CASA cube moment 2 time: {time_casa_moment2} s")

#Transpondremos los ejes
casa_moment2 = moment2.getchunk()
moment2.done()
moment2.close()

casa_moment2 = casa_moment2.squeeze()
casa_moment2 = casa_moment2.T

casa_moment2[~spatial_mask] = np.nan


# Ahora usando spectral cube

t0 = time()
sc_moment2 = masked_cube.moment2()
t1 = time()

time_sc_moment2 = t1 - t0
print(f"SC cube moment2 time: {time_sc_moment2} s")


# Calculamos el ancho de línea

lwidth_sigma = masked_cube.linewidth_sigma()
lwidth_fwhm = masked_cube.linewidth_fwhm()

# misma definición que CASA: raíz del valor absoluto de la varianza
# (solo para comparar, el mapa que se grafica es lwidth_sigma)
sc_sigma_abs = np.sqrt(np.abs(sc_moment2.value))

# Mapa de CASA por separado
plt.figure(figsize=(7, 6))
plt.title("CASA Moment 2", fontsize=14)
plt.imshow(casa_moment2, origin='lower')
plt.colorbar(label='ancho de línea σ (km/s) ')
plt.savefig(OUTPUT_CASA / "moment2_casa.png", dpi=150, bbox_inches='tight')
plt.close()

# Mapa de spectral cube por separado
plt.figure(figsize=(7, 6))
plt.title("Spectral Cube Moment 2", fontsize=14)
plt.imshow(lwidth_sigma.value, origin='lower')
plt.colorbar(label='ancho de línea σ (km/s)')
plt.savefig(OUTPUT_SC / "moment2_spectral_cube.png", dpi=150, bbox_inches='tight')
plt.close()

# 3 mapas juntos
plt.figure(figsize = (18, 6))
plt.subplot(1, 3, 1)
plt.title("CASA Moment 2", fontsize=14)
plt.imshow(casa_moment2, origin='lower')
plt.colorbar(label='ancho de línea σ (km/s)')

plt.subplot(1, 3, 2)
plt.title("Spectral Cube Moment 2", fontsize=14)
plt.imshow(lwidth_sigma.value, origin='lower')
plt.colorbar()

plt.subplot(1, 3, 3)
plt.title("CASA - Spectral Cube \n difference", fontsize=14)
plt.imshow(casa_moment2 - sc_sigma_abs, origin='lower', cmap='bwr')
plt.colorbar()
plt.savefig(OUTPUT_COMPARED / "moment2_compared.png", dpi=150, bbox_inches='tight')
plt.close()


# diferencia cuantitativa
casa_m2 = np.asarray(casa_moment2, dtype=float)
sc_m2 = np.asarray(sc_sigma_abs, dtype=float)
diff = casa_m2 - sc_m2

# píxeles válidos (los de fuera de la máscara son NaN)
valid = np.isfinite(diff)
d = diff[valid]

# diferencia relativa respecto a CASA
nonzero = valid & (casa_m2 != 0)
rel = np.abs(diff[nonzero]) / np.abs(casa_m2[nonzero])

lines = []
lines.append(f"Diferencia momento 2 (CASA - spectral-cube): NGC{number}")
lines.append(f"Unidad (spectral-cube): {lwidth_sigma.unit}")
lines.append("")
lines.append(f"Forma de los mapas:        {diff.shape}")
lines.append(f"Píxeles válidos:           {d.size} de {diff.size}")
lines.append(f"Diferencia mínima:         {np.min(d):.6e}")
lines.append(f"Diferencia máxima:         {np.max(d):.6e}")
lines.append(f"Diferencia media:          {np.mean(d):.6e}")
lines.append(f"Desviación estándar:       {np.std(d):.6e}")
lines.append(f"RMS de la diferencia:      {np.sqrt(np.mean(d**2)):.6e}")
lines.append(f"Máx |diferencia|:          {np.max(np.abs(d)):.6e}")
lines.append(f"Diferencia relativa media: {np.mean(rel):.2e}")
lines.append(f"Diferencia relativa máx:   {np.max(rel):.2e}")
lines.append("")
lines.append(f"Tiempo CASA momento 2:          {time_casa_moment2:.3f} s")
lines.append(f"Tiempo spectral-cube momento 2: {time_sc_moment2:.3f} s")
lines.append("")
lines.append(f"Ancho de línea - Sigma.      {np.nanmedian(lwidth_sigma.value):.2e} km/s (mediana)")
lines.append(f"Ancho de línea - FWHM.       {np.nanmedian(lwidth_fwhm.value):.2e} km/s (mediana)")

report = "\n".join(lines)
print(report)

out_file = OUTPUT_COMPARED / "moment2_difference.txt"
out_file.write_text(report + "\n", encoding="utf-8")
print(f"\nGuardado en: {out_file}")
