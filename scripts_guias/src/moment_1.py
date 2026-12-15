
from time import time
import numpy as np
import matplotlib.pyplot as plt

from src.utils import CUBE_PATH, number, OUTPUT_CASA, OUTPUT_SC, OUTPUT_COMPARED
from src.statistics import ia
from src.moment_0 import spatial_mask, masked_cube, region_casa

# Usando CASA

t0 = time()

ia.open(str(CUBE_PATH))
moment1 = ia.moments(moments=1, region=region_casa, drop=True)
ia.done()
ia.close()

t1 = time()
time_casa_moment1 = t1 - t0
print(f"CASA cube moment 1 time: {time_casa_moment1} s")

#transpondremos los ejes
casa_moment1 = moment1.getchunk()

moment1.done()
moment1.close()

casa_moment1 = casa_moment1.T
casa_moment1[~spatial_mask] = np.nan


# Usando spectral cube

t0 = time()

sc_moment1 = masked_cube.moment1()
t1 = time()

time_sc_moment1 = t1 - t0
print(f"SC cube moment1 time: {time_sc_moment1}")


# Mapa de CASA por separado
plt.figure(figsize=(7, 6))
plt.title("CASA Moment 1", fontsize=14)
plt.imshow(casa_moment1, origin='lower', cmap='bwr')
plt.colorbar(label='velocidad (km/s)')
plt.savefig(OUTPUT_CASA / "moment1_casa.png", dpi=150, bbox_inches='tight')
plt.close()

# Mapa de spectral cube por separado
plt.figure(figsize=(7, 6))
plt.title("Spectral Cube Moment 1", fontsize=14)
plt.imshow(sc_moment1.value, origin='lower', cmap='bwr')
plt.colorbar(label='velocidad (km/s)')
plt.savefig(OUTPUT_SC / "moment1_spectral_cube.png", dpi=150, bbox_inches='tight')
plt.close()

# 3 mapas juntos
plt.figure(figsize = (18, 6))
plt.subplot(1, 3, 1)
plt.title("CASA Moment 1", fontsize=14)
plt.imshow(casa_moment1, origin='lower', cmap='bwr')
plt.colorbar(label='velocidad (km/s)')

plt.subplot(1, 3, 2)
plt.title("Spectral Cube Moment 1", fontsize=14)
plt.imshow(sc_moment1.value, origin='lower', cmap='bwr')
plt.colorbar()

plt.subplot(1, 3, 3)
plt.title("CASA - Spectral Cube \n difference", fontsize=14)
plt.imshow(casa_moment1 - sc_moment1.value, origin='lower', cmap='bwr')
plt.colorbar()
plt.savefig(OUTPUT_COMPARED / "moment1_compared.png", dpi=150, bbox_inches='tight')
plt.close()


# diferencia cuantitativa
casa_m1 = np.asarray(casa_moment1, dtype=float)
sc_m1 = np.asarray(sc_moment1.value, dtype=float)
diff = casa_m1 - sc_m1

# píxeles válidos (los de fuera de la máscara son NaN)
valid = np.isfinite(diff)
d = diff[valid]

# diferencia relativa respecto a CASA
nonzero = valid & (casa_m1 != 0)
rel = np.abs(diff[nonzero]) / np.abs(casa_m1[nonzero])

lines = []
lines.append(f"Diferencia momento 1 (CASA - spectral-cube): NGC{number}")
lines.append(f"Unidad (spectral-cube): {sc_moment1.unit}")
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
lines.append(f"Tiempo CASA momento 1:          {time_casa_moment1:.3f} s")
lines.append(f"Tiempo spectral-cube momento 1: {time_sc_moment1:.3f} s")

report = "\n".join(lines)
print(report)

out_file = OUTPUT_COMPARED / "moment1_difference.txt"
out_file.write_text(report + "\n", encoding="utf-8")
print(f"\nGuardado en: {out_file}")
