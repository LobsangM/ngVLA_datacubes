# codigo para generar mapas de momentos
from time import time
import astropy.units as u
from src.processes import cube, box_casa
import matplotlib.pyplot as plt
import numpy as np

from src.utils import CUBE_PATH, number, OUTPUT_CASA, OUTPUT_SC, OUTPUT_COMPARED
from src.utils import n_sigma, mad_a_sigma
# rango de velocidad calculado automáticamente para esta galaxia
from src.velocities import v_min_sug as v_min, v_max_sug as v_max
from src.statistics import ia, region_box
from casatools import regionmanager
# Momento 0 - CASA

t0 = time()
ia.open(str(CUBE_PATH))
moment0 = ia.moments(moments=0, region=region_box, drop=True)
ia.done()
ia.close()
t1 = time()

time_casa_moment0 = t1 - t0
print(f"CASA cube moment 0 time: {time_casa_moment0} s")

# transpondremos los ejes
casa_moment0 = moment0.getchunk()
moment0.done()
moment0.close()

casa_moment0 = casa_moment0.T


#Con spectral cube

t0 = time()
sc_moment0 = cube.moment0()
t1 = time()
time_sc_moment0 = t1 - t0
print(f"spectral cube cube moment0 time: {time_sc_moment0} s")


#mapas de momento 0 de spectral cube y CASA

#carpetas de salida
for carpeta in (OUTPUT_CASA, OUTPUT_SC, OUTPUT_COMPARED):
    carpeta.mkdir(parents=True, exist_ok=True)

# Mapa de CASA por separado
plt.figure(figsize=(7, 6))
plt.title("CASA Moment 0", fontsize=14)
plt.imshow(casa_moment0, origin='lower')
plt.colorbar(label='intensidad')
plt.savefig(OUTPUT_CASA / "moment0_casa.png", dpi=150, bbox_inches='tight')
plt.close()

# Mapa de spectral cube por separado
plt.figure(figsize=(7, 6))
plt.title("Spectral Cube Moment 0", fontsize=14)
plt.imshow(sc_moment0.value, origin='lower')
plt.colorbar(label='intensidad')
plt.savefig(OUTPUT_SC / "moment0_spectral_cube.png", dpi=150, bbox_inches='tight')
plt.close()

# 3 mapas juntos
plt.figure(figsize = (18, 6))
plt.subplot(1, 3, 1)
plt.title("CASA Moment 0", fontsize=14)
plt.imshow(casa_moment0, origin='lower')
plt.colorbar(label='intensidad')

plt.subplot(1, 3, 2)
plt.title("Spectral Cube Moment 0", fontsize=14)
plt.imshow(sc_moment0.value, origin='lower')
plt.colorbar()

plt.subplot(1, 3, 3)
plt.title("CASA - Spectral Cube \n difference", fontsize=14)
plt.imshow(casa_moment0 - sc_moment0.value, origin='lower', cmap='bwr')
plt.colorbar()
plt.savefig(OUTPUT_COMPARED / "moment0_compared.png", dpi=150, bbox_inches='tight')
plt.close()


# diferencia cuantitativa
casa_m0 = np.asarray(casa_moment0, dtype=float)
sc_m0 = np.asarray(sc_moment0.value, dtype=float)
diff = casa_m0 - sc_m0

# píxeles válidos
valid = np.isfinite(diff)
d = diff[valid]

# diferencia relativa respecto a CASA
nonzero = valid & (casa_m0 != 0)
rel = np.abs(diff[nonzero]) / np.abs(casa_m0[nonzero])

lines = []
lines.append(f"Diferencia momento 0 (CASA - spectral-cube): NGC{number}")
lines.append(f"Unidad (spectral-cube): {sc_moment0.unit}")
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
lines.append(f"Tiempo CASA momento 0:          {time_casa_moment0:.3f} s")
lines.append(f"Tiempo spectral-cube momento 0: {time_sc_moment0:.3f} s")

report = "\n".join(lines)
print(report)

out_file = OUTPUT_COMPARED / "moment0_difference.txt"
out_file.write_text(report + "\n", encoding="utf-8")
print(f"\nGuardado en: {out_file}")



#ahora haremos una máscara para evitar que el ruido nos afecte tanto

# solo los canales donde está la línea, usando las velocidades ya calculadas
cube_linea = cube.spectral_slab(v_min * u.km / u.s, v_max * u.km / u.s)
m0_linea = cube_linea.moment0()

# Medir el ruido de m0 usando los valores negativos
negativos = m0_linea.value[m0_linea.value < 0]
sigma = mad_a_sigma * np.median(np.abs(negativos))
umbral = n_sigma * sigma * m0_linea.unit
print(f"sigma = {sigma:.2f}, umbral = {umbral:.2f}")

spatial_mask = m0_linea > umbral
masked_cube = cube_linea.with_mask(spatial_mask)

# canales equivalentes para CASA
v_todo = cube.spectral_axis.value
v_slab = cube_linea.spectral_axis.value

i1 = int(np.argmin(np.abs(v_todo - v_slab[0])))
i2 = int(np.argmin(np.abs(v_todo - v_slab[-1])))
chans_casa = f"{min(i1, i2)}~{max(i1, i2)}"

print(f"Canales de la línea: {v_min:.0f}-{v_max:.0f} km/s ")
print(f"CASA chans = {chans_casa}")
print(f"({cube_linea.shape[0]} canales)")


# ia. solo acepta region, que parte del cubo usar
rg = regionmanager()
ia.open(str(CUBE_PATH))
region_casa = rg.frombcs(csys=ia.coordsys().torecord(), shape=ia.shape(),
                         box=box_casa, chans=chans_casa)
ia.done()
ia.close()
