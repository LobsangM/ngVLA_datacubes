# Estadística del cubo: CASA vs spectral-cube

import numpy as np
from time import time

from src.processes import cube, box_casa
from src.utils import CUBE_PATH, OUTPUT_COMPARED, number
from src.velocities import v_report

#CASA
from casatools import image, regionmanager

t0 = time()
ia = image()
ia.open(str(CUBE_PATH))
# mismo recorte espacial que spectral-cube (box_casa de processes.py)
rg = regionmanager()
region_box = rg.frombcs(csys=ia.coordsys().torecord(), shape=ia.shape(),
                        box=box_casa)
out = ia.statistics(region=region_box)
ia.done()
ia.close()
t1 = time()
time_casa_cubestats = t1 - t0
print(f"CASA cube statistics time: {time_casa_cubestats} s")


# spectral_cube
t0 = time()
out_sc = cube.statistics()
t1 = time()
time_sc_cubestats = t1 - t0
print(f"SC cube statistics time: {time_sc_cubestats} s")


# comparación
def to_float(val):
    val = getattr(val, 'value', val) #quitamos la unidas de astropy
    return float(np.asarray(val).ravel()[0])


keys = ['npts', 'min', 'max', 'sum', 'sumsq', 'mean', 'sigma', 'rms']
keys = [k for k in keys if k in out and k in out_sc]

lines = []
lines.append(f"Comparación de estadísticas: NGC{number}")
lines.append(f"Cubo: {CUBE_PATH.name}")
lines.append(f"Unidad de brillo (spectral-cube): {cube.unit}")
lines.append("")
lines.append(f"{'stat':<7}{'CASA':>18}{'spectral-cube':>18}{'diferencia':>16}")
lines.append("-" * 59)

for key in keys:
    casa_val = to_float(out[key])
    sc_val = to_float(out_sc[key])
    if casa_val != 0:
        rel = abs(casa_val - sc_val) / abs(casa_val)
    else:
        rel = abs(sc_val)
    lines.append(f"{key:<7}{casa_val:>18.6e}{sc_val:>18.6e}{rel:>16.2e}")

lines.append("")
lines.append(f"Tiempo CASA:          {time_casa_cubestats:.3f} s")
lines.append(f"Tiempo spectral-cube: {time_sc_cubestats:.3f} s")

#aqui va ir todo lo de la velocidad
lines.append(v_report)

report = "\n".join(lines)
print(report)

out_file = OUTPUT_COMPARED / "statistics_comparison.txt"
out_file.write_text(report + "\n", encoding="utf-8")
print(f"\nGuardado en: {out_file}")
