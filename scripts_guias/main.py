#codigo central

import matplotlib #solo guardar figuras
from time import time

inicio = time()

matplotlib.use("Agg")
import src.processes
import src.velocities
import src.statistics
import src.moment_0
import src.moment_1
import src.moment_2

fin = time()
print(f"Tiempo en ejecutarse todo: {fin - inicio} segundos")