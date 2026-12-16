# Código central: cubos CO(2-1) de PHANGS llevados a z = 1, 2, 4 y
# observados con beams de 0.1", 0.5" y 1" + ruido por canal del ngVLA.

#   dentro de CASA correr:   exec(open('src/main.py').read())


import os
import sys
from time import time
import matplotlib
import numpy as np
import astropy.units as u
from casatasks import casalog, exportfits

#ruta para src
BASE = os.getcwd()
if not os.path.isdir(os.path.join(BASE, "src")):
    raise RuntimeError("Correr main.py desde scripts/")
if BASE in sys.path:
    sys.path.remove(BASE)
sys.path.insert(0, BASE)

from src import config as cfg
from src.casa_utils import borrar, leer_beam, leer_pixel, leer_datos, velocidades_kms
from src.processes.process import cargar_cubo
from src.analysis.redshift import llevar_a_z, factor_evolucion, flujo_esperado_jykms
from src.analysis.convolucion import convolucionar
from src.analysis.ruido import agregar_ruido
from src.momentos.moment0 import calcular_mom0
from src.momentos.moment1 import calcular_mom1
from src.momentos.moment2 import calcular_mom2
from src.compared.metricas import metricas, figura_caso
from src.compared.figuras import figura_resumen, tabla_resumen

#solo figuras
matplotlib.use("Agg")


# eliminar cache
for _nombre in list(sys.modules):
    if _nombre == "src" or _nombre.startswith("src."):
        del sys.modules[_nombre]


# log de CASA
os.makedirs(os.path.join(BASE, "output", "logs"), exist_ok=True)
casalog.setlogfile(os.path.join(BASE, "output", "logs", "casa.log"))



# Momentos 0, 1 y 2 de un cubo, juntos en un dict
def calcular_momentos(imagen, nombre, carpeta_salida, con_ruido=False):
    r = calcular_mom0(imagen, nombre, carpeta_salida, con_ruido)
    r["mom1"] = calcular_mom1(imagen, nombre, carpeta_salida, r["chans"], r["clip"], r["mascara"])
    r["mom2"] = calcular_mom2(imagen, nombre, carpeta_salida, r["chans"], r["clip"], r["mascara"])
    return r



def correr_galaxia(galaxia):
    t0 = time()
    print(f"\n========== Ejecutando NGC{galaxia} ==========")
    nativa = cargar_cubo(galaxia)

    # momentos de referencia
    nativo = calcular_momentos(nativa, f"ngc{galaxia}_nativo",
                               cfg.OUT_MOM / f"ngc{galaxia}" / "nativo")
    pixel_nat, beam_nat = leer_pixel(nativa), leer_beam(nativa)[0]

    # L'CO del cubo (K km/s pc^2) para verificar el flujo a cada z
    pc_por_arcsec = cfg.DISTANCIAS_MPC[galaxia] * 1e6 * u.arcsec.to(u.rad)
    v_nat = velocidades_kms(nativa)
    Lprima = leer_datos(nativa).sum() * abs(v_nat[1] - v_nat[0]) * (pixel_nat * pc_por_arcsec) ** 2
    print(f"[main] L'CO(2-1) del cubo = {Lprima:.3e} K km/s pc^2")

    resultados, filas = {}, []
    for z in cfg.REDSHIFTS:
        imagen_z = llevar_a_z(nativa, galaxia, z)
        for beam in cfg.BEAMS:
            etiqueta = f"ngc{galaxia}_z{z}_b{beam}"
            carpeta_fits = cfg.OUT_FITS / f"ngc{galaxia}" / f"z{z}"
            carpeta_mom = cfg.OUT_MOM / f"ngc{galaxia}" / f"z{z}" / f"b{beam}"
            carpeta_fits.mkdir(parents=True, exist_ok=True)

            # cubo sin ruido: a z y beam dados
            sin_ruido_img = convolucionar(imagen_z, galaxia, z, beam)
            exportfits(imagename=str(sin_ruido_img), fitsimage=str(carpeta_fits / f"{etiqueta}_sin_ruido.fits"),
                       overwrite=True, dropdeg=True)
            sin_ruido = calcular_momentos(sin_ruido_img, f"{etiqueta}_sin_ruido", carpeta_mom)
            pixel = leer_pixel(sin_ruido_img)

            # cubo con ruido del ngVLA (si hay valor en config)
            ruido = None
            sigma_u = cfg.RUIDO_uJy.get(z, {}).get(beam)
            if sigma_u is not None:
                ruido_img = agregar_ruido(sin_ruido_img, galaxia, z, beam, sigma_u * 1e-6)
                exportfits(imagename=str(ruido_img), fitsimage=str(carpeta_fits / f"{etiqueta}_ruido.fits"),
                           overwrite=True, dropdeg=True)
                try:
                    ruido = calcular_momentos(ruido_img, f"{etiqueta}_ruido", carpeta_mom,
                                              con_ruido=True)
                except RuntimeError as e:
                    print(f"[main] {etiqueta}: NO DETECTADA con ruido ({e})")
                borrar(ruido_img)
            else:
                print(f"[main] {etiqueta}: sin valor de ruido en config, solo cubo sin_ruido")
            borrar(sin_ruido_img)

            figura_caso(etiqueta, sin_ruido, ruido, pixel, beam, cfg.OUT_FIG / f"ngc{galaxia}")
            fila = {"z": z, "beam": beam, "ruido_uJy": np.nan if sigma_u is None else sigma_u}
            fila.update(metricas(nativo, sin_ruido, ruido, beam, pixel,
                                 factor_evolucion(z) * flujo_esperado_jykms(Lprima, z)))
            filas.append(fila)
            resultados[(z, beam)] = {"sin_ruido": sin_ruido, "ruido": ruido, "pixel": pixel}
        borrar(imagen_z)

    borrar(nativa)
    for momento in ("mom0", "mom1", "mom2"):
        figura_resumen(galaxia, resultados, cfg.REDSHIFTS, cfg.BEAMS,
                       nativo, pixel_nat, beam_nat, momento)
    tabla_resumen(galaxia, filas)
    print(f"NGC{galaxia} terminada en {time() - t0:.1f} s")


def elegir_galaxias(arg):
    disponibles = sorted(cfg.DISTANCIAS_MPC)
    pedidas = [a.lower().replace("ngc", "") for a in arg if not a.startswith("-")]
    if not pedidas:
        return disponibles
    invalidas = [g for g in pedidas if g not in disponibles]
    if invalidas:
        raise SystemExit(f"Galaxia(s) no reconocida(s): {', '.join(invalidas)}. "
                         f"Disponibles: {', '.join(disponibles)}")
    return pedidas


def correr(galaxias):
    for carpeta in (cfg.OUT_CASA, cfg.OUT_FITS, cfg.OUT_MOM, cfg.OUT_FIG, cfg.OUT_TAB, cfg.OUT_LOG):
        carpeta.mkdir(parents=True, exist_ok=True)
    for galaxia in galaxias:
        correr_galaxia(galaxia)
    if cfg.LIMPIAR_TEMPORALES:
        borrar(cfg.OUT_CASA)


inicio = time()
correr(elegir_galaxias(sys.argv[1:]))
print(f"Tiempo en ejecutarse todo: {time() - inicio:.1f} segundos")
