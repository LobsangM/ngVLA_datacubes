# Aqui vamos a simular la galaxia a un redshift z

import numpy as np
import astropy.units as u
from casatools import image, quanta

from src.config import DISTANCIAS_MPC, OUT_CASA, COSMO, NU_REST_GHZ, TACCONI, APLICAR_EVOLUCION
from src.casa_utils import copiar, leer_datos, escribir_datos, leer_beam

qa = quanta()

def nu_obs_ghz(z):
    return NU_REST_GHZ / (1.0 + z)

def factor_evolucion(z):
    if not APLICAR_EVOLUCION:
        return 1.0
    B, F = TACCONI["B"], TACCONI["F"]
    return 10 ** (B * ((np.log10(1 + z) - F)** 2 - F ** 2))


# evolución del gas x atenuación cosmológica
def factor_brillo(z):
    return factor_evolucion(z) / (1.0 + z)


def flujo_esperado_jykms(Lprima, z):
    d_l = COSMO.luminosity_distance(z).to_value(u.Mpc)
    return Lprima * nu_obs_ghz(z) ** 2 * (1 + z) ** 3 / (3.25e7 * d_l ** 2)


def llevar_a_z(imagen_nativa, galaxia, z):
    salida = OUT_CASA / f"ngc{galaxia}_z{z}.image"
    copiar(imagen_nativa, salida)

    # factor que encoge los tamaños angulares
    escala = DISTANCIAS_MPC[galaxia] / COSMO.angular_diameter_distance(z).to_value(u.Mpc)
    f_brillo = factor_brillo(z)

    #brillo
    escribir_datos(salida, leer_datos(salida) * f_brillo)

    ia = image()
    ia.open(str(salida))
    cs = ia.coordsys()

    # tamaños angulares
    inc = cs.increment(type="direction")["numeric"]
    cs.setincrement(value=list(np.asarray(inc)* escala), type="direction")

    # eje espectral al marco observado
    ref = cs.referencevalue(type="spectral")["numeric"]
    inc_s = cs.increment(type="spectral")["numeric"]
    cs.setreferencevalue(value=list(np.asarray(ref) / (1 + z)), type="spectral")
    cs.setincrement(value=list(np.asarray(inc_s) / (1 + z)), type="spectral")
    rest = qa.convert(cs.restfrequency(), "Hz")["value"]
    rest = float(np.atleast_1d(rest)[0])
    cs.setrestfrequency(value=qa.quantity(rest / (1 + z), "Hz"))

    ia.setcoordsys(cs.torecord())
    cs.done()

    bmaj, bmin, bpa = leer_beam(imagen_nativa)
    ia.setrestoringbeam(major=f"{bmaj * escala}arcsec",
                            minor=f"{bmin * escala}arcsec", pa=f"{bpa}deg")
    ia.setmiscinfo({"REDSHIFT": z, "NU_OBS": nu_obs_ghz(z) * 1e9,
                    "F_EVOL": factor_evolucion(z), "F_BRILLO": f_brillo,
                    "GALAXIA": f"NGC{galaxia}"})
    ia.close()

    print(f"[redshift] NGC{galaxia} z={z}: escala angular {escala:.4e}, "
              f"beam nativo -> {bmaj * escala * 1e3:.1f} mas, "
              f"f_evol={factor_evolucion(z):.2f}, f_brillo={f_brillo:.3f}, "
              f"nu_obs={nu_obs_ghz(z):.2f} GHz")
    return salida