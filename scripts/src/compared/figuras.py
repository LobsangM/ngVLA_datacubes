# Figura resumen y tabla resumen de la recuperación de la cinemática
#
#  - figura_resumen: un momento (mom0, mom1 o mom2), filas = z,
#    columnas = nativo + beams; todo en inferno.
#    Se guarda en figuras/ngcXXXX/resumen_mom/
#  - tabla_resumen: tabla de métricas en CSV y TXT

import numpy as np
import matplotlib.pyplot as plt

from src.config import OUT_FIG, OUT_TAB
from src.compared.metricas import _panel


# momento -> (descripción, unidad nativa, unidad a z, escala común a todos los paneles)
#  - mom0: escala propia por panel; el flujo cae varios órdenes con z y el
#    nativo está en K km/s, así que una escala común no se vería
#  - mom1: escala del nativo, para comparar el campo de velocidades directamente
#  - mom2: escala común de todos los paneles, para que se vea cuánto se infla σ
MOMENTOS_RESUMEN = {
    "mom0": ("intensidad integrada", "K km/s", "Jy/beam km/s", None),
    "mom1": ("campo de velocidades", "km/s", "km/s", "nativo"),
    "mom2": ("dispersión de velocidades", "km/s", "km/s", "todos"),
}


def figura_resumen(galaxia, resultados, redshifts, beams, nativo, pixel_nativo, beam_nativo,
                   momento="mom1"):
    """Un momento (mom0, mom1 o mom2): filas = z, columnas = nativo + beams."""
    descripcion, unidad_nat, unidad_z, escala = MOMENTOS_RESUMEN[momento]
    fig, axes = plt.subplots(len(redshifts), len(beams) + 1,
                             figsize=(4.2 * (len(beams) + 1), 3.8 * len(redshifts)),
                             squeeze=False)

    # caso mostrado en cada panel: con ruido si existe, si no sin ruido
    casos = {}
    for clave, r in resultados.items():
        if r["ruido"] is not None:
            casos[clave] = (r["ruido"], "con ruido", r["pixel"])
        else:
            casos[clave] = (r["sin_ruido"], "sin ruido", r["pixel"])

    if escala == "nativo":
        lim = np.nanpercentile(nativo[momento], [2, 98])
    elif escala == "todos":
        valores = [nativo[momento].ravel()] + [c[0][momento].ravel() for c in casos.values()]
        lim = np.nanpercentile(np.concatenate(valores), [2, 98])
    else:
        lim = None

    def _limites(mapa):
        if lim is not None:
            return lim
        if not np.isfinite(mapa).any():
            return None, None
        return np.nanpercentile(mapa, [1, 99])

    for i, z in enumerate(redshifts):
        _panel(axes[i, 0], nativo[momento], f"{momento} nativo (PHANGS)", pixel_nativo,
               beam_nativo, "inferno", unidad_nat, *_limites(nativo[momento]))
        for j, b in enumerate(beams):
            ax = axes[i, j + 1]
            if (z, b) not in casos:
                ax.axis("off")
                continue
            caso, tipo, pixel = casos[(z, b)]
            _panel(ax, caso[momento], f"z={z}, beam={b}\" ({tipo})", pixel, b,
                   "inferno", unidad_z, *_limites(caso[momento]))
    fig.suptitle(f"NGC{galaxia}: {descripcion} CO(2-1) vs z y beam")
    fig.tight_layout()
    carpeta = OUT_FIG / f"ngc{galaxia}" / "resumen_mom"
    carpeta.mkdir(parents=True, exist_ok=True)
    fig.savefig(carpeta / f"ngc{galaxia}_resumen_{momento}.png", dpi=130)
    plt.close(fig)


def tabla_resumen(galaxia, filas):
    OUT_TAB.mkdir(parents=True, exist_ok=True)
    claves = []
    for f in filas:
        for k in f:
            if k not in claves:
                claves.append(k)
    csv = [",".join(claves)]
    for f in filas:
        csv.append(",".join(f"{f.get(k, '')}" if isinstance(f.get(k), str)
                            else f"{f.get(k, np.nan):.4g}" for k in claves))
    (OUT_TAB / f"ngc{galaxia}_resumen.csv").write_text("\n".join(csv) + "\n", encoding="utf-8")

    txt = [f"Recuperación de la cinemática: NGC{galaxia}", ""]
    ancho = 16
    txt.append("".join(f"{k:>{ancho}}" for k in claves))
    for f in filas:
        txt.append("".join(f"{f[k]:>{ancho}}" if isinstance(f.get(k), str)
                           else f"{f.get(k, np.nan):>{ancho}.3g}" for k in claves))
    texto = "\n".join(txt)
    (OUT_TAB / f"ngc{galaxia}_resumen.txt").write_text(texto + "\n", encoding="utf-8")
    print(texto)
