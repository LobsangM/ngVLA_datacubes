# Figura resumen y tabla resumen de la recuperación de la cinemática
#
#  - figura_resumen: campo de velocidades (mom1), filas = z,
#    columnas = nativo + beams
#  - tabla_resumen: tabla de métricas en CSV y TXT

import numpy as np
import matplotlib.pyplot as plt

from src.config import OUT_FIG, OUT_TAB
from src.compared.metricas import _panel


def figura_resumen(galaxia, resultados, redshifts, beams, nativo, pixel_nativo, beam_nativo):
    """Campo de velocidades (mom1): filas = z, columnas = nativo + beams."""
    fig, axes = plt.subplots(len(redshifts), len(beams) + 1,
                             figsize=(4.2 * (len(beams) + 1), 3.8 * len(redshifts)),
                             squeeze=False)
    vmin, vmax = np.nanpercentile(nativo["mom1"], [2, 98])
    for i, z in enumerate(redshifts):
        _panel(axes[i, 0], nativo["mom1"], "mom1 nativo (PHANGS)", pixel_nativo,
               beam_nativo, "inferno", "km/s", vmin, vmax)
        for j, b in enumerate(beams):
            r = resultados.get((z, b))
            ax = axes[i, j + 1]
            if r is None:
                ax.axis("off")
                continue
            caso = r["ruido"] if r["ruido"] is not None else r["sin_ruido"]
            tipo = "con ruido" if r["ruido"] is not None else "sin ruido"
            _panel(ax, caso["mom1"], f"z={z}, beam={b}\" ({tipo})", r["pixel"], b,
                   "inferno", "km/s", vmin, vmax)
    fig.suptitle(f"NGC{galaxia}: campo de velocidades CO(2-1) vs z y beam")
    fig.tight_layout()
    OUT_FIG.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_FIG / f"ngc{galaxia}_resumen_mom1.png", dpi=130)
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
