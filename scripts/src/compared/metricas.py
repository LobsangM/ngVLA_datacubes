# Paso 6: ¿qué tan bien se recupera la cinemática?
#
# Referencias:
#  - "nativo": momentos del cubo PHANGS original (~100 pc de resolución)
#  - "sin_ruido": cubo a z y beam dados, SIN ruido (efecto puro del beam)
#  - "ruido":  el mismo cubo CON el ruido del ngVLA (lo que se observaría)
#
# Métricas:
#  - D_beams: diámetro equivalente de la región detectada, en beams
#  - amplitud v: (p95 - p5)/2 del momento 1 -> cuánto se aplana el campo
#    de velocidades (beam smearing) respecto al nativo
#  - sigma_v mediana (momento 2) -> cuánto se infla la dispersión
#  - flujo recuperado: suma mom0 (ruido, en máscara) / suma mom0 (sin_ruido)
#  - residuo mom1: mediana y RMS de |v_ruido - v_sin_ruido|

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle


def _amplitud(m1):
    v = m1[np.isfinite(m1)]
    if v.size < 3:
        return np.nan
    return 0.5 * (np.percentile(v, 95) - np.percentile(v, 5))


def _mediana(m):
    v = m[np.isfinite(m)]
    return np.median(v) if v.size else np.nan


def metricas(nativo, sin_ruido, ruido, beam, pixel, sdv_esperado):
    beam_pix = beam / pixel
    area = sin_ruido["mascara"].sum()
    area_beam_pix = np.pi / (4 * np.log(2)) * beam_pix ** 2
    fila = {
        "SdV_esp": sdv_esperado,
        "SdV_sin_ruido": np.nansum(sin_ruido["mom0"]) / area_beam_pix,
        "D_beams": 2 * np.sqrt(area / np.pi) / beam_pix,
        "amp_v_nativo": _amplitud(nativo["mom1"]),
        "amp_v_sin_ruido": _amplitud(sin_ruido["mom1"]),
        "sig_v_nativo": _mediana(nativo["mom2"]),
        "sig_v_sin_ruido": _mediana(sin_ruido["mom2"]),
    }
    if ruido is not None:
        dv = ruido["mom1"] - sin_ruido["mom1"]
        dv = dv[np.isfinite(dv)]
        m0r = np.where(ruido["mascara"], ruido["mom0"], 0.0)
        fila.update({
            "flujo_rec": np.nansum(m0r) / np.nansum(sin_ruido["mom0"]),
            "frac_area": ruido["mascara"].sum() / max(area, 1),
            "amp_v_ruido": _amplitud(ruido["mom1"]),
            "sig_v_ruido": _mediana(ruido["mom2"]),
            "dv_mediana": np.median(np.abs(dv)) if dv.size else np.nan,
            "dv_rms": np.sqrt(np.mean(dv ** 2)) if dv.size else np.nan,
        })
    return fila


def _panel(ax, mapa, titulo, pixel, beam, cmap, etiqueta, vmin=None, vmax=None):
    nx, ny = mapa.shape
    ext = [-nx / 2 * pixel, nx / 2 * pixel, -ny / 2 * pixel, ny / 2 * pixel]
    im = ax.imshow(mapa.T, origin="lower", extent=ext, cmap=cmap, vmin=vmin, vmax=vmax)
    centro = (ext[0] + 0.8 * beam, ext[2] + 0.8 * beam)
    ax.add_patch(Circle(centro, beam / 2, fill=False, ec="w", lw=2.4))
    ax.add_patch(Circle(centro, beam / 2, fill=False, ec="k", lw=1.2))
    ax.set_title(titulo, fontsize=10)
    ax.set_xlabel("arcsec")
    plt.colorbar(im, ax=ax, fraction=0.046, label=etiqueta)


def figura_caso(nombre, sin_ruido, ruido, pixel, beam, carpeta):
    carpeta.mkdir(parents=True, exist_ok=True)
    filas = [("mom0", "Jy/beam km/s", "inferno"),
             ("mom1", "km/s", "inferno"),
             ("mom2", "km/s", "inferno")]
    ncol = 3 if ruido is not None else 1
    fig, axes = plt.subplots(3, ncol, figsize=(5 * ncol, 13), squeeze=False)
    for i, (k, unidad, cmap) in enumerate(filas):
        vmin, vmax = np.nanpercentile(sin_ruido[k], [1, 99])
        _panel(axes[i, 0], sin_ruido[k], f"{k} sin ruido", pixel, beam, cmap, unidad, vmin, vmax)
        if ruido is not None:
            _panel(axes[i, 1], ruido[k], f"{k} con ruido", pixel, beam, cmap, unidad, vmin, vmax)
            d = ruido[k] - sin_ruido[k]
            lim = np.nanpercentile(np.abs(d), 99) if np.isfinite(d).any() else 1.0
            _panel(axes[i, 2], d, f"{k} diferencia (con ruido − sin ruido)", pixel, beam,
                   "bwr", unidad, -lim, lim)
    fig.suptitle(nombre)
    fig.tight_layout()
    fig.savefig(carpeta / f"{nombre}.png", dpi=130)
    plt.close(fig)
