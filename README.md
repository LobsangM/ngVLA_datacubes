# CO(2-1) de galaxias PHANGS a alto redshift con el ngVLA

Simulación de qué tan bien podría el **ngVLA** (*next generation Very Large Array*) medir la **cinemática del gas molecular** de galaxias tipo Vía Láctea a **z = 1, 2 y 4**. El punto de partida son observaciones reales de galaxias cercanas del survey **PHANGS-ALMA**.

Los cubos CO(2-1) de PHANGS (resolución ≈ 150 pc) se "llevan" a alto redshift: se aplica la cosmología, la evolución del contenido de gas y la atenuación del brillo superficial. Después se observan con los beams y el ruido que tendría el ngVLA en 24 h. Comparando los mapas de momento (intensidad, velocidad y dispersión) antes y después se cuantifica cuánto se recupera de la rotación y la turbulencia, y cuánto pierde el disco por resolución (*beam smearing*) y por sensibilidad.

---

## Pipeline

```
FITS PHANGS-ALMA (K, 1.8″)
  └─ carga, recorte y máscara de señal ───────── quita el ruido nativo del cubo
       └─ para cada z = 1, 2, 4:
            redshift ────── T × f_evol/(1+z) · θ × D/D_A(z) · ν ÷ (1+z)
            └─ para cada beam = 0.1″, 0.5″, 1″:
                 convolución por etapas + regrillado + K → Jy/beam   → cubo "sin_ruido"
                 + ruido térmico del ngVLA (correlacionado al beam)  → cubo "ruido"
                 momentos 0, 1, 2 + métricas + figuras
       └─ figura resumen + tabla de métricas
```

| Paso | Física | Módulo |
|---|---|---|
| Máscara de señal | umbral doble 4σ/2σ estilo PHANGS (σ con MAD de los valores negativos) | `processes/mascara.py` |
| Redshift | distancias D_A y D_L (ΛCDM plano, H₀ = 70, Ω_m = 0.3); evolución μ_gas(z) de Tacconi et al. (2018); atenuación de Tolman T ∝ (1+z)⁻¹ | `analysis/redshift.py` |
| Resolución | convolución gaussiana por etapas con regrillado a 4 px/beam; conversión Rayleigh-Jeans K → Jy/beam a ν_obs | `analysis/convolucion.py` |
| Ruido | ruido gaussiano filtrado al beam, con rms por canal de la calculadora de exposición del ngVLA (24 h) | `analysis/ruido.py` |
| Momentos | selección de canales con línea, M₀ sin recorte, M₁/M₂ con recorte a 3σ y máscara a 4σ_M₀ | `momentos/` |
| Métricas | conservación de flujo (vs. Solomon et al. 1997), tamaño en beams, amplitud de rotación, dispersión, flujo y área recuperados, residuos de velocidad | `compared/` |

---

## Estructura

```
scripts/
├── src/
│   ├── main.py            # orquestador: galaxia → z → beam
│   ├── config.py          # todos los parámetros (z, beams, ruido, umbrales, rutas)
│   ├── casa_utils.py      # lectura/escritura de imágenes CASA
│   ├── processes/         # carga del cubo y máscara de señal
│   ├── analysis/          # redshift, convolución, ruido
│   ├── momentos/          # momentos 0, 1 y 2
│   └── compared/          # métricas, figuras y tablas
├── data_cubes/            # cubos PHANGS-ALMA (no incluidos)
└── output/                # resultados (no incluidos)
scripts_guias/             # scripts de práctica previos (spectral-cube)
guias/                     # guía CASA ↔ spectral-cube
```

---

## Requisitos

- Python ≥ 3.10
- [CASA modular](https://casadocs.readthedocs.io/): `casatools`, `casatasks`, `casadata`
- `numpy`, `astropy`, `matplotlib`

```bash
python -m venv casa_venv
source casa_venv/bin/activate
pip install casatools casatasks casadata numpy astropy matplotlib
```

Probado con casatools/casatasks 6.7.6, astropy 8.0, numpy 2.5 y matplotlib 3.11.

## Datos

Se usan los cubos CO(2-1) públicos de **PHANGS-ALMA** (Leroy et al. 2021), en la combinación `12m+7m+tp` (incluye *total power*, así que recupera todo el flujo). Se descargan de la liberación pública de PHANGS (ver [phangs.org](https://www.phangs.org)) y se colocan en `scripts/data_cubes/` con el nombre:

```
ngcXXXX_12m+7m+tp_co21.fits
```

Galaxias configuradas: NGC 1087, 1300, 1433, 3351, 4303, 4321 y 4951.

## Uso

Desde la carpeta `scripts/`:

```bash
python src/main.py             # todas las galaxias, en orden
python src/main.py 4303        # solo NGC 4303
python src/main.py 4303 1087   # varias
```

Dentro de una sesión de CASA: `exec(open('src/main.py').read())`.

Los parámetros (redshifts, beams, ruido por canal, umbrales, evolución del gas) se cambian en `src/config.py`.

## Resultados

En `scripts/output/`:

| Carpeta | Contenido |
|---|---|
| `fits/` | cubos simulados `*_sin_ruido.fits` y `*_ruido.fits` (Jy/beam) |
| `momentos/` | mapas `*_mom0/1/2.fits` (nativo, sin ruido y con ruido) |
| `figuras/` | figura por caso (momentos sin ruido, con ruido y su diferencia) y figura resumen del campo de velocidades vs. z y beam |
| `tablas/` | métricas por galaxia en CSV y TXT |

## Supuestos y limitaciones

- La galaxia a alto z conserva la morfología y la cinemática de la galaxia local: solo cambia su contenido de gas. Las galaxias reales a z ~ 2 son más turbulentas y grumosas.
- La emisión se escala uniformemente con μ_gas(z), con α_CO y R₂₁ constantes.
- El beam del ngVLA se modela como una gaussiana ideal: no se simula el plano uv (sin lóbulos laterales ni filtrado de escalas grandes).
- La máscara de señal elimina la emisión difusa por debajo de ~2σ del cubo original (≈ 17 % del flujo en NGC 4303).

## Referencias

- Leroy, A. K. et al. 2021, *ApJS*, 257, 43 — PHANGS-ALMA: arcsecond CO(2-1) imaging of nearby star-forming galaxies.
- Tacconi, L. J. et al. 2018, *ApJ*, 853, 179 — PHIBSS: unified scaling relations of gas depletion time and molecular gas fractions.
- Solomon, P. M. et al. 1997, *ApJ*, 478, 144 — luminosidad de línea L′_CO.
- Calculadora de exposición del ngVLA: https://ngect.nrao.edu/
