# Resumen: KinMS y KinMS_fitter

## Qué es
- **KinMS** genera cubos simulados de un disco de gas a partir de parámetros físicos: perfil de brillo, curva de rotación, inclinación, PA, dispersión y beam.
- **KinMS_fitter** ajusta esos modelos a un cubo FITS (con minimización o MCMC) y devuelve los parámetros con sus errores.
- **Por qué usarlo:** el modelo pasa por el mismo beam que los datos, así que el ajuste no queda sesgado por el beam smearing (mom1 aplanado, mom2 inflado).

## Notebooks de esta carpeta
| Notebook | Qué enseña |
|---|---|
| `kinms_guia_es.ipynb` | Disco de prueba: momentos, diagrama PV, efecto del beam y de la inclinación, ruido y FITS |
| `KinMSpy_tutorial_es.ipynb` | Ajuste hecho a mano: KinMS + GAStimator + astropy (sin spectral-cube) |
| `KinMS_fitter_tutorial_es.ipynb` | Ajuste automático y perfiles de velocidad (arcotangente, NFW, Sérsic...) |
| `KinMS+skySampler_es.ipynb` | Usar el mom0 observado como distribución de flujo y ajustar solo la cinemática |

## Cosas clave
- Usar `fixSeed=True` al ajustar, para que el mismo modelo dé siempre el mismo cubo.
- Pasar el beam como `[bmaj, bmin, bpa]`.
- Fijar el flujo total, o acotarlo con un prior estrecho.
- Para que los errores no salgan irrealmente pequeños, multiplicar el RMS por (2N)^¼. `kinms_fitter` ya lo hace.
- `nrings` ≈ número de beams a lo ancho de la galaxia (nuestro `D_beams`). Con pocos beams, usar una arcotangente.
- Recortar el cubo cerca de la señal, idealmente a tamaños 2^n, para que el ajuste sea más rápido.

## Para nuestros cubos
- El eje espectral está en frecuencia, con `RESTFRQ` = 230.538/(1+z) GHz. Pasar ese valor como `restfreq`; así cada canal queda en ≈2.54 km/s en reposo.
- `kinms_fitter` usa spectral-cube por dentro. Hay que confirmar con el asesor si eso está bien. Si no, ajustar con KinMS + GAStimator.
- Usar la inclinación y el PA de Lang et al. 2020 como valores de referencia.

## Plan
1. Aprender con el disco de prueba (ya está hecho en la guía).
2. Ajustar el disco de prueba con ruido, cuyos parámetros conocemos.
3. Ajustar los cubos PHANGS simulados, empezando por NGC4303 a z=2 con beam 0.5".
4. Pasar a DysmalPy para modelos de masa (disco, bulbo y halo).

## Referencias
- Davis et al. 2013, MNRAS 429, 534 (KinMS)
- Di Teodoro & Fraternali 2015, MNRAS 451, 3021 (ajuste 3D y beam smearing)
- Lang et al. 2020, ApJ 897, 122 (cinemática de PHANGS en CO)
- Smith et al. 2019, MNRAS 485, 4359 (corrección de errores)
- Repositorio: https://github.com/TimothyADavis/KinMS_fitter
