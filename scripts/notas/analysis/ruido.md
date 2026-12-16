# Notas: `src/analysis/ruido.py`

Agrega al cubo "sin_ruido" el ruido térmico que tendría una observación del ngVLA. El resultado es el cubo "ruido": lo que realmente se observaría.

## Física del ruido en una imagen interferométrica

- **Origen:** ruido térmico del receptor + atmósfera + cielo (T_sys). En cada visibilidad es gaussiano y de media cero. Su rms sigue la ecuación del radiómetro (ver `config.md` §5).
- **En la imagen:** sigue siendo gaussiano, pero **correlacionado espacialmente**. La imagen es la transformada de Fourier de las visibilidades, y el ruido queda "pintado" con la forma del beam. Los píxeles vecinos (a menos de ~1 beam) no son independientes; el número de muestras independientes es ~N_píxeles/(píxeles por beam).
- **Entre canales:** se supone independiente (cada canal mide un Δν distinto). En la práctica el correlador suele introducir algo de correlación entre canales vecinos (p. ej. por suavizado de Hanning); aquí no se simula.

---

## `generar_ruido(forma, sigma, fwhm_pix, semilla=SEMILLA)`

```python
rng = np.random.default_rng(semilla)
nx , ny , nchan = forma
blanco = rng.standard_normal((nx, ny, nchan))
```
- Generador moderno de numpy con semilla fija (resultados reproducibles).
- `blanco`: ruido **blanco** gaussiano N(0, 1), independiente en cada vóxel.

```python
s = fwhm_pix / (2 * np.sqrt(2 * np.log(2)))
```
- Convierte FWHM → σ de la gaussiana: FWHM = 2√(2 ln 2) σ ≈ 2.355 σ. `s` está en píxeles.

```python
kx = np.fft.fftfreq(nx)[:, None]
ky = np.fft.fftfreq(ny)[None, :]
H = np.exp(-2 * (np.pi * s) ** 2 * (kx ** 2 + ky **2))[:, :, None]
```
- `fftfreq`: frecuencias espaciales de la FFT en ciclos/píxel (−0.5 a 0.5).
- `H`: transformada de Fourier de una gaussiana de ancho σ = s. Si g(x) ∝ exp(−x²/2s²), entonces ĝ(k) = exp(−2π²s²k²). Vale 1 en k = 0 (kernel normalizado a suma 1) y corta las frecuencias altas: es un **filtro pasa-bajos**.
- `[:, :, None]`: el mismo filtro para todos los canales.

```python
ruido = np.fft.ifft2(np.fft.fft2(blanco, axes=(0,1)) * H, axes=(0,1)).real
```
- Convolución por el teorema de convolución: FFT 2D de cada canal → multiplicar por H → FFT inversa. Equivale a convolucionar el ruido blanco con la gaussiana, pero es mucho más rápido (O(N log N)).
- `.real`: la parte imaginaria es solo error numérico (~10⁻¹⁶), porque la entrada y el kernel son reales y simétricos.
- La FFT supone **bordes periódicos**: el ruido de un borde "continúa" en el opuesto. Para ruido no importa (es estadísticamente homogéneo).

```python
return ruido * (sigma / np.std(ruido))
```
- Al suavizar, la varianza del ruido baja (se promedian valores independientes). Se reescala para que el rms final sea exactamente `sigma`: el rms por canal en Jy/beam que da el ETC.

**Detalle a considerar.** Convolucionar ruido blanco con una gaussiana de FWHM θ produce un ruido cuya **función de autocorrelación** tiene FWHM √2 θ (la autocorrelación de una gaussiana es otra gaussiana √2 veces más ancha). En una imagen interferométrica la autocorrelación del ruido tiene la forma del beam sintetizado (θ). Para que coincidan, el kernel debería tener FWHM θ/√2. Con el código actual los "granos" de ruido son ~40 % más grandes que el beam. Eso hace al ruido algo más parecido a una señal extendida y es un poco conservador para la detección.

---

## `agregar_ruido(imagen_convertida, galaxia, z, beam, sigma_jy)`

```python
salida = OUT_CASA / f"ngc{galaxia}_z{z}_b{beam}_ruido.image"
copiar(imagen_convertida, salida)
```
- Copia el cubo sin_ruido (Jy/beam). El original sigue disponible para comparar.

```python
data = leer_datos(salida)
fwhm_pix = leer_beam(salida)[0] / leer_pixel(salida)
ruido = generar_ruido(data.shape, sigma_jy, fwhm_pix)
escribir_datos(salida, data + ruido)
```
- `fwhm_pix`: beam en píxeles de la grilla final (5–8 px según el caso).
- El ruido es **aditivo** e independiente de la señal (térmico). Por eso simplemente se suma.
- `sigma_jy`: viene de `RUIDO_uJy[z][beam] × 10⁻⁶` en `main.py` (μJy → Jy).

```python
info = ia.miscinfo()
info["RMS_JYB"] = sigma_jy
ia.setmiscinfo(info)
```
- Guarda el rms inyectado en los metadatos (se conservan los de `redshift.py`), para trazabilidad.

```python
print(... sigma ..., medido {np.std(ruido)}, beam = {fwhm_pix} px)
return salida
```
- Verifica que el rms medido coincide con el pedido y devuelve la ruta del cubo con ruido.
- **Nota:** se usa la misma semilla para todos los casos z × beam. Los cubos de distinto tamaño tienen realizaciones distintas, pero dos cubos de la misma forma recibirían exactamente el mismo patrón de ruido.
