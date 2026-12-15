# Notas explicativas de los códigos

# utils.py

- `mad_a_sigma` es el número que convierte la mediana de |ruido| a sigma gaussiana


# velocities.py

- El umbral `umbral_snr = 4` es el S/N mínimo de un vóxel
- El valor `min_det = 5` es el mínimo de vóxeles detectados para que un canal cuente
- `margen` son los km/s extra a cada lado
- `v` es la velocidad en km/s
- `data` son (canales, y , x)
- `with warnings.catch_warnings():` sirve para los píxeles todo-NaN del borde
- `sigma_map` es el ruido de cada pixel
- `snr` es literal la relación S/N
- S/N > umbral en dos canales seguidos: esto es para distinguir la emisión real de los picos de ruido, esto basado en que una linea real ocupa varios canales, con diferencia del ruido que solo uno.
- `cuenta` son las detecciones por canal
- el bloque completo de `i_max` busca el tramo continuo de canales con señal que contiene el canal mas brillante. Parte de ese canal y se expande hacia los dos lados hasta encontrar un canal sin señal. `i_max` cuenta cuantos vóxeles detectados hay.
- `v_ini, v_fin = sorted([v[lo], v[hi]])` sorted: el eje puede ir decreciendo





# moment_0.py

- `cube_linea = cube.spectral_slab(v_min * u.km / u.s, v_max * u.km / u.s)` y `m0_linea = cube_linea.moment0()` Recortan a los canales de la línea. `spectral_slab` crea un cubo nuevo solo de los canales entre v_min y v_max, que vienen de `velocities.py`. De 246 canales quedan 100
- `m0_linea` es el momento 0 de ese cubo recortado. Es mejor que el momento 0 de toda la banda porque ya no suma los 146 canales que solo tienen ruido

- `negativos = m0_linea.value[m0_linea.value < 0]` ,
`sigma = mad_a_sigma * np.median(np.abs(negativos))` y
`umbral = n_sigma * sigma * m0_linea.unit` , la idea es medir el ruido usando solo los píxeles que sabemos que son ruido. el CO solo emite, asi que su señal siempre es positiva, si es negativo es porque es ruido.
- `rg=regionmanager()` es la función de CASA para crear regiones
