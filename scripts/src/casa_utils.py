#Funciones de CASA

import shutil
import numpy as np
from casatools import image, quanta

qa = quanta()

def borrar(path):
    shutil.rmtree(str(path), ignore_errors=True)

def a_arcsec(q):
    return qa.convert(q, "arcsec")["value"]

def leer_beam(imagen): #bmaj, bmin, bpa en arcsec, arcsec, grados
    ia = image()
    ia.open(str(imagen))
    b = ia.restoringbeam()
    ia.close()
    return a_arcsec(b["major"]), a_arcsec(b["minor"]), qa.convert(b["positionangle"], "deg")["value"]

def leer_pixel(imagen):   #Tamaño de píxel (valor absoluto) en arcsec.
    ia = image()
    ia.open(str(imagen))
    cs = ia.coordsys()
    inc = cs.increment(type="direction", format="q")["quantity"]
    cs.done()
    ia.close()
    return abs(a_arcsec(inc["*1"]))

def leer_datos(imagen):
    ia = image()
    ia.open(str(imagen))
    data = ia.getchunk(dropdeg=True)
    ia.close()
    return data

def escribir_datos(imagen, data):
    ia = image()
    ia.open(str(imagen))
    ia.putchunk(data.reshape(ia.shape()))
    ia.close()

def copiar(entrada, salida):
    borrar(salida)
    ia = image()
    ia.open(str(entrada))
    out = ia.subimage(outfile=str(salida), overwrite=True)
    out.done()
    ia.close()

def velocidades_kms(imagen):
    ia = image()
    ia.open(str(imagen))
    cs = ia.coordsys()
    nchan = ia.shape()[cs.findaxisbyname("spectral")] if "Spectral" in cs.axiscoordinatetypes() else ia.shape()[2]
    eje = cs.findaxisbyname("spectral")
    pix = cs.referencepixel()["numeric"].copy()
    v = np.empty(nchan)
    for i in range(nchan):
        pix[eje] = i
        mundo = cs.toworld(list(pix), "n")["numeric"]
        v[i] = mundo[eje]
    v = cs.frequencytovelocity(value=v, frequnit="Hz", doppler="radio", velunit="km/s")
    cs.done()
    ia.close()
    return np.asarray(v)