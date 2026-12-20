import csv
from collections import namedtuple
from datetime import datetime

import numpy as np
import matplotlib.pyplot as plt

from biseccion import biseccion

G = 6.674e-20  # Constante de gravitacion (km^3/kg/s^2)
M_L = 7.349e22  # Masa de la luna (kg)
M_T = 5.972e24  # Masa de la tierra (kg)
R_L = 1737.  # Radio de la luna (km)
R_T = 6371.  # Radio de la tierra (km)

ARCHIVO_TELEMETRIA = "artemis.csv"
ARCHIVO_TRAYECTORIAS = "trayectorias_luna.npz"
INICIO_TELEMETRIA = "2026-04-03T05:03:39"

# Segundos que pasan entre el inicio de la orbita lunar simulada y el
# inicio de la telemetria de Orion. Para saber donde esta la luna
# cuando arranca la capsula.
SEGUNDOS_DESFASAJE = 109719
FACTOR_V = 1.05  # se multiplica a la velocidad inicial de la telemetria
DIAS_ORION = 10  # tiempo maximo de simulacion

Orbita = namedtuple("Orbita", ["xs", "ys", "h", "idx_inicio", "n_max"])
CondicionesIniciales = namedtuple("CondicionesIniciales", ["xc_0", "yc_0", "vel_mod"])


# -----------------------------
# Carga de datos

def cargar_orbita_lunar(clave):
    """Lee la orbita lunar guardada por simulacion_orbita_lunar.py"""
    datos = np.load(ARCHIVO_TRAYECTORIAS)
    h = datos["h"]
    return Orbita(
        xs=datos[f"xs_{clave}"],
        ys=datos[f"ys_{clave}"],
        h=h,
        idx_inicio=int(SEGUNDOS_DESFASAJE // h),
        n_max=int(DIAS_ORION * 24 * 3600 / h),
    )


def parsear_linea_telemetria(linea):
    """Devuelve (fecha, x, y, z, vx, vy, vz) de una linea de artemis.csv"""
    columnas = linea.strip().split(";")
    fecha = datetime.strptime(columnas[0].split(",")[0], "%Y-%m-%dT%H:%M:%S")
    valores = [float(c.replace(",", ".")) for c in columnas[1:7]]
    return fecha, *valores


def leer_condiciones_iniciales():
    """Posicion y velocidad inicial de la capsula sacadas de la telemetria"""
    X, Y, Z = 0., 0., 0.
    Vx, Vy, Vz = 0., 0., 0.

    with open(ARCHIVO_TELEMETRIA, "r") as archivo:
        for linea in archivo:
            if INICIO_TELEMETRIA in linea:
                _, X, Y, Z, Vx, Vy, Vz = parsear_linea_telemetria(linea)
                break

    return CondicionesIniciales(
        xc_0=np.sqrt(X ** 2 + Y ** 2 + Z ** 2),
        yc_0=0.,
        vel_mod=np.sqrt(Vx ** 2 + Vy ** 2 + Vz ** 2),
    )


def leer_distancias_reales():
    """Distancia real a la tierra y tiempo en dias desde el inicio, segun la telemetria"""
    distancias_reales = []
    tiempos_reales_dias = []
    t_inicio = None

    with open(ARCHIVO_TELEMETRIA, "r") as archivo:
        for linea in archivo:
            if INICIO_TELEMETRIA in linea or t_inicio is not None:
                t_actual, x_real, y_real, z_real, *_ = parsear_linea_telemetria(linea)

                if t_inicio is None:
                    t_inicio = t_actual
                tiempo_transcurrido_dias = (t_actual - t_inicio).total_seconds() / (24 * 3600)

                dist = np.sqrt(x_real ** 2 + y_real ** 2 + z_real ** 2)
                distancias_reales.append(dist)
                tiempos_reales_dias.append(tiempo_transcurrido_dias)

                # toca la tierra o pasaron 10 dias
                if dist < R_T or tiempo_transcurrido_dias > 10:
                    break

    return distancias_reales, tiempos_reales_dias


# -----------------------------
# Simulacion

def accel_capsula(xc, yc, xL, yL):
    """Aceleracion de la capsula por la gravedad de la tierra y la luna.
    Tambien devuelve la distancia a la luna para chequear colisiones"""
    dT = np.sqrt(xc ** 2 + yc ** 2)
    dL = np.sqrt((xc - xL) ** 2 + (yc - yL) ** 2)
    ax = -G * M_T * xc / dT ** 3 - G * M_L * (xc - xL) / dL ** 3
    ay = -G * M_T * yc / dT ** 3 - G * M_L * (yc - yL) / dL ** 3
    return ax, ay, dL


def simular_vuelo(paso, phi_test, orbita, cond, guardar_datos=False):
    """Simula el vuelo de Orion lanzada con angulo phi_test (en grados).

    paso es la funcion del metodo numerico (Euler o RK2), recibe
    (xc, yc, vxc, vyc, ax, ay, orbita, i_luna) y devuelve el estado siguiente.

    Devuelve 0 si vuelve a la tierra, -1 si choca con la luna y 1 si se pierde"""
    vxc = (cond.vel_mod * FACTOR_V) * np.cos(np.radians(phi_test))
    vyc = (cond.vel_mod * FACTOR_V) * np.sin(np.radians(phi_test))
    xc, yc = cond.xc_0, cond.yc_0

    xs_temp, ys_temp = [], []
    colision_luna = False
    regreso_tierra = False

    for i in range(orbita.n_max):
        i_luna = i + orbita.idx_inicio

        if guardar_datos:
            xs_temp.append(xc)
            ys_temp.append(yc)

        # la aceleracion se calcula aca y no adentro de paso porque
        # tambien necesitamos dL para ver si choco
        ax, ay, dL = accel_capsula(xc, yc, orbita.xs[i_luna], orbita.ys[i_luna])

        if dL < R_L:
            colision_luna = True
            if guardar_datos: print("La cápsula colisionó con la Luna")
            break
        elif np.sqrt(xc ** 2 + yc ** 2) < R_T:
            regreso_tierra = True
            if guardar_datos: print("La cápsula llegó a la atmósfera terrestre")
            break

        xc, yc, vxc, vyc = paso(xc, yc, vxc, vyc, ax, ay, orbita, i_luna)

    if guardar_datos:
        return xs_temp, ys_temp, colision_luna

    if colision_luna:
        return -1
    elif regreso_tierra:
        return 0
    else:
        return 1


# -----------------------------
# Graficos y validacion

def graficar_mision(xs_C, ys_C, colision, orbita, nombre, color, etiqueta_orbita):
    """Grafica la trayectoria de la capsula junto con la orbita lunar"""
    plt.figure(figsize=(10, 8))

    plt.plot(orbita.xs, orbita.ys, label=etiqueta_orbita, linestyle="--", color="lightgray")
    plt.plot(xs_C, ys_C, label=f"Orión ({nombre})", color=color, linewidth=2)

    plt.scatter(0, 0, color="green", s=150, label="Tierra")
    plt.scatter(xs_C[0], ys_C[0], color="white", edgecolor="black", s=80, label="Inicio Orión")
    plt.scatter(xs_C[-1], ys_C[-1], color="red", s=120, marker="X", label="Fin trayectoria Orión")

    if not colision:
        inicio = orbita.idx_inicio
        xs_L_recortado = orbita.xs[inicio: inicio + len(xs_C)]
        ys_L_recortado = orbita.ys[inicio: inicio + len(xs_C)]
        i_enc = np.argmin(np.sqrt((xs_C - xs_L_recortado) ** 2 + (ys_C - ys_L_recortado) ** 2))
        plt.scatter(xs_L_recortado[i_enc], ys_L_recortado[i_enc],
                    label="Luna en encuentro máximo", color="grey", s=100)

    plt.xlabel("x (km)")
    plt.ylabel("y (km)")
    plt.axis("equal")
    plt.grid()
    plt.legend(loc="upper left")
    plt.title(f"Trayectoria de Orión - {nombre}")
    plt.show()


def graficar_validacion(tiempos_reales, distancias_reales, tiempos_sim, distancias_sim, nombre, color):
    """Grafica distancia a la tierra vs tiempo, real y simulada"""
    plt.figure(figsize=(10, 6))
    plt.plot(tiempos_reales, distancias_reales, label="Telemetría NASA", color="blue", linewidth=2)
    plt.plot(tiempos_sim, distancias_sim, label=f"Modelo {nombre}", color=color, linestyle="--", linewidth=2)
    plt.axhline(y=R_T, color="green", linestyle=":", label="Superficie")
    plt.xlabel("Tiempo en vuelo (días)")
    plt.ylabel("Distancia al centro de la Tierra (km)")
    plt.title("Validación del modelo: distancia a la Tierra vs tiempo")
    plt.grid(True)
    plt.legend()
    plt.show()


def validar_modelo(xs_C, ys_C, h, nombre, nombre_csv, color, archivo_salida):
    """Compara la simulacion con la telemetria de la NASA"""
    distancias_reales, tiempos_reales_dias = leer_distancias_reales()

    distancias_sim = np.sqrt(xs_C ** 2 + ys_C ** 2)
    tiempos_sim_dias = np.arange(len(distancias_sim)) * h / (24 * 3600)

    graficar_validacion(tiempos_reales_dias, distancias_reales, tiempos_sim_dias, distancias_sim, nombre, color)

    # Errores
    distancia_max_real = np.max(distancias_reales)
    distancia_max_simulada = np.max(distancias_sim)
    error_abs_dist = abs(distancia_max_simulada - distancia_max_real)
    error_rel_dist = (error_abs_dist / distancia_max_real) * 100

    tiempo_total_real = tiempos_reales_dias[-1]
    tiempo_total_simulado = tiempos_sim_dias[-1]
    error_abs_tiempo = abs(tiempo_total_simulado - tiempo_total_real)
    error_rel_tiempo = (error_abs_tiempo / tiempo_total_real) * 100

    print("-" * 50)
    print(f"Errores contra telemetría NASA ({nombre})")
    print(f"Distancia máxima real: {distancia_max_real:.2f} km")
    print(f"Distancia máxima simulación: {distancia_max_simulada:.2f} km")
    print(f"Error relativo en distancia: {error_rel_dist:.2f} %")
    print("-" * 50)
    print(f"Tiempo en vuelo real: {tiempo_total_real:.2f} días")
    print(f"Tiempo en vuelo simulado: {tiempo_total_simulado:.2f} días")
    print(f"Error relativo en tiempo: {error_rel_tiempo:.2f} %")

    with open(archivo_salida, mode="w", newline="") as archivo:
        escritor = csv.writer(archivo, delimiter=";")
        escritor.writerow(["Metrica", "Telemetria NASA", f"Modelo {nombre_csv}", "Error Relativo (%)"])
        escritor.writerow(["Distancia Maxima (km)", f"{distancia_max_real:.2f}", f"{distancia_max_simulada:.2f}",
                           f"{error_rel_dist:.2f}"])
        escritor.writerow(["Tiempo en Vuelo (dias)", f"{tiempo_total_real:.2f}", f"{tiempo_total_simulado:.2f}",
                           f"{error_rel_tiempo:.2f}"])


# -----------------------------

def ejecutar_mision(paso, clave_orbita, nombre, nombre_csv, color, etiqueta_orbita, archivo_salida):
    """Corre todo: busca el angulo con biseccion, simula con ese angulo, grafica y valida"""
    orbita = cargar_orbita_lunar(clave_orbita)
    cond = leer_condiciones_iniciales()

    angulo_ideal = biseccion(lambda phi: simular_vuelo(paso, phi, orbita, cond),
                             phi_min=42., phi_max=48., tolerancia=0.01)

    xs_list, ys_list, colision_final = simular_vuelo(paso, angulo_ideal, orbita, cond, guardar_datos=True)
    xs_C = np.array(xs_list)
    ys_C = np.array(ys_list)

    graficar_mision(xs_C, ys_C, colision_final, orbita, nombre, color, etiqueta_orbita)
    validar_modelo(xs_C, ys_C, orbita.h, nombre, nombre_csv, color, archivo_salida)
