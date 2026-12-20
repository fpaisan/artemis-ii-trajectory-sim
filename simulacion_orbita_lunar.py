import csv
import os

import numpy as np
import matplotlib.pyplot as plt

# Constantes
G = 6.674e-20
M_T = 5.972e24

# Datos de la NASA
NASA_RP = 363393.
NASA_RA = 405400.
NASA_VMAX = 1.076
NASA_VMIN = 0.964

# Condiciones iniciales (perigeo): (x, y, vx, vy)
ESTADO_INICIAL = (NASA_RP, 0., 0., NASA_VMAX)

# Tiempo de simulacion
H = 30                  # segundos
DIAS = 28

ARCHIVO_CSV = "resultados_simulacion_orbita.csv"
ARCHIVO_TRAYECTORIAS = "trayectorias_luna.npz"


# -----------------------------
# Fisica y metodos numericos

def accel(x, y):
    """Calcula la aceleracion gravitatoria dadas unas coordenadas de posicion"""
    r = np.sqrt(x ** 2 + y ** 2)
    ax = -G * M_T * x / r ** 3
    ay = -G * M_T * y / r ** 3
    return ax, ay


def paso_euler(x, y, vx, vy, h):
    """Avanza un paso con Euler explicito"""
    ax, ay = accel(x, y)
    return x + h * vx, y + h * vy, vx + h * ax, vy + h * ay


def paso_rk2(x, y, vx, vy, h):
    """Avanza un paso con RK-2 (punto medio)"""
    ax1, ay1 = accel(x, y)

    # Punto medio
    x_mid = x + vx * (h / 2)
    y_mid = y + vy * (h / 2)
    vx_mid = vx + ax1 * (h / 2)
    vy_mid = vy + ay1 * (h / 2)

    # Aceleracion en el punto medio
    ax2, ay2 = accel(x_mid, y_mid)

    return x + h * vx_mid, y + h * vy_mid, vx + h * ax2, vy + h * ay2


def paso_rk4(x, y, vx, vy, h):
    """Avanza un paso con RK4"""
    # k_x, k_y son derivadas de la posicion (o sea velocidades) y
    # k_vx, k_vy derivadas de la velocidad (aceleraciones)
    # Paso 1
    k1_vx, k1_vy = accel(x, y)
    k1_x, k1_y = vx, vy

    # Paso 2
    k2_vx, k2_vy = accel(x + h * k1_x / 2, y + h * k1_y / 2)
    k2_x = vx + h * k1_vx / 2
    k2_y = vy + h * k1_vy / 2

    # Paso 3
    k3_vx, k3_vy = accel(x + h * k2_x / 2, y + h * k2_y / 2)
    k3_x = vx + h * k2_vx / 2
    k3_y = vy + h * k2_vy / 2

    # Paso 4
    k4_vx, k4_vy = accel(x + h * k3_x, y + h * k3_y)
    k4_x = vx + h * k3_vx
    k4_y = vy + h * k3_vy

    return (
        x + h * (k1_x + 2 * k2_x + 2 * k3_x + k4_x) / 6,
        y + h * (k1_y + 2 * k2_y + 2 * k3_y + k4_y) / 6,
        vx + h * (k1_vx + 2 * k2_vx + 2 * k3_vx + k4_vx) / 6,
        vy + h * (k1_vy + 2 * k2_vy + 2 * k3_vy + k4_vy) / 6,
    )


def simular(paso, estado_inicial, h, n_pasos):
    """Integra la orbita n_pasos veces con el metodo paso (paso_euler, paso_rk2 o paso_rk4).
    Devuelve los arrays xs, ys, vxs, vys."""
    estado = estado_inicial
    historia = []
    for _ in range(n_pasos):
        historia.append(estado)
        estado = paso(*estado, h)
    # historia es una lista de tuplas (x, y, vx, vy)
    xs, ys, vxs, vys = (np.array(col) for col in zip(*historia))
    return xs, ys, vxs, vys


# -----------------------------
# Analisis de resultados

def calcular_metricas(xs, ys, vxs, vys):
    """Perigeo, apogeo y velocidades extremas de una trayectoria"""
    dist = np.sqrt(xs ** 2 + ys ** 2)
    v = np.sqrt(vxs ** 2 + vys ** 2)
    return {
        "rp": np.min(dist),
        "ra": np.max(dist),
        "vmax": np.max(v),
        "vmin": np.min(v),
        "dist_final": dist[-1],  # para el error relativo contra RK4
    }


def error_final(xs, ys, xs_ref, ys_ref, dist_ref):
    """Error absoluto (km) y relativo de la posicion final respecto de una referencia"""
    error = np.sqrt((xs[-1] - xs_ref[-1]) ** 2 + (ys[-1] - ys_ref[-1]) ** 2)
    return error, error / dist_ref


def error_porcentual(valor, referencia):
    """Error relativo en %"""
    return abs(valor - referencia) / referencia * 100


def errores_vs_nasa(m):
    """Errores en % de las metricas m contra los datos de la NASA"""
    return {
        "rp": error_porcentual(m["rp"], NASA_RP),
        "ra": error_porcentual(m["ra"], NASA_RA),
        "vmax": error_porcentual(m["vmax"], NASA_VMAX),
        "vmin": error_porcentual(m["vmin"], NASA_VMIN),
    }


# -----------------------------
# Output

def imprimir_metricas(nombre, m):
    """Imprime perigeo, apogeo y velocidades de un metodo"""
    print(f"--- {nombre} ---")
    print(f"Perigeo : {m['rp']:.2f} km")
    print(f"Apogeo  : {m['ra']:.2f} km")
    print(f"Vmax    : {m['vmax']:.4f} km/s")
    print(f"Vmin    : {m['vmin']:.4f} km/s")


def imprimir_resultados(h, metricas, err_E, err_RK2, err_nasa):
    """Imprime todo por consola. err_E y err_RK2 son tuplas (error absoluto, error relativo)"""
    print(f"h = {h}")
    imprimir_metricas("EULER", metricas["Euler"])
    print()
    imprimir_metricas("RK2", metricas["RK2"])
    print()
    imprimir_metricas("RK4", metricas["RK4"])

    print("\n--- ERROR FINAL (Euler y RK-2 vs RK4) ---")
    print(f"Error Euler: {err_E[0]:.2f} km")
    print(f"Error RK2  : {err_RK2[0]:.2f} km")
    print(f"Error relativo Euler: {100 * err_E[1]:.6f}%")
    print(f"Error relativo RK2  : {100 * err_RK2[1]:.6f}%")

    print("\n--- ERROR FINAL (RK4 vs NASA) ---")
    print(f"Error Perigeo : {err_nasa['rp']:.6f}%")
    print(f"Error Apogeo  : {err_nasa['ra']:.6f}%")
    print(f"Error Vmax    : {err_nasa['vmax']:.6f}%")
    print(f"Error Vmin    : {err_nasa['vmin']:.6f}%")


def formatear_metricas(m):
    """Las 4 metricas como texto para el csv"""
    return [f"{m['rp']:.2f}", f"{m['ra']:.2f}", f"{m['vmax']:.4f}", f"{m['vmin']:.4f}"]


def guardar_csv(h, metricas, err_E, err_RK2, err_nasa, nombre_archivo=ARCHIVO_CSV):
    """Agrega una fila con los resultados al CSV"""
    file_exists = os.path.isfile(nombre_archivo)

    with open(nombre_archivo, mode='a', newline='') as file:
        writer = csv.writer(file)
        if not file_exists:
            writer.writerow([
                "h (s)",
                "Euler Perigeo (km)", "Euler Apogeo (km)", "Euler Vmax (km/s)", "Euler Vmin (km/s)",
                "RK2 Perigeo (km)", "RK2 Apogeo (km)", "RK2 Vmax (km/s)", "RK2 Vmin (km/s)",
                "RK4 Perigeo (km)", "RK4 Apogeo (km)", "RK4 Vmax (km/s)", "RK4 Vmin (km/s)",
                "Error Euler Abs (km)", "Error RK2 Abs (km)",
                "Error Euler Rel (%)", "Error RK2 Rel (%)",
                "Error RK4 vs NASA r_p (%)", "Error RK4 vs NASA r_a (%)",
                "Error RK4 vs NASA Vmax (%)", "Error RK4 vs NASA Vmin (%)"
            ])

        writer.writerow([
            h,
            *formatear_metricas(metricas["Euler"]),
            *formatear_metricas(metricas["RK2"]),
            *formatear_metricas(metricas["RK4"]),
            f"{err_E[0]:.2f}", f"{err_RK2[0]:.2f}",
            f"{100 * err_E[1]:.6f}", f"{100 * err_RK2[1]:.6f}",
            f"{err_nasa['rp']:.6f}", f"{err_nasa['ra']:.6f}",
            f"{err_nasa['vmax']:.6f}", f"{err_nasa['vmin']:.6f}"
        ])


def guardar_trayectorias(xs_E, ys_E, xs_R, ys_R, h, nombre_archivo=ARCHIVO_TRAYECTORIAS):
    """Guarda las orbitas de Euler y RK2 (las usan las simulaciones de Orion)"""
    np.savez_compressed(
        nombre_archivo,
        xs_E=xs_E, ys_E=ys_E,
        xs_R=xs_R, ys_R=ys_R,
        h=h
    )


def graficar_orbitas(xs_E, ys_E, xs_R, ys_R, h):
    """Grafica las orbitas de Euler y RK2 alrededor de la tierra"""
    plt.figure(figsize=(8, 8))
    plt.plot(xs_E, ys_E, label="Euler", linestyle="--")
    plt.plot(xs_R, ys_R, label="RK2", alpha=0.7)
    plt.scatter(0, 0, color="green", s=100, label="Tierra")
    plt.xlabel("x (km)")
    plt.ylabel("y (km)")
    plt.axis("equal")
    plt.grid()
    plt.legend()
    plt.title(f"Órbita Lunar - Euler vs RK2 (h = {h})")
    plt.show()


# -----------------------------

def main(h=H, dias=DIAS):
    """Simula con los tres metodos, compara, guarda los resultados y grafica"""
    n_pasos = int(dias * 24 * 3600 / h)

    xs_E, ys_E, vxs_E, vys_E = simular(paso_euler, ESTADO_INICIAL, h, n_pasos)
    xs_R, ys_R, vxs_R, vys_R = simular(paso_rk2, ESTADO_INICIAL, h, n_pasos)
    xs_R4, ys_R4, vxs_R4, vys_R4 = simular(paso_rk4, ESTADO_INICIAL, h, n_pasos)

    metricas = {
        "Euler": calcular_metricas(xs_E, ys_E, vxs_E, vys_E),
        "RK2": calcular_metricas(xs_R, ys_R, vxs_R, vys_R),
        "RK4": calcular_metricas(xs_R4, ys_R4, vxs_R4, vys_R4),
    }

    # Euler y RK-2 vs RK-4 (RK4 se toma como la solucion "exacta")
    dist_final_R4 = metricas["RK4"]["dist_final"]
    err_E = error_final(xs_E, ys_E, xs_R4, ys_R4, dist_final_R4)
    err_RK2 = error_final(xs_R, ys_R, xs_R4, ys_R4, dist_final_R4)

    # RK4 vs NASA
    err_nasa = errores_vs_nasa(metricas["RK4"])

    imprimir_resultados(h, metricas, err_E, err_RK2, err_nasa)
    guardar_csv(h, metricas, err_E, err_RK2, err_nasa)
    guardar_trayectorias(xs_E, ys_E, xs_R, ys_R, h)
    graficar_orbitas(xs_E, ys_E, xs_R, ys_R, h)


if __name__ == "__main__":
    main()
