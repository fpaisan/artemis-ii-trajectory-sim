from orion_comun import ejecutar_mision, accel_capsula


def paso_rk2(xc, yc, vxc, vyc, ax1, ay1, orbita, i_luna):
    """Un paso de RK2 (punto medio) para la capsula.
    ax1, ay1 es la aceleracion al inicio del paso, ya calculada en simular_vuelo."""
    h = orbita.h

    x_mid = xc + vxc * (h / 2)
    y_mid = yc + vyc * (h / 2)
    vx_mid = vxc + ax1 * (h / 2)
    vy_mid = vyc + ay1 * (h / 2)

    # La orbita lunar solo tiene posiciones cada h, asi que para el punto medio
    # promediamos la posicion actual y la siguiente. En el ultimo punto no hay
    # siguiente y usamos la actual.
    if i_luna < len(orbita.xs) - 1:
        xL_mid = 0.5 * (orbita.xs[i_luna] + orbita.xs[i_luna + 1])
        yL_mid = 0.5 * (orbita.ys[i_luna] + orbita.ys[i_luna + 1])
    else:
        xL_mid = orbita.xs[i_luna]
        yL_mid = orbita.ys[i_luna]

    ax2, ay2, _ = accel_capsula(x_mid, y_mid, xL_mid, yL_mid)

    return xc + h * vx_mid, yc + h * vy_mid, vxc + h * ax2, vyc + h * ay2


if __name__ == "__main__":
    ejecutar_mision(
        paso_rk2,
        clave_orbita="R",
        nombre="RK2",
        nombre_csv="RK2",
        color="orange",
        etiqueta_orbita="Órbita lunar completa (RK2)",
        archivo_salida="resultados_orion_rk2.csv",
    )
