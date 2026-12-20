from orion_comun import ejecutar_mision


def paso_euler(xc, yc, vxc, vyc, ax, ay, orbita, i_luna):
    """Un paso de Euler explicito para la capsula.
    orbita e i_luna no se usan, estan para tener la misma firma que paso_rk2"""
    h = orbita.h
    return xc + h * vxc, yc + h * vyc, vxc + h * ax, vyc + h * ay


if __name__ == "__main__":
    ejecutar_mision(
        paso_euler,
        clave_orbita="E",
        nombre="Euler Explícito",
        nombre_csv="Euler",
        color="purple",
        etiqueta_orbita="Órbita lunar completa",
        archivo_salida="resultados_orion_euler.csv",
    )
