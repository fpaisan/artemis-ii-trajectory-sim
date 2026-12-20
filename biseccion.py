def biseccion(funcion_simulacion, phi_min, phi_max, tolerancia):
    """
    Encuentra el angulo optimo para la capsula usando biseccion.
    funcion_simulacion(phi) devuelve 0 (exito), -1 (choco) o 1 (se perdio).
    Si no encuentra uno exitoso devuelve el ultimo angulo probado.
    """
    phi_mid = (phi_min + phi_max) / 2.0
    while (phi_max - phi_min) > tolerancia:
        phi_mid = (phi_min + phi_max) / 2.0
        resultado = funcion_simulacion(phi_mid)
        if resultado == 0:
            return phi_mid
        elif resultado == -1:
            phi_min = phi_mid
        elif resultado == 1:
            phi_max = phi_mid
    return phi_mid