# Artemis II: simulación de la trayectoria de Orion

Simulación numérica del vuelo de la nave Orion en la misión Artemis II bajo la
gravedad de la Tierra y la Luna. Se valida el modelo con la telemetría oficial de
la NASA y se comparan los métodos de Euler, RK2 y RK4.

![Trayectoria de Orion](graficos/orionRK2.png)

## Qué hace

1. **Órbita lunar**: calcula paso a paso la órbita de la Luna alrededor de la
   Tierra y la valida contra datos reales: perigeo, apogeo, velocidad máxima y mínima.
2. **Trayectoria de Orion**: arranca con las condiciones iniciales de la
   telemetría (3 de abril de 2026, 05:03:39 UTC) y simula el vuelo alrededor de
   la Luna hasta el reingreso a la atmósfera.
3. **Ajuste del ángulo de inyección**: usa **bisección** para encontrar el ángulo
   inicial con el que la nave rodea la Luna y vuelve a la Tierra, sin chocar ni
   perderse en el espacio.
4. **Comparación de métodos**: Euler contra RK2 con distintos pasos de tiempo, y
   cómo se comporta cada uno en simulaciones largas (meses de órbitas lunares).
5. **Método mejorado**: RK4, que mantiene la órbita cerrada en simulaciones
   largas, mientras que Euler y RK2 se van desviando cada vez más.

## Simplificaciones del modelo

- Movimiento en 2D (se ignora el eje z de la telemetría).
- Solo gravedad de la Tierra y la Luna.
- La velocidad inicial de la telemetría se multiplica por 1,05 (valor encontrado
  por prueba y error) para que la cápsula rodee la Luna y vuelva, compensando las
  simplificaciones anteriores.

## Cómo correrlo

Requiere Python 3 con NumPy y Matplotlib:

```bash
pip install numpy matplotlib
python simulacion_orbita_lunar.py   # genera trayectorias_luna.npz
python simulacion_orion_rk2.py      # o simulacion_orion_euler.py
```

El paso `h` se cambia en `simulacion_orbita_lunar.py` (constante `H`). Las
simulaciones de Orion usan el mismo paso que la última órbita lunar generada.

## Archivos

| Archivo | Qué hace |
|---|---|
| `simulacion_orbita_lunar.py` | Órbita lunar con Euler, RK2 y RK4, compara contra la NASA |
| `simulacion_orion_euler.py` / `simulacion_orion_rk2.py` | Trayectoria de Orion con cada método |
| `biseccion.py` | Busca el ángulo de inyección |
| `artemis.csv` | Telemetría de la NASA |
| `resultados_*.csv` | Resultados de las corridas |

## Resultados

### Órbita lunar (28 días, h = 86400 s)

| Método | Error apogeo vs NASA | Estabilidad a largo plazo |
|--------|---------------------|---------------------------|
| Euler  | 213,5 %             | La órbita se abre (gana energía) |
| RK2    | 3,8 %               | Deriva lenta              |
| RK4    | 0,2 %               | Estable                   |

![](graficos/h86400.png)

Con un paso grande el problema de Euler se ve enseguida. Pero aun con un paso
chico (h = 500 s), que a 28 días da un error de apogeo de solo 1,1 %, al simular
un año el error se acumula y la órbita se convierte en una espiral (apogeo de
484.765 km, 19,6 % de error):

![](graficos/orbita_365_h500.png)

Con un paso enorme (h = 72000 s) incluso RK2 deriva, mientras RK4 se mantiene:

![](graficos/rk2_rk4.png)

### Trayectoria de Orion (RK2, h = 300 s)

La cápsula pasa por detrás de la Luna y vuelve a la Tierra (trayectoria en 8).

![Distancia vs telemetría NASA](graficos/validacionDistanciaRK.png)

### Sensibilidad al paso (h = 1000 s)

RK2 todavía logra el reingreso, y Euler no.

| Euler | RK2 |
|---|---|
| ![](graficos/h1000_euler.png) | ![](graficos/h1000_rk2.png) |

## Herramientas

Python · NumPy · Matplotlib

## Créditos

Trabajo práctico de Modelación Numérica, Universidad de Buenos Aires, 1C26, cátedra Tarela.
