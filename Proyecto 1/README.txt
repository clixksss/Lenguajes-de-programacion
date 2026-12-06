IC4700 — CAÍDA AMORTIGUADA DE UN PARACAIDISTA
Proyecto programado: paradigma imperativo/procedimental

1. Leer 01_Documentacion/Informe_Final.pdf. Completar nombres y docente.
2. Revisar los ocho diagramas Nassi-Shneiderman y el pseudocódigo en 02_Diseno.
3. Compilar cada versión desde su directorio (no se requieren bibliotecas de terceros):
   C:       gcc -std=c11 -O2 -Wall -Wextra -Wpedantic caida_amortiguada.c -lm -o caida_c
   Pascal:  fpc -Mobjfpc -O2 -vw caida_amortiguada.pas -ocaida_p
   Fortran: gfortran -std=f2008 -O2 -Wall -Wextra -fcheck=all caida_amortiguada.f90 -o caida_f
   Ejecutar ./caida_c, ./caida_p o ./caida_f (Windows: usar el ejecutable .exe).
4. Ingresar, cada uno en una línea: masa del paracaidista (kg), masa del equipo (kg), altura (m).
   Usar punto decimal. Escenario del profesor: 80, 50, 1500.
   Salida esperada aproximada: beta=573.828125 kg/s; v=8.0007929204 km/h;
   t=675.1596526467 s; x=1500 m; 9 iteraciones de bisección.
   Se generan trayectoria.csv y biseccion.csv en el directorio de trabajo; se sobrescriben
   en una ejecución exitosa (biseccion.csv también se abre en búsquedas sin solución).
   Si se presenta un error no se garantiza que un CSV previo corresponda a la última ejecución.
5. Ejecutar las pruebas de 04_Pruebas. Para automatizar, desde la raíz:
   python3 04_Pruebas/verificar.py
   El script compila en un directorio temporal y no modifica el código fuente. Reporta los
   compiladores ausentes como NO EJECUTADO y devuelve código distinto de cero si hay fallos.
6. Consultar 05_Investigacion para resultados y gráficas experimentales.

ESTADO REAL DE VERIFICACIÓN
C y FORTRAN: compilados y 12/12 pruebas funcionales satisfactorias por lenguaje;
cinco pasos de integración por lenguaje probados contra la solución analítica.
Pascal: código fuente desarrollado y revisado, sin compilación ni ejecución en este entorno
porque Free Pascal no está instalado. Antes de entregar se debe probar con FPC.

DECISIONES DE DISEÑO
Gravedad 9.81 m/s², paso nominal 0.01 s con límite de estabilidad, tolerancia 0.001 m/s,
100 iteraciones de búsqueda, 100 ampliaciones de intervalo, 2 000 000 pasos por simulación,
40 bisecciones temporales del último paso, uso de doble precisión. Entrada de exactamente
los tres parámetros pedidos. Búsqueda numérica por bisección, no beta codificada.
Para entradas extremas se puede alcanzar el límite numérico; no se garantiza solución para
cualquier magnitud representable. Los CSV son complementarios. Usar el modelo únicamente
con fines académicos; no constituye diseño de un paracaídas real.
