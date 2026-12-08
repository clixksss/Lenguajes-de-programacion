---
title: "Proyecto Programado 1 — Caída amortiguada en lenguajes imperativos"
subtitle: "IC-4700 Lenguajes de Programación · II Semestre 2026 · Grupo 2"
lang: es
geometry: margin=2.5cm
---

**Integrantes:** Gabriel Solano Salazar - 2025077266, Juan Diego Abarca Rodríguez - 2021547926, Daniela Suarez Quiros - 2015093751, Kendall Sanabria Velasquez - 2025102262 **Docente:** Jorge A. Vargas Calvo

# 1. Descripción

Se diseña un algoritmo estructurado, independiente del lenguaje, que resuelve numéricamente la caída amortiguada de un paracaidista, y se implementa en tres lenguajes imperativos/procedimentales: **C**, **Pascal** y **FORTRAN** (archivos `caida_amortiguada.c`, `.pas` y `.f90` en `03_Codigo_Fuente`). Los tres programas reciben los tres parámetros pedidos (masa del paracaidista, masa de la impedimenta y altura de salto), integran el sistema con Runge-Kutta de cuarto orden y encuentran por bisección la constante de resistencia $\beta$ tal que la velocidad de aterrizaje sea de aproximadamente 8 km/h.

El diseño se documenta con ocho diagramas de Nassi-Shneiderman (Anexo A y carpeta `02_Diseno`), que son la plantilla común de las tres versiones. Se usan solo secuencia, selección e iteración, sin `GOTO`.

# 2. Nota técnica

| Campo | Detalle |
|---|---|
| Asistente de programación | Claude (Anthropic), modelo Sonnet 5.5 |
| Condición de uso | Versión gratuita (plan Free), sin suscripción |
| Costo en colones | 0 colones (no hubo cobro) |
| Desglose de tokens | No aplica: plan gratuito, la plataforma no muestra desglose de tokens; costo ₡0 |
| Otros asistentes | ninguno |

Justificación: se usó un único asistente para las tres versiones, de modo que C, Pascal y FORTRAN se derivaran del mismo diseño Nassi-Shneiderman y conservaran los mismos módulos, constantes y tolerancias.

# 3. Prompt


Necesito resolver un proyecto universitario (curso Lenguajes de Programación, paradigma imperativo/procedimental, programación estructurada). Primero quiero que me ayudes con los diagramas de Nassi-Shneiderman, sin especificar lenguaje, y luego TRES programas que sigan exactamente ese diseño: C11, Pascal (Free Pascal) y FORTRAN 2008.

PROBLEMA: caída amortiguada de un paracaidista con el paracaídas abierto desde t = 0. m = m_paracaidista + m_equipo, g = 9.81 m/s², resistencia R = βv. Modelo: m·dv/dt = m·g − βv con v(0) = 0, y dx/dt = v con x(0) = 0.

REQUISITOS:

1. Resolver con Runge-Kutta de cuarto orden sobre el estado (x, v), con paso nominal h = 0.01 s limitado a min(h, 0.5·m/β) cuando β > 0. No usar la solución analítica para calcular resultados.
2. Leer tres datos, uno por línea: masa del paracaidista (kg), masa del equipo (kg) y altura (m). Validar que sean números finitos, masa del paracaidista y altura > 0, masa del equipo ≥ 0.
3. Detectar el aterrizaje cuando x ≥ H, ajustar el último paso con 40 bisecciones del tiempo y fijar x = H. Limitar cada simulación a 2 000 000 pasos.
4. Encontrar β con un algoritmo (no codificada): simular β = 0; si no alcanza 8 km/h no hay solución; luego acotar empezando en β = m y duplicando, y biseccionar hasta |v − 8/3.6| ≤ 0.001 m/s o 100 iteraciones.
5. Programación estructurada con bajo coupling y alto binding: un módulo por tarea (principal, entrada, validación, modelo, RK4, simulación, búsqueda, salida), sin variables globales mutables, con datos pasados por parámetros y registros/estructuras.
6. Salida en formato clave=valor (estado, masa, β, tiempo, velocidad en m/s y km/h, distancia, error, iteraciones, velocidad terminal) y códigos de estado para entrada inválida, sin solución y límite numérico. Exportar trayectoria.csv y biseccion.csv.
7. Código comentado en español. Probar el caso 80 kg, 50 kg, 1500 m.

Entrégame los tres archivos completos, las instrucciones de compilación y un script de pruebas que ejecute los mismos casos en los tres compiladores.

Nota: No aplica: plan gratuito, la plataforma no muestra desglose de tokens; costo ₡0 Sin embargo, con base en el prompt principal se le dijo que dividiera las tareas, primero que 
se enfocara en el lenguaje C, despues en Pascal y ultimo Fortran. De esta forma trabaja mejor y enfocado en una sola tarea.

# 4. Modelo y método numérico

Sea $g = 9{,}81\ \mathrm{m/s^2}$, $m = m_p + m_e$ la masa total y $v^\ast = 8/3{,}6\ \mathrm{m/s}$ la velocidad de aterrizaje deseada. Con el eje positivo hacia abajo y origen en el punto de salto, el problema de valor inicial es

$$m\,\frac{dv}{dt} = mg - \beta v,\quad v(0)=0; \qquad \frac{dx}{dt} = v,\quad x(0)=0.$$

Para $\beta>0$, con $a=\beta/m$ y $v_T = g/a = mg/\beta$, la solución analítica (usada solo para validar) es

$$v(t) = v_T\left(1 - e^{-at}\right), \qquad x(t) = v_T\left(t + \frac{e^{-at}-1}{a}\right).$$

**Método RK4 usado.** Con el estado $s=(x,v)$ y $F(s) = \bigl(v,\ g - (\beta/m)\,v\bigr)$:

$$k_1 = F(s_i),\quad k_2 = F\!\left(s_i + \tfrac{h}{2}k_1\right),\quad k_3 = F\!\left(s_i + \tfrac{h}{2}k_2\right),\quad k_4 = F(s_i + h k_3),$$
$$s_{i+1} = s_i + \tfrac{h}{6}\,(k_1 + 2k_2 + 2k_3 + k_4).$$

Es la formulación del enunciado [2] con $h$ factorizado fuera de las $k$. La iteración comienza en $i = 0$ (el enunciado indica $i = 1,\dots,N-1$; para obtener los $N+1$ puntos desde $w_0=\alpha$ el índice debe iniciar en 0).

**Búsqueda de $\beta$.** La velocidad de aterrizaje decrece al aumentar $\beta$. Se acota la raíz duplicando el extremo superior desde $\beta = m$ y se biseca hasta $|v - v^\ast| \le 0{,}001$ m/s.

# 5. Diseño estructurado

| ID | Módulo | Entradas → salidas |
|---|---|---|
| NS-01 | Principal | tres datos → resultados o estado |
| NS-02 | Entrada | mensaje → número y estado de lectura |
| NS-03 | Validación | $m_p$, $m_e$, $H$ → booleano |
| NS-04 | Modelo | $s$, $m$, $\beta$ → derivadas |
| NS-05 | RK4 | $s$, $m$, $\beta$, $h$ → nuevo estado |
| NS-06 | Simulación | $m$, $H$, $\beta$, $h$, archivo opcional → aterrizaje |
| NS-07 | Búsqueda | $m$, $H$, $h$, archivo → $\beta$, iteraciones, estado |
| NS-08 | Salida | $m$, $\beta$, aterrizaje, iteraciones → consola |

**Coupling.** Acoplamiento por datos: cada módulo recibe parámetros explícitos y devuelve resultados; no hay variables globales mutables. El estado se agrupa en registros (C: `struct`; Pascal: `record`; FORTRAN: tipos derivados) y las constantes son inmutables.

**Binding.** Cohesión funcional: el modelo solo evalúa derivadas, RK4 solo integra un paso, la simulación controla el avance y el aterrizaje, la búsqueda solo ajusta $\beta$ y la salida solo presenta resultados.

# 6. Verificación y resultados

**Pruebas funcionales (8 de diciembre de 2026).** Se ejecutó `04_Pruebas/verificar.py`, que compila cada versión y corre 12 casos (datos válidos, inválidos, sin solución y $\beta = 0$), con GCC 13.3, GNU Fortran 13.3 y Free Pascal 3.2.2.

| Versión | Compilador | Casos aprobados |
|---|---|---|
| C (`caida_amortiguada.c`) | GCC 13.3, `-std=c11` | 12 / 12 |
| Pascal (`caida_amortiguada.pas`) | Free Pascal 3.2.2, `-Mobjfpc` | 12 / 12 |
| FORTRAN (`caida_amortiguada.f90`) | GNU Fortran 13.3, `-std=f2008` | 12 / 12 |

**Pregunta de investigación** (80 kg, 50 kg, 1500 m). Las tres versiones imprimen los mismos valores:

| Magnitud | C / Pascal / FORTRAN |
|---|---|
| $\beta$ (kg/s) | 573,828125 |
| Tiempo de caída (s) | 675,1596526467 |
| Velocidad de aterrizaje | 2,2224424779 m/s = 8,0007929204 km/h |
| Error respecto a 8 km/h (m/s) | 0,0002202557 |
| Iteraciones de bisección | 9 |

El intervalo de búsqueda se amplió hasta $[520,\ 1040]$ kg/s y la tolerancia se alcanzó en la novena bisección. El valor asintótico $mg/v^\ast = 573{,}885$ kg/s (el que obtiene el Proyecto 2 con tolerancia relativa $10^{-6}$) cae dentro de esa tolerancia; no se usa en el algoritmo.

**Precisión.** Con $h = 0{,}01$ s, el error máximo de velocidad frente a la solución analítica fue $3{,}9\times10^{-9}$ m/s y el error de distancia final $3{,}1\times10^{-9}$ m (`04_Pruebas/Precision.csv`).

# 7. Referencias

Spiegel, M. (1983). *Ecuaciones Diferenciales Aplicadas*. Prentice-Hall, pp. 76-78. Burden, R. y Faires, J. D. (1985). *Análisis Numérico*. Grupo Editorial Iberoamérica, p. 248.

# Anexo A. Diagramas de Nassi-Shneiderman

Las páginas siguientes reproducen los ocho diagramas (NS-01 a NS-08) de `02_Diseno/Diagramas_Nassi_Shneiderman.pdf`.
