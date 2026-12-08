---
title: "Proyecto Programado 2 — Caída amortiguada en lenguajes funcionales"
subtitle: "IC-4700 Lenguajes de Programación · II Semestre 2026 · Grupo 2"
lang: es
geometry: margin=2.5cm
---

**Integrantes:** Gabriel Solano Salazar - 2025077266, Juan Diego Abarca Rodríguez - 2021547926, Daniela Suarez Quiros - 2015093751, Kendall Sanabria Velasquez - 2025102262 **Docente:** Jorge A. Vargas Calvo

# 1. Descripción

Se resuelve el mismo problema del Proyecto 1 (caída amortiguada de un paracaidista) en dos lenguajes funcionales: **Haskell** (`Haskell/Paracaidas.hs`) y **Scheme, GNU Guile 3** (`Scheme/paracaidas.scm`). Ambos reciben tres datos (masa del paracaidista, masa de la impedimenta, altura de salto), integran el sistema con Runge-Kutta de cuarto orden y encuentran por bisección la constante de resistencia $\beta$ tal que la velocidad de aterrizaje sea de 8 km/h.

Características del estilo funcional usado: toda la lógica es pura (en Haskell solo `leerPositivo` y `main` viven en `IO`); la integración es una secuencia perezosa (`iterate`/`span` en Haskell) o recursión de cola (Scheme); y en Scheme no se usa `set!`.

# 2. Nota técnica

| Campo | Detalle |
|---|---|
| Asistente de programación | Claude (Anthropic), modelo Sonnet 5.5 |
| Condición de uso | Versión gratuita (plan Free), sin suscripción |
| Costo en colones | 0 colones (no hubo cobro) |
| Desglose de tokens | No aplica: plan gratuito, la plataforma no muestra desglose de tokens; costo ₡0 |
| Otros asistentes | ninguno |

Justificación: se usó un único asistente para mantener consistencia de diseño entre las dos versiones. 

# 3. Prompt

Necesito resolver un proyecto de Lenguajes y quiero DOS programas independientes: uno en Haskell (GHC, solo la biblioteca
estándar, sin paquetes externos) y otro en Scheme (GNU Guile 3). Te voy a pasar la base de diseño y como hicimos los otros
programas, con base en eso realiza un programa en esos dos lenguajes.

PROBLEMA: caída amortiguada de un paracaidista. Peso combinado W = (m_paracaidista +
m_equipo)·g, con g = 9.81 m/s². La resistencia del aire es R = βv. El modelo es:
   (W/g)·dv/dt = W − βv,  v(0) = 0
   dx/dt = v,             x(0) = 0
Solución analítica:
   v(t) = (W/β)(1 − e^(−βgt/W))
   x(t) = (W/β)(t + (W/(βg))·e^(−βgt/W) − W/(βg))

REQUISITOS:
1. Resolver numéricamente con el método de Runge-Kutta de cuarto orden (k1..k4, con h
   constante), NO usando la solución analítica para calcular los resultados.
2. El programa pide por entrada estándar tres datos, uno por línea: peso del paracaidista
   (kg), peso de la impedimenta (kg) y altura de salto (m). Debe validar que sean números
   positivos y volver a pedir el dato si no lo son; si la entrada termina (EOF), salir
   con mensaje y código 1. Aceptar formatos como "80", "80.5", "80." y ".5".
3. Encontrar con un algoritmo (no codificada a mano) la constante β tal que la velocidad
   al tocar el suelo sea aproximadamente 8 km/h (8/3.6 m/s). Usar bisección: primero
   acotar duplicando el extremo superior, luego biseccionar hasta una tolerancia relativa
   de 1e-6 y un máximo de iteraciones. Probar el caso: 80 kg, 50 kg, 1500 m
   (resultado esperado: β ≈ 573.885, tiempo de caída ≈ 675.2 s).
4. Elegir el paso como h = min(0.01, τ/20) con τ = W/(βg) para que RK4 sea estable.
   Detectar el aterrizaje cuando x ≥ altura e interpolar linealmente entre los dos
   últimos puntos para obtener tiempo y velocidad al suelo.
5. Estilo funcional estricto: funciones puras, sin estado mutable. En Haskell, solo la
   lectura de datos y main en IO; usar iterate/span/takeWhile (evaluación perezosa) para
   la trayectoria. En Scheme, no usar set! ni otras asignaciones; toda iteración debe ser
   recursión de cola (let nombrado).
6. Salida por consola: resumen (masas, altura, peso W, velocidad objetivo, β, velocidad
   límite W/β, tiempo de caída, velocidad de aterrizaje en m/s y km/h) y una tabla con
   unas 30 filas que compare t, v RK4, v exacta, x RK4 y x exacta, mostrando más puntos
   en el transitorio inicial (primeros 5τ).
7. Código comentado en español, bien organizado en secciones (constantes, modelo,
   método numérico, solución analítica, salida, entrada, main).

Entrégame los dos archivos completos, las instrucciones para compilar/ejecutar cada uno
y la salida esperada para 80, 50, 1500.

Nota: No aplica: plan gratuito, la plataforma no muestra desglose de tokens; costo ₡0

# 4. La función matemática que describen los programas

Sea $g = 9{,}81\ \mathrm{m/s^2}$, $m = m_p + m_e$ la masa total, $W = mg$ el peso combinado y $v^\ast = 8/3{,}6\ \mathrm{m/s}$ la velocidad de aterrizaje deseada. Para una resistencia $\beta>0$ se define la constante de tiempo y la velocidad límite

$$\tau(\beta) = \frac{W}{\beta g}, \qquad v_\infty(\beta) = \frac{W}{\beta}.$$

**Problema de valor inicial.**
$$\frac{W}{g}\,\frac{dv}{dt} = W - \beta v,\quad v(0)=0; \qquad \frac{dx}{dt} = v,\quad x(0)=0.$$

**Solución analítica.**
$$v(t;\beta) = \frac{W}{\beta}\left(1 - e^{-\beta g t/W}\right), \qquad
x(t;\beta) = \frac{W}{\beta}\left(t + \tau e^{-t/\tau} - \tau\right).$$

**Tiempo de aterrizaje.** Dada la altura $H$, $T(\beta)$ es la única solución positiva de $x(T;\beta)=H$. Con $c = H/v_\infty + \tau$ se obtiene en forma cerrada mediante la rama principal $W_0$ de la función de Lambert:
$$T(\beta) = c + \tau\, W_0\!\left(-e^{-c/\tau}\right).$$

**Velocidad de aterrizaje.** $V(\beta) = v\bigl(T(\beta);\beta\bigr)$, que es estrictamente decreciente en $\beta$.

**La función que calculan los programas.** Para $(m_p, m_e, H)$ con $m_p>0$, $m_e\ge 0$ (en las versiones funcionales $m_e>0$) y $H>0$:
$$F(m_p, m_e, H) = \bigl(\beta^\ast,\; T(\beta^\ast),\; V(\beta^\ast)\bigr), \qquad \beta^\ast = \text{la raíz de } V(\beta) = v^\ast .$$
Si $V(0) \le v^\ast$ se devuelve $\beta^\ast=0$. Los programas no usan la forma cerrada: aproximan $v$ y $x$ con RK4 (paso $h=\min\{0{,}01,\ \tau/20\}$), interpolan linealmente el instante de aterrizaje entre los dos últimos puntos, y buscan $\beta^\ast$ duplicando el extremo superior y bisecando hasta un ancho relativo de $10^{-6}$. La solución analítica se imprime en la tabla para comparar.

**Método RK4 usado** (con $f(v) = g(1-\beta v/W)$ y $h$ el paso):

$$k_1 = h f(v_i),\; k_2 = h f\!\left(v_i+\tfrac{k_1}{2}\right),\; k_3 = h f\!\left(v_i+\tfrac{k_2}{2}\right),\; k_4 = h f(v_i + k_3),$$
$$v_{i+1} = v_i + \tfrac16 (k_1 + 2k_2 + 2k_3 + k_4),$$
y análogamente para $x$ con $dx/dt = v$.

# 5. Verificación y resultados

**Ejecuciones realizadas (7 de diciembre de 2026), con las entradas 80, 50 y 1500:**

| Versión | Dónde se ejecutó | Resultado |
|---|---|---|
| Haskell (`Paracaidas.hs`) | OneCompiler (compilador de Haskell en línea) | $\beta=573{,}885010$, $T=675{,}2265$ s, 8,000000 km/h |
| Scheme (`paracaidas.scm`) | JDoodle, compilador de Guile en línea | $\beta=573{,}885010$, $T=675{,}2265$ s, 8,000000 km/h |

Ambas salidas son idénticas a los `salida_ejemplo.txt` del repositorio, incluida la tabla que compara RK4 con la solución exacta (coinciden en todas las filas mostradas).

Caso del profesor (80 kg, 50 kg, 1500 m), comparado con otras fuentes:

| Fuente | $\beta$ (kg/s) | $T$ (s) | Velocidad (km/h) |
|---|---|---|---|
| Haskell / Scheme | 573,885010 | 675,2265 | 8,000000 |
| Forma cerrada (Lambert $W_0$) | 573,885000 | 675,2265 | 8,000000 |
| Proyecto 1 (C/Pascal/Fortran) | 573,828125 | 675,1597 | 8,000793 |

**Diferencia respecto al Proyecto 1.** Los resultados difieren en la quinta cifra porque el Proyecto 1 detiene la bisección cuando $|v-v^\ast|\le 0{,}001$ m/s (9 iteraciones, error de 0,00022 m/s), mientras que estas versiones bisecan hasta una tolerancia relativa de $10^{-6}$ sobre $\beta$. El valor más preciso coincide con $\beta\approx W/v^\ast = 573{,}885$, como predice la velocidad límite. Ambas respuestas son consistentes con el requisito de "aproximadamente 8 km/h".


# 6. Referencias

Spiegel, M. (1983). *Ecuaciones Diferenciales Aplicadas*. Prentice-Hall, pp. 76-78. Burden, R. y Faires, J. D. (1985). *Análisis Numérico*. Grupo Editorial Iberoamérica, p. 248.
