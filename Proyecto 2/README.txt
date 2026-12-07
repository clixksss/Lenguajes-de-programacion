IC4700 — PROYECTO 2: CAIDA AMORTIGUADA EN LENGUAJES FUNCIONALES
Paradigma funcional: Haskell y Scheme (GNU Guile 3)

Estructura
  Haskell/Paracaidas.hs            Version Haskell
  Haskell/salida_ejemplo.txt       Salida para 80, 50, 1500
  Scheme/paracaidas.scm            Version Scheme
  Scheme/salida_ejemplo.txt        Salida para 80, 50, 1500
  Documentacion/Documentacion_Proyecto2.pdf   Nota tecnica, prompts y funcion matematica
  Documentacion/Documentacion_Proyecto2.md    Fuente editable de la documentacion

Ejecucion (no se requieren bibliotecas de terceros)
  Haskell: ghc -O2 Paracaidas.hs -o paracaidas   (o: runghc Paracaidas.hs)
  Scheme:  guile paracaidas.scm
  Entradas, una por linea: masa del paracaidista (kg), masa de la impedimenta (kg),
  altura de salto (m). Usar punto decimal; todos deben ser mayores que cero.
  Escenario del profesor: 80, 50, 1500.
  Salida esperada: beta = 573.885010; t = 675.2265 s; v = 8.000000 km/h.

Estado real de verificacion
  Haskell: ejecutado en OneCompiler con 80, 50, 1500; resultado igual a salida_ejemplo.txt.
  Scheme: ejecutado en el compilador de Guile de JDoodle con 80, 50, 1500; resultado
  igual a salida_ejemplo.txt.
  Solo se probo el caso del profesor en estas versiones.