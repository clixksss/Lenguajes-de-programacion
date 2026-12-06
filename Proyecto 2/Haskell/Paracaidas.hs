{-
  IC4700 Lenguajes de Programacion - Proyecto Programado 2
  Caida amortiguada de un paracaidista resuelta con Runge-Kutta de 4.o orden.
  Version en Haskell (paradigma funcional).

  Modelo:  (W/g) dv/dt = W - beta*v ,  v(0) = 0
           dx/dt = v                ,  x(0) = 0
  Se busca beta (biseccion) tal que la velocidad al tocar el suelo
  sea aproximadamente 8 km/h.

  Toda la logica es pura; solo leerPositivo y main viven en IO.

  Compilar:  ghc -O2 Paracaidas.hs -o paracaidas
  Ejecutar sin compilar:  runghc Paracaidas.hs
-}
module Main (main) where

import System.IO (hFlush, stdout, isEOF)
import System.Exit (exitWith, ExitCode (..))
import Text.Printf (printf)
import Text.Read (readMaybe)

-- ---------- Constantes ----------

g, vObjetivo, hMaximo, tolerancia :: Double
g          = 9.81        -- gravedad [m/s^2]
vObjetivo  = 8.0 / 3.6   -- 8 km/h en m/s
hMaximo    = 0.01        -- paso maximo [s]
tolerancia = 1.0e-6      -- tolerancia relativa de la biseccion

maxIter, filasTabla :: Int
maxIter    = 200
filasTabla = 20

-- Estado del sistema en un instante: (t, v, x)
data Estado = Estado { tiempo :: Double, velocidad :: Double, posicion :: Double }

estadoInicial :: Estado
estadoInicial = Estado 0 0 0

-- ---------- Modelo fisico ----------

-- Peso combinado W [N] a partir de las masas [kg].
pesoTotal :: Double -> Double -> Double
pesoTotal masaP masaE = (masaP + masaE) * g

-- f(t, v) = dv/dt = g (1 - beta v / W)
aceleracion :: Double -> Double -> Double -> Double
aceleracion beta peso v = g * (1 - beta * v / peso)

-- min(hMaximo, tau/20), con tau = W/(beta g): RK4 estable para cualquier beta.
pasoTemporal :: Double -> Double -> Double
pasoTemporal beta peso
  | beta > 0  = min hMaximo (peso / (beta * g) / 20)
  | otherwise = hMaximo

-- ---------- Metodo numerico ----------

-- Un paso de Runge-Kutta de 4.o orden sobre el sistema (v, x).
pasoRK4 :: Double -> Double -> Double -> Estado -> Estado
pasoRK4 h beta peso (Estado t v x) = Estado (t + h) v' x'
  where
    f   = aceleracion beta peso
    k1v = h * f v
    k1x = h * v
    k2v = h * f (v + k1v / 2)
    k2x = h * (v + k1v / 2)
    k3v = h * f (v + k2v / 2)
    k3x = h * (v + k2v / 2)
    k4v = h * f (v + k3v)
    k4x = h * (v + k3v)
    v'  = v + (k1v + 2 * k2v + 2 * k3v + k4v) / 6
    x'  = x + (k1x + 2 * k2x + 2 * k3x + k4x) / 6

-- Sucesion infinita (perezosa) de puntos (t_i, w_i) desde el reposo.
trayectoria :: Double -> Double -> [Estado]
trayectoria beta peso = iterate (pasoRK4 (pasoTemporal beta peso) beta peso) estadoInicial

-- Puntos antes de tocar el suelo, mas el primero que lo alcanza o supera.
hastaElSuelo :: Double -> [Estado] -> [Estado]
hastaElSuelo altura estados = antes ++ take 1 despues
  where (antes, despues) = span ((< altura) . posicion) estados

-- Interpolacion lineal entre el ultimo punto en el aire y el primero en el suelo.
interpolarAterrizaje :: Double -> Estado -> Estado -> (Double, Double)
interpolarAterrizaje altura (Estado t0 v0 x0) (Estado t1 v1 x1) =
  (t0 + s * (t1 - t0), v0 + s * (v1 - v0))
  where s = (altura - x0) / (x1 - x0)

-- (tiempo, velocidad) al tocar el suelo.
simularCaida :: Double -> Double -> Double -> (Double, Double)
simularCaida beta peso altura =
  case reverse (hastaElSuelo altura (trayectoria beta peso)) of
    (ultimo : penultimo : _) -> interpolarAterrizaje altura penultimo ultimo
    _                        -> (0, 0)

velocidadAterrizaje :: Double -> Double -> Double -> Double
velocidadAterrizaje beta peso altura = snd (simularCaida beta peso altura)

-- Busca beta con velocidad de aterrizaje = vObj:
-- acota duplicando el extremo superior y luego biseca.
buscarBeta :: Double -> Double -> Double -> Double
buscarBeta peso altura vObj
  | vAt 0 <= vObj = 0
  | otherwise     = biseccion (acotar (0, 1)) 0
  where
    vAt b = velocidadAterrizaje b peso altura
    acotar (bajo, alto)
      | vAt alto > vObj = acotar (alto, 2 * alto)
      | otherwise       = (bajo, alto)
    biseccion (bajo, alto) iter
      | alto - bajo <= tolerancia * alto || iter >= maxIter = (bajo + alto) / 2
      | vAt medio > vObj = biseccion (medio, alto) (iter + 1)
      | otherwise        = biseccion (bajo, medio) (iter + 1)
      where medio = (bajo + alto) / 2

-- ---------- Solucion analitica ----------

vAnalitica :: Double -> Double -> Double -> Double
vAnalitica beta peso t
  | beta == 0 = g * t
  | otherwise = (peso / beta) * (1 - exp (-beta * g * t / peso))

xAnalitica :: Double -> Double -> Double -> Double
xAnalitica beta peso t
  | beta == 0 = g * t * t / 2
  | otherwise = (peso / beta) * (t + c * exp (-t / c) - c)
  where c = peso / (beta * g)

-- ---------- Salida (funciones puras que producen texto) ----------

fila :: Double -> Double -> Double -> Double -> Double -> String
fila beta peso t v x =
  printf "%10.3f %12.6f %12.6f %12.4f %12.4f"
         t v (vAnalitica beta peso t) x (xAnalitica beta peso t)

-- Elige los puntos a imprimir: 10 en el transitorio (5 tau), ~filasTabla despues.
muestrear :: Double -> Double -> Double -> [Estado] -> [Estado]
muestrear h tTrans intervaloLargo = go 0
  where
    go _ [] = []
    go proxima (e : es)
      | tiempo e >= proxima - h / 2 = e : go (siguiente proxima e) es
      | otherwise                   = go proxima es
    siguiente proxima e
      | tiempo e < tTrans = proxima + tTrans / 10
      | otherwise         = proxima + intervaloLargo

tabla :: Double -> Double -> Double -> Double -> Double -> [String]
tabla beta peso altura tSuelo vSuelo =
  encabezado : map aFila muestras ++ [fila beta peso tSuelo vSuelo altura]
  where
    h          = pasoTemporal beta peso
    tTrans     = if beta > 0 then 5 * peso / (beta * g) else 0
    enElAire   = takeWhile ((< altura) . posicion) (trayectoria beta peso)
    muestras   = muestrear h tTrans (tSuelo / fromIntegral filasTabla) enElAire
    aFila e    = fila beta peso (tiempo e) (velocidad e) (posicion e)
    encabezado = printf "%10s %12s %12s %12s %12s"
                        "t [s]" "v RK4" "v exacta" "x RK4" "x exacta"

resultados :: Double -> Double -> Double -> Double -> Double -> Double -> Double -> [String]
resultados masaP masaE altura peso beta tSuelo vSuelo =
  [ ""
  , "=== RESULTADOS ==="
  , printf "Masa paracaidista       : %.2f kg" masaP
  , printf "Masa equipo             : %.2f kg" masaE
  , printf "Altura de salto         : %.2f m" altura
  , printf "Peso combinado W        : %.4f N" peso
  , printf "Velocidad objetivo      : %.6f m/s (8 km/h)" vObjetivo
  , printf "Constante beta          : %.6f N*s/m  (%.6f kgf*s/m)" beta (beta / g)
  ] ++
  [ printf "Velocidad limite W/beta : %.6f m/s" (peso / beta) | beta > 0 ] ++
  [ printf "Tiempo de caida         : %.4f s" tSuelo
  , printf "Velocidad al aterrizar  : %.6f m/s = %.6f km/h" vSuelo (vSuelo * 3.6)
  ]

-- ---------- Entrada (IO) ----------

leerPositivo :: String -> IO Double
leerPositivo mensaje = do
  putStr mensaje
  hFlush stdout
  fin <- isEOF
  if fin
    then do
      putStrLn "\nEntrada terminada sin un valor valido."
      exitWith (ExitFailure 1)
    else do
      linea <- getLine
      case readMaybe (normalizar linea) :: Maybe Double of
        Just n | n > 0 -> return n
        _ -> putStrLn "  Debe ser un numero mayor que cero." >> leerPositivo mensaje
  where
    -- readMaybe no acepta "80." ni ".5"; se completan con 0.
    normalizar s = let t = words s in case t of
      [w] -> completar w
      _   -> s
    completar w
      | take 1 w == "."   = '0' : w
      | last w == '.'     = w ++ "0"
      | otherwise         = w

-- ---------- Programa principal ----------

main :: IO ()
main = do
  putStrLn "Caida amortiguada - Runge-Kutta 4 (Haskell)"
  masaP  <- leerPositivo "Peso del paracaidista (kg): "
  masaE  <- leerPositivo "Peso de la impedimenta (kg): "
  altura <- leerPositivo "Altura de salto (m): "
  let peso             = pesoTotal masaP masaE
      beta             = buscarBeta peso altura vObjetivo
      (tSuelo, vSuelo) = simularCaida beta peso altura
  mapM_ putStrLn (resultados masaP masaE altura peso beta tSuelo vSuelo)
  putStrLn ""
  mapM_ putStrLn (tabla beta peso altura tSuelo vSuelo)
