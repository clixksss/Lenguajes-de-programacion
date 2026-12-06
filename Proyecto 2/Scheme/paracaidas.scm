;;; IC4700 Lenguajes de Programacion - Proyecto Programado 2
;;; Caida amortiguada de un paracaidista resuelta con Runge-Kutta de 4.o orden.
;;; Version en Scheme (GNU Guile 3), paradigma funcional.
;;;
;;; Modelo:  (W/g) dv/dt = W - beta*v ,  v(0) = 0
;;;          dx/dt = v                ,  x(0) = 0
;;; Se busca beta (biseccion) tal que la velocidad al tocar el suelo
;;; sea aproximadamente 8 km/h.
;;;
;;; Sin asignaciones (no se usa set!): toda iteracion es recursion de cola.
;;;
;;; Ejecutar:  guile paracaidas.scm

(use-modules (ice-9 rdelim)
             (ice-9 format))

;;; ---------- Constantes ----------

(define G 9.81)                 ; gravedad [m/s^2]
(define V-OBJETIVO (/ 8.0 3.6)) ; 8 km/h en m/s
(define H-MAXIMO 0.01)          ; paso maximo [s]
(define TOLERANCIA 1.0e-6)      ; tolerancia relativa de la biseccion
(define MAX-ITER 200)
(define FILAS-TABLA 20)

;;; Estado del sistema: lista (t v x)
(define (estado t v x) (list t v x))
(define (tiempo e) (car e))
(define (velocidad e) (cadr e))
(define (posicion e) (caddr e))
(define estado-inicial (estado 0.0 0.0 0.0))

;;; ---------- Modelo fisico ----------

;; Peso combinado W [N] a partir de las masas [kg].
(define (peso-total masa-p masa-e)
  (* (+ masa-p masa-e) G))

;; f(t, v) = dv/dt = g (1 - beta v / W)
(define (aceleracion beta peso v)
  (* G (- 1.0 (/ (* beta v) peso))))

;; min(H-MAXIMO, tau/20), con tau = W/(beta g): RK4 estable para cualquier beta.
(define (paso-temporal beta peso)
  (if (> beta 0.0)
      (min H-MAXIMO (/ (/ peso (* beta G)) 20.0))
      H-MAXIMO))

;;; ---------- Metodo numerico ----------

;; Un paso de Runge-Kutta de 4.o orden sobre el sistema (v, x).
(define (paso-rk4 h beta peso e)
  (let* ((v   (velocidad e))
         (x   (posicion e))
         (f   (lambda (vv) (aceleracion beta peso vv)))
         (k1v (* h (f v)))
         (k1x (* h v))
         (k2v (* h (f (+ v (/ k1v 2.0)))))
         (k2x (* h (+ v (/ k1v 2.0))))
         (k3v (* h (f (+ v (/ k2v 2.0)))))
         (k3x (* h (+ v (/ k2v 2.0))))
         (k4v (* h (f (+ v k3v))))
         (k4x (* h (+ v k3v))))
    (estado (+ (tiempo e) h)
            (+ v (/ (+ k1v (* 2.0 k2v) (* 2.0 k3v) k4v) 6.0))
            (+ x (/ (+ k1x (* 2.0 k2x) (* 2.0 k3x) k4x) 6.0)))))

;; Interpolacion lineal entre el ultimo punto en el aire y el primero en el suelo.
;; Devuelve (t-suelo . v-suelo).
(define (interpolar-aterrizaje altura e0 e1)
  (let ((s (/ (- altura (posicion e0)) (- (posicion e1) (posicion e0)))))
    (cons (+ (tiempo e0) (* s (- (tiempo e1) (tiempo e0))))
          (+ (velocidad e0) (* s (- (velocidad e1) (velocidad e0)))))))

;; Integra desde el reposo hasta tocar el suelo: (t-suelo . v-suelo).
(define (simular-caida beta peso altura)
  (let ((h (paso-temporal beta peso)))
    (let iterar ((e estado-inicial))
      (let ((siguiente (paso-rk4 h beta peso e)))
        (if (>= (posicion siguiente) altura)
            (interpolar-aterrizaje altura e siguiente)
            (iterar siguiente))))))

(define (velocidad-aterrizaje beta peso altura)
  (cdr (simular-caida beta peso altura)))

;; Busca beta con velocidad de aterrizaje = v-obj:
;; acota duplicando el extremo superior y luego biseca.
(define (buscar-beta peso altura v-obj)
  (define (v-at b) (velocidad-aterrizaje b peso altura))
  (define (acotar bajo alto)
    (if (> (v-at alto) v-obj)
        (acotar alto (* 2.0 alto))
        (cons bajo alto)))
  (define (biseccion bajo alto iter)
    (let ((medio (/ (+ bajo alto) 2.0)))
      (cond ((or (<= (- alto bajo) (* TOLERANCIA alto)) (>= iter MAX-ITER)) medio)
            ((> (v-at medio) v-obj) (biseccion medio alto (+ iter 1)))
            (else (biseccion bajo medio (+ iter 1))))))
  (if (<= (v-at 0.0) v-obj)
      0.0
      (let ((intervalo (acotar 0.0 1.0)))
        (biseccion (car intervalo) (cdr intervalo) 0))))

;;; ---------- Solucion analitica ----------

(define (v-analitica beta peso t)
  (if (= beta 0.0)
      (* G t)
      (* (/ peso beta) (- 1.0 (exp (- (/ (* beta G t) peso)))))))

(define (x-analitica beta peso t)
  (if (= beta 0.0)
      (/ (* G t t) 2.0)
      (let ((c (/ peso (* beta G))))
        (* (/ peso beta) (+ t (* c (exp (- (/ t c)))) (- c))))))

;;; ---------- Salida ----------

(define (fila beta peso t v x)
  (format #f "~10,3f ~12,6f ~12,6f ~12,4f ~12,4f"
          t v (v-analitica beta peso t) x (x-analitica beta peso t)))

;; Lista de lineas de la tabla: 10 puntos en el transitorio (5 tau),
;; ~FILAS-TABLA en el resto, y el punto de aterrizaje.
(define (tabla beta peso altura t-suelo v-suelo)
  (let* ((h (paso-temporal beta peso))
         (t-trans (if (> beta 0.0) (/ (* 5.0 peso) (* beta G)) 0.0))
         (intervalo-largo (/ t-suelo FILAS-TABLA))
         (siguiente-muestra
          (lambda (proxima t)
            (if (< t t-trans)
                (+ proxima (/ t-trans 10.0))
                (+ proxima intervalo-largo))))
         (ultima (fila beta peso t-suelo v-suelo altura)))
    (let iterar ((e estado-inicial) (proxima 0.0) (acumuladas '()))
      (if (>= (posicion e) altura)
          (reverse (cons ultima acumuladas))
          (let ((t (tiempo e))
                (siguiente (paso-rk4 h beta peso e)))
            (if (>= t (- proxima (/ h 2.0)))
                (iterar siguiente
                        (siguiente-muestra proxima t)
                        (cons (fila beta peso t (velocidad e) (posicion e))
                              acumuladas))
                (iterar siguiente proxima acumuladas)))))))

(define (resultados masa-p masa-e altura peso beta t-suelo v-suelo)
  (append
   (list ""
         "=== RESULTADOS ==="
         (format #f "Masa paracaidista       : ~,2f kg" masa-p)
         (format #f "Masa equipo             : ~,2f kg" masa-e)
         (format #f "Altura de salto         : ~,2f m" altura)
         (format #f "Peso combinado W        : ~,4f N" peso)
         (format #f "Velocidad objetivo      : ~,6f m/s (8 km/h)" V-OBJETIVO)
         (format #f "Constante beta          : ~,6f N*s/m  (~,6f kgf*s/m)"
                 beta (/ beta G)))
   (if (> beta 0.0)
       (list (format #f "Velocidad limite W/beta : ~,6f m/s" (/ peso beta)))
       '())
   (list (format #f "Tiempo de caida         : ~,4f s" t-suelo)
         (format #f "Velocidad al aterrizar  : ~,6f m/s = ~,6f km/h"
                 v-suelo (* v-suelo 3.6)))))

(define (imprimir-lineas lineas)
  (for-each (lambda (l) (display l) (newline)) lineas))

;;; ---------- Entrada ----------

;; Lee un numero real positivo; repite hasta obtener uno valido.
(define (leer-positivo mensaje)
  (display mensaje)
  (force-output)
  (let ((linea (read-line)))
    (if (eof-object? linea)
        (begin (newline)
               (display "Entrada terminada sin un valor valido.")
               (newline)
               (exit 1))
        (let ((n (string->number (string-trim-both linea))))
          (if (and n (real? n) (> n 0))
              (exact->inexact n)
              (begin (display "  Debe ser un numero mayor que cero.")
                     (newline)
                     (leer-positivo mensaje)))))))

;;; ---------- Programa principal ----------

(define (main)
  (display "Caida amortiguada - Runge-Kutta 4 (Scheme)")
  (newline)
  (let* ((masa-p (leer-positivo "Peso del paracaidista (kg): "))
         (masa-e (leer-positivo "Peso de la impedimenta (kg): "))
         (altura (leer-positivo "Altura de salto (m): "))
         (peso   (peso-total masa-p masa-e))
         (beta   (buscar-beta peso altura V-OBJETIVO))
         (aterrizaje (simular-caida beta peso altura))
         (t-suelo (car aterrizaje))
         (v-suelo (cdr aterrizaje)))
    (imprimir-lineas (resultados masa-p masa-e altura peso beta t-suelo v-suelo))
    (newline)
    (imprimir-lineas (list (format #f "~10@a ~12@a ~12@a ~12@a ~12@a"
                                   "t [s]" "v RK4" "v exacta" "x RK4" "x exacta")))
    (imprimir-lineas (tabla beta peso altura t-suelo v-suelo))))

(main)
