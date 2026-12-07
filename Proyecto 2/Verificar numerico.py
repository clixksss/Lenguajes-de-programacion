"""Verificacion numerica independiente (port en Python) de las versiones Haskell y Scheme."""
import math
g=9.81; vobj=8/3.6; hmax=0.01; tol=1e-6
def paso(beta,W): return min(hmax,W/(beta*g)/20) if beta>0 else hmax
def rk4(h,beta,W,t,v,x):
    f=lambda vv:g*(1-beta*vv/W)
    k1v=h*f(v);k1x=h*v
    k2v=h*f(v+k1v/2);k2x=h*(v+k1v/2)
    k3v=h*f(v+k2v/2);k3x=h*(v+k2v/2)
    k4v=h*f(v+k3v);k4x=h*(v+k3v)
    return t+h,v+(k1v+2*k2v+2*k3v+k4v)/6,x+(k1x+2*k2x+2*k3x+k4x)/6
def sim(beta,W,H):
    h=paso(beta,W);t=v=x=0.0
    while True:
        t1,v1,x1=rk4(h,beta,W,t,v,x)
        if x1>=H:
            s=(H-x)/(x1-x);return t+s*(t1-t),v+s*(v1-v)
        t,v,x=t1,v1,x1
def buscar(W,H):
    vat=lambda b:sim(b,W,H)[1]
    if vat(0)<=vobj:return 0.0
    lo,hi=0.0,1.0
    while vat(hi)>vobj: lo,hi=hi,2*hi
    it=0
    while not(hi-lo<=tol*hi or it>=200):
        m=(lo+hi)/2
        if vat(m)>vobj: lo=m
        else: hi=m
        it+=1
    return (lo+hi)/2
def lambertw0(z):
    w=-0.5 if z<-0.25 else 0.0
    for _ in range(200):
        e=math.exp(w); w2=w-(w*e-z)/(e*(w+1)-(w+2)*(w*e-z)/(2*w+2))
        if abs(w2-w)<1e-15: return w2
        w=w2
    return w
def cerrada(W,H):
    # beta tal que v(T)=vobj con x(T)=H, forma cerrada de T via Lambert W
    def T_of(beta):
        u=W/beta;tau=W/(beta*g);c=H/u+tau
        return c+tau*lambertw0(-math.exp(-c/tau))
    def v_of(beta):
        T=T_of(beta);return (W/beta)*(1-math.exp(-T*beta*g/W)),T
    lo,hi=1e-6,1e6
    for _ in range(200):
        m=math.sqrt(lo*hi)
        if v_of(m)[0]>vobj: lo=m
        else: hi=m
    b=(lo+hi)/2;return b,v_of(b)
for mp,me,H in [(80,50,1500),(60,30,1000),(100,70,2000),(80,0,1500),(80,50,1)]:
    W=(mp+me)*g;b=buscar(W,H);T,v=sim(b,W,H);bc,(vc,Tc)=cerrada(W,H)
    print(f"{mp},{me},{H}: beta_rk4={b:.6f} T={T:.4f} v={v:.6f} km/h={v*3.6:.6f} | cerrada beta={bc:.6f} T={Tc:.4f} v={vc*3.6:.6f}km/h | W/v={W/vobj:.6f}")