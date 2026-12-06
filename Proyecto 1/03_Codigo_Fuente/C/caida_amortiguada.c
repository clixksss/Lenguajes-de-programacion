/* IC4700 - Caida amortiguada. C11, programacion estructurada. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <ctype.h>
#include <errno.h>
#define G 9.81
#define TARGET (8.0/3.6)
#define TOL 0.001
#define MAX_STEPS 2000000
#define MAX_ITER 100

typedef struct { double x, v; } State;
typedef struct { State s; double t; int ok; } Landing;

/* NS-02: entrada, sin variables globales mutables. */
static int read_number(const char *prompt, double *value) {
    char line[256], *end;
    printf("%s\n", prompt);
    if (!fgets(line, sizeof line, stdin)) return 0;
    errno = 0; *value = strtod(line, &end);
    if (end == line || errno || !isfinite(*value)) return 0;
    while (isspace((unsigned char)*end)) ++end;
    return *end == '\0';
}
/* NS-03 */
static int valid(double p, double e, double H) {
    return p > 0 && e >= 0 && H > 0 && isfinite(p+e) && isfinite((p+e)*G);
}
/* NS-04 */
static State derivatives(State s, double m, double beta) {
    return (State){s.v, G-(beta/m)*s.v};
}
/* NS-05: las derivadas k no incluyen h. */
static State rk4(State s, double m, double beta, double h) {
    State k1=derivatives(s,m,beta);
    State k2=derivatives((State){s.x+h*k1.x/2,s.v+h*k1.v/2},m,beta);
    State k3=derivatives((State){s.x+h*k2.x/2,s.v+h*k2.v/2},m,beta);
    State k4=derivatives((State){s.x+h*k3.x,s.v+h*k3.v},m,beta);
    return (State){s.x+h*(k1.x+2*k2.x+2*k3.x+k4.x)/6,
                   s.v+h*(k1.v+2*k2.v+2*k3.v+k4.v)/6};
}
/* NS-06: ajuste del ultimo paso por biseccion temporal. */
static Landing simulate(double m,double H,double beta,double h0,FILE *trace) {
    State s={0,0}; double t=0, h=h0, next=1; int n=0,ok=1;
    if(beta>0) h=fmin(h0,0.5/(beta/m));
    if(trace) fprintf(trace,"t_s,x_m,v_m_s\n0,0,0\n");
    while(s.x<H && n<MAX_STEPS && ok) {
        State z=rk4(s,m,beta,h); double dt=h;
        if(!isfinite(z.x)||!isfinite(z.v)||z.x<=s.x) ok=0;
        if(ok) {
            if(z.x>=H) {
                double a=0,b=h;
                for(int j=0;j<40;j++) {
                    double q=(a+b)/2;
                    if(rk4(s,m,beta,q).x<H) a=q; else b=q;
                }
                dt=(a+b)/2; z=rk4(s,m,beta,dt); z.x=H;
            }
            s=z; t+=dt; n++;
            if(trace && (t>=next || s.x>=H)) {
                fprintf(trace,"%.12g,%.12g,%.12g\n",t,s.x,s.v);
                next=floor(t)+1;
            }
        }
    }
    return (Landing){s,t,ok && s.x>=H};
}
/* NS-07: 0 = sin solucion, -1 = limite numerico, 1 = exito. */
static int search(double m,double H,double h,double *beta,int *iterations,FILE *trace) {
    double lo=0,hi=m,err=0; int status=1,found=0,expansions=0;
    Landing r=simulate(m,H,lo,h,NULL); *iterations=0; *beta=0;
    if(trace) fprintf(trace,"iter,beta_kg_s,v_m_s,error_m_s\n");
    if(!r.ok || !isfinite(hi)) status=-1;
    else if(r.s.v<TARGET-TOL) status=0;
    else if(fabs(r.s.v-TARGET)<=TOL) found=1;
    if(status==1 && !found) {
        r=simulate(m,H,hi,h,NULL);
        while(r.ok && r.s.v>TARGET && expansions<MAX_ITER && isfinite(hi*2)) {
            lo=hi; hi*=2; ++expansions; r=simulate(m,H,hi,h,NULL);
        }
        if(!r.ok || r.s.v>TARGET) status=-1;
    }
    while(status==1 && !found && *iterations<MAX_ITER) {
        *beta=lo+(hi-lo)/2; r=simulate(m,H,*beta,h,NULL); ++*iterations;
        if(!r.ok) status=-1;
        else {
            err=r.s.v-TARGET;
            if(trace) fprintf(trace,"%d,%.12g,%.12g,%.12g\n",*iterations,*beta,r.s.v,err);
            if(fabs(err)<=TOL) found=1;
            else if(err>0) lo=*beta; else hi=*beta;
        }
    }
    if(status==1 && !found) status=-1;
    return status;
}
/* NS-08 */
static void show(double m,double beta,Landing r,int n) {
    printf("estado=OK\nmasa_kg=%.10f\nbeta_kg_s=%.10f\ntiempo_s=%.10f\nvelocidad_m_s=%.10f\nvelocidad_km_h=%.10f\ndistancia_m=%.10f\nerror_m_s=%.10f\niteraciones=%d\n",m,beta,r.t,r.s.v,r.s.v*3.6,r.s.x,fabs(r.s.v-TARGET),n);
    if(beta>0) printf("terminal_m_s=%.10f\n",m*G/beta); else puts("terminal_m_s=NA");
}
/* NS-01 */
int main(void) {
    double p=0,e=0,H=0,beta; int n,status=0; const double h=0.01;
    if(read_number("Masa del paracaidista (kg):",&p) && read_number("Masa del equipamiento (kg):",&e) && read_number("Altura del salto (m):",&H) && valid(p,e,H)) {
        FILE *b=fopen("biseccion.csv","w");
        if(b) {
            status=search(p+e,H,h,&beta,&n,b); fclose(b);
            if(status==1) {
                FILE *f=fopen("trayectoria.csv","w");
                if(f) { Landing r=simulate(p+e,H,beta,h,f); fclose(f); if(r.ok) show(p+e,beta,r,n); else status=-1; }
                else status=-1;
            }
        } else status=-1;
        if(status==0) puts("estado=SIN_SOLUCION");
        if(status==-1) puts("estado=LIMITE_NUMERICO_O_ARCHIVO");
    } else { puts("estado=ENTRADA_INVALIDA"); status=-2; }
    return status==1 ? 0 : 1;
}
