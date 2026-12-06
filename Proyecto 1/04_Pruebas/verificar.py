"""Compilar y ejecutar los mismos casos funcionales en compiladores disponibles."""
from pathlib import Path
import shutil, subprocess, tempfile, sys
ROOT = Path(__file__).resolve().parent.parent / '03_Codigo_Fuente'
CASES = [
 ('CP-01','80\n50\n1500','OK'),('CP-02','60\n30\n1000','OK'),
 ('CP-03','100\n70\n2000','OK'),('CP-04','80\n0\n1500','OK'),
 ('CP-05','-80\n50\n1500','ENTRADA_INVALIDA'),('CP-06','80\n-50\n1500','ENTRADA_INVALIDA'),
 ('CP-07','80\n50\n0','ENTRADA_INVALIDA'),('CP-08','80\n50\n-1500','ENTRADA_INVALIDA'),
 ('CP-09','texto\n50\n1500','ENTRADA_INVALIDA'),('CP-10','80\n50\n0.1','SIN_SOLUCION'),
 ('CP-11','80\n50\n0.25169','OK'),('CP-12','80\n50\n1','OK')]
failed=0; skipped=0
with tempfile.TemporaryDirectory() as tmp:
    for lang,compiler,src,flags in [
        ('C','gcc','C/caida_amortiguada.c',['-std=c11','-O2','-Wall','-Wextra','-Wpedantic']),
        ('FORTRAN','gfortran','Fortran/caida_amortiguada.f90',['-std=f2008','-O2','-Wall','-Wextra','-fcheck=all']),
        ('Pascal','fpc','Pascal/caida_amortiguada.pas',['-Mobjfpc','-O2','-vw'])]:
        if not shutil.which(compiler):
            print(lang, 'NO EJECUTADO: compilador no disponible'); skipped+=1; continue
        d=Path(tmp)/lang; d.mkdir(); exe=d/'caida.exe'
        source=d/Path(src).name; shutil.copy(ROOT/src,source)
        cmd=[compiler,*flags,str(source)]
        cmd += ['-o'+str(exe)] if lang=='Pascal' else ['-o',str(exe)]
        if lang=='C':cmd+=['-lm']
        build=subprocess.run(cmd,cwd=d,capture_output=True,text=True)
        if build.returncode!=0:
            print(lang,'ERROR DE COMPILACION',build.stdout,build.stderr);failed+=1;continue
        for name,data,expected in CASES:
            run=subprocess.run([str(exe)],input=data+'\n',cwd=d,text=True,capture_output=True,timeout=30)
            v=dict((k,x.strip()) for k,x in (l.split('=',1) for l in run.stdout.splitlines() if '=' in l))
            ok=v.get('estado')==expected and run.returncode==(0 if expected=='OK' else 1)
            if ok and expected=='OK':
                ok=float(v['error_m_s'])<=0.001 and abs(float(v['distancia_m'])-float(data.splitlines()[-1]))<1e-8
            print(lang,name,'PASS' if ok else 'FAIL')
            failed+=not ok
print(f'Fallos: {failed}; compiladores ausentes: {skipped}')
sys.exit(1 if failed else 2 if skipped else 0)
