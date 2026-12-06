{ IC4700 - Caida amortiguada. Free Pascal, modo ObjFPC. }
program CaidaAmortiguada;
{$mode objfpc}{$H+}
uses SysUtils, Math;
const
  G = 9.81;
  Target = 8.0 / 3.6;
  Tol = 0.001;
  MaxSteps = 2000000;
  MaxIter = 100;
type
  TState = record x, v: Double; end;
  TLanding = record s: TState; t: Double; ok: Boolean; end;
  PText = ^Text;

function Finite(a: Double): Boolean;
begin
  Result := not (IsNan(a) or IsInfinite(a));
end;

{ NS-02 }
function ReadNumber(const prompt: String; out value: Double): Boolean;
var line: String; code, i: Integer;
begin
  WriteLn(prompt); value := 0; Result := False;
  if not EOF(Input) then begin
    ReadLn(line); line := Trim(line); Result := Length(line) > 0;
    for i := 1 to Length(line) do
      if not (line[i] in ['0'..'9','+','-','.','e','E']) then Result := False;
    if Result then begin
      Val(line, value, code);
      Result := (code = 0) and Finite(value);
    end;
  end;
end;
{ NS-03 }
function Valid(p,e,H: Double): Boolean;
begin
  Result := (p>0) and (e>=0) and (H>0) and Finite(p+e) and Finite((p+e)*G);
end;

function MakeState(x,v: Double): TState;
begin
  Result.x := x; Result.v := v;
end;
{ NS-04 }
function Derivatives(s: TState; m,beta: Double): TState;
begin
  Result := MakeState(s.v,G-(beta/m)*s.v);
end;
{ NS-05 }
function RK4(s: TState; m,beta,h: Double): TState;
var k1,k2,k3,k4: TState;
begin
  k1 := Derivatives(s,m,beta);
  k2 := Derivatives(MakeState(s.x+h*k1.x/2,s.v+h*k1.v/2),m,beta);
  k3 := Derivatives(MakeState(s.x+h*k2.x/2,s.v+h*k2.v/2),m,beta);
  k4 := Derivatives(MakeState(s.x+h*k3.x,s.v+h*k3.v),m,beta);
  Result := MakeState(s.x+h*(k1.x+2*k2.x+2*k3.x+k4.x)/6,
                      s.v+h*(k1.v+2*k2.v+2*k3.v+k4.v)/6);
end;
{ NS-06 }
function Simulate(m,H,beta,h0: Double; trace: PText): TLanding;
var s,z,tmp: TState; t,step,next,dt,a,b,q: Double; n,j: Integer; ok: Boolean;
begin
  s := MakeState(0,0); t:=0; step:=h0; next:=1; n:=0; ok:=True;
  if beta>0 then step:=Min(h0,0.5/(beta/m));
  if trace<>nil then begin
    WriteLn(trace^,'t_s,x_m,v_m_s'); WriteLn(trace^,'0,0,0');
  end;
  while (s.x<H) and (n<MaxSteps) and ok do begin
    z:=RK4(s,m,beta,step); dt:=step;
    if (not Finite(z.x)) or (not Finite(z.v)) or (z.x<=s.x) then ok:=False;
    if ok then begin
      if z.x>=H then begin
        a:=0; b:=step;
        for j:=1 to 40 do begin
          q:=(a+b)/2; tmp:=RK4(s,m,beta,q);
          if tmp.x<H then a:=q else b:=q;
        end;
        dt:=(a+b)/2; z:=RK4(s,m,beta,dt); z.x:=H;
      end;
      s:=z; t:=t+dt; n:=n+1;
      if trace<>nil then begin
        if (t>=next) or (s.x>=H) then begin
          WriteLn(trace^,t:0:12,',',s.x:0:12,',',s.v:0:12);
          next:=Floor(t)+1;
        end;
      end;
    end;
  end;
  Result.s:=s; Result.t:=t; Result.ok:=ok and (s.x>=H);
end;
{ NS-07 }
function Search(m,H,step: Double; out beta: Double; out n: Integer; var trace: Text): Integer;
var lo,hi,err: Double; r: TLanding; found: Boolean; status,expansions: Integer;
begin
  lo:=0; hi:=m; n:=0; beta:=0; status:=1; found:=False; expansions:=0;
  WriteLn(trace,'iter,beta_kg_s,v_m_s,error_m_s');
  r:=Simulate(m,H,lo,step,nil);
  if (not r.ok) or (not Finite(hi)) then status:=-1
  else if r.s.v<Target-Tol then status:=0
  else if Abs(r.s.v-Target)<=Tol then found:=True;
  if (status=1) and (not found) then begin
    r:=Simulate(m,H,hi,step,nil);
    while r.ok and (r.s.v>Target) and (expansions<MaxIter) and Finite(hi*2) do begin
      lo:=hi; hi:=hi*2; expansions:=expansions+1; r:=Simulate(m,H,hi,step,nil);
    end;
    if (not r.ok) or (r.s.v>Target) then status:=-1;
  end;
  while (status=1) and (not found) and (n<MaxIter) do begin
    beta:=lo+(hi-lo)/2; r:=Simulate(m,H,beta,step,nil); n:=n+1;
    if not r.ok then status:=-1 else begin
      err:=r.s.v-Target;
      WriteLn(trace,n,',',beta:0:12,',',r.s.v:0:12,',',err:0:12);
      if Abs(err)<=Tol then found:=True
      else if err>0 then lo:=beta else hi:=beta;
    end;
  end;
  if (status=1) and (not found) then status:=-1;
  Result:=status;
end;
{ NS-08 }
procedure Show(m,beta: Double; r: TLanding; n: Integer);
begin
  WriteLn('estado=OK'); WriteLn('masa_kg=',m:0:10); WriteLn('beta_kg_s=',beta:0:10);
  WriteLn('tiempo_s=',r.t:0:10); WriteLn('velocidad_m_s=',r.s.v:0:10);
  WriteLn('velocidad_km_h=',r.s.v*3.6:0:10); WriteLn('distancia_m=',r.s.x:0:10);
  WriteLn('error_m_s=',Abs(r.s.v-Target):0:10); WriteLn('iteraciones=',n);
  if beta>0 then WriteLn('terminal_m_s=',m*G/beta:0:10) else WriteLn('terminal_m_s=NA');
end;
{ NS-01 }
var p,e,H,beta: Double; n,status,ios: Integer; ok: Boolean; r: TLanding; f: Text;
begin
  SetExceptionMask([exInvalidOp,exDenormalized,exZeroDivide,exOverflow,exUnderflow,exPrecision]);
  ok:=ReadNumber('Masa del paracaidista (kg):',p);
  if ok then ok:=ReadNumber('Masa del equipamiento (kg):',e);
  if ok then ok:=ReadNumber('Altura del salto (m):',H);
  if ok then ok:=Valid(p,e,H);
  status:=-2;
  if ok then begin
    Assign(f,'biseccion.csv'); {$I-} Rewrite(f); {$I+} ios:=IOResult;
    status:=-1;
    if ios=0 then begin
      status:=Search(p+e,H,0.01,beta,n,f); Close(f);
      if status=1 then begin
        Assign(f,'trayectoria.csv'); {$I-} Rewrite(f); {$I+} ios:=IOResult;
        if ios=0 then begin
          r:=Simulate(p+e,H,beta,0.01,@f); Close(f);
          if r.ok then Show(p+e,beta,r,n) else status:=-1;
        end else status:=-1;
      end;
    end;
    if status=0 then WriteLn('estado=SIN_SOLUCION');
    if status=-1 then WriteLn('estado=LIMITE_NUMERICO_O_ARCHIVO');
  end else WriteLn('estado=ENTRADA_INVALIDA');
  if status<>1 then Halt(1);
end.
