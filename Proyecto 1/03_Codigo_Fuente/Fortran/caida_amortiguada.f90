! IC4700 - Caida amortiguada. Fortran 2008.
module modelo
  use iso_fortran_env, only: real64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  real(real64), parameter :: g=9.81_real64, target=8.0_real64/3.6_real64, tol=0.001_real64
  integer, parameter :: max_steps=2000000, max_iter=100
  type :: state
    real(real64) :: x=0, v=0
  end type
  type :: landing
    type(state) :: s
    real(real64) :: t=0
    logical :: ok=.false.
  end type
contains
  ! NS-02
  logical function read_number(prompt,value) result(ok)
    character(*), intent(in) :: prompt
    real(real64), intent(out) :: value
    character(256) :: line
    integer :: ios
    print '(A)', prompt
    read(*,'(A)',iostat=ios) line
    ok=.false.; value=0
    if(ios==0) then
      line=trim(adjustl(line))
      if(len_trim(line)>0 .and. verify(trim(line),'0123456789+-.eE')==0) then
        read(line,*,iostat=ios) value
        if(ios==0) ok=ieee_is_finite(value)
      end if
    end if
  end function
  ! NS-03
  logical function valid(p,e,h)
    real(real64), intent(in) :: p,e,h
    valid=p>0 .and. e>=0 .and. h>0 .and. ieee_is_finite(p+e) .and. ieee_is_finite((p+e)*g)
  end function
  ! NS-04
  function derivatives(s,m,beta) result(k)
    type(state), intent(in) :: s
    real(real64), intent(in) :: m,beta
    type(state) :: k
    k=state(s%v,g-(beta/m)*s%v)
  end function
  ! NS-05
  function rk4(s,m,beta,h) result(z)
    type(state), intent(in) :: s
    real(real64), intent(in) :: m,beta,h
    type(state) :: k1,k2,k3,k4,z
    k1=derivatives(s,m,beta)
    k2=derivatives(state(s%x+h*k1%x/2,s%v+h*k1%v/2),m,beta)
    k3=derivatives(state(s%x+h*k2%x/2,s%v+h*k2%v/2),m,beta)
    k4=derivatives(state(s%x+h*k3%x,s%v+h*k3%v),m,beta)
    z=state(s%x+h*(k1%x+2*k2%x+2*k3%x+k4%x)/6,s%v+h*(k1%v+2*k2%v+2*k3%v+k4%v)/6)
  end function
  ! NS-06: unidad de archivo opcional.
  function simulate(m,H,beta,h0,trace) result(r)
    real(real64), intent(in) :: m,H,beta,h0
    integer, optional, intent(in) :: trace
    type(landing) :: r
    type(state) :: s,z,tmp
    real(real64) :: t,step,next,dt,a,b,q
    integer :: n,j
    logical :: ok
    s=state(0.0_real64,0.0_real64); t=0; step=h0; next=1; n=0; ok=.true.
    if(beta>0) step=min(h0,0.5_real64/(beta/m))
    if(present(trace)) then
      write(trace,'(A)') 't_s,x_m,v_m_s','0,0,0'
    end if
    do while(s%x<H .and. n<max_steps .and. ok)
      z=rk4(s,m,beta,step); dt=step
      if(.not.ieee_is_finite(z%x) .or. .not.ieee_is_finite(z%v) .or. z%x<=s%x) ok=.false.
      if(ok) then
        if(z%x>=H) then
          a=0; b=step
          do j=1,40
            q=(a+b)/2; tmp=rk4(s,m,beta,q)
            if(tmp%x<H) then
              a=q
            else
              b=q
            end if
          end do
          dt=(a+b)/2; z=rk4(s,m,beta,dt); z%x=H
        end if
        s=z; t=t+dt; n=n+1
        if(present(trace)) then
          if(t>=next .or. s%x>=H) then
            write(trace,'(ES24.16,",",ES24.16,",",ES24.16)') t,s%x,s%v
            next=real(floor(t),real64)+1
          end if
        end if
      end if
    end do
    r=landing(s,t,ok .and. s%x>=H)
  end function
  ! NS-07
  subroutine search(m,H,step,beta,n,status,trace)
    real(real64), intent(in) :: m,H,step
    real(real64), intent(out) :: beta
    integer, intent(out) :: n,status
    integer, intent(in) :: trace
    real(real64) :: lo,hi,err
    type(landing) :: r
    logical :: found
    integer :: expansions
    expansions=0
    lo=0; hi=m; n=0; beta=0; status=1; found=.false.
    write(trace,'(A)') 'iter,beta_kg_s,v_m_s,error_m_s'
    r=simulate(m,H,lo,step)
    if(.not.r%ok .or. .not.ieee_is_finite(hi)) then
      status=-1
    else if(r%s%v<target-tol) then
      status=0
    else if(abs(r%s%v-target)<=tol) then
      found=.true.
    end if
    if(status==1 .and. .not.found) then
      r=simulate(m,H,hi,step)
      do while(r%ok .and. r%s%v>target .and. expansions<max_iter .and. ieee_is_finite(hi*2))
        lo=hi; hi=hi*2; expansions=expansions+1; r=simulate(m,H,hi,step)
      end do
      if(.not.r%ok .or. r%s%v>target) status=-1
    end if
    do while(status==1 .and. .not.found .and. n<max_iter)
      beta=lo+(hi-lo)/2; r=simulate(m,H,beta,step); n=n+1
      if(.not.r%ok) then
        status=-1
      else
        err=r%s%v-target
        write(trace,'(I0,",",ES24.16,",",ES24.16,",",ES24.16)') n,beta,r%s%v,err
        if(abs(err)<=tol) then
          found=.true.
        else if(err>0) then
          lo=beta
        else
          hi=beta
        end if
      end if
    end do
    if(status==1 .and. .not.found) status=-1
  end subroutine
  ! NS-08
  subroutine show(m,beta,r,n)
    real(real64), intent(in) :: m,beta
    type(landing), intent(in) :: r
    integer, intent(in) :: n
    print '(A)', 'estado=OK'
    print '(A,F24.10)', 'masa_kg=',m,'beta_kg_s=',beta,'tiempo_s=',r%t, &
      'velocidad_m_s=',r%s%v,'velocidad_km_h=',r%s%v*3.6_real64,'distancia_m=',r%s%x, &
      'error_m_s=',abs(r%s%v-target)
    print '(A,I0)', 'iteraciones=',n
    if(beta>0) then
      print '(A,F24.10)', 'terminal_m_s=',m*g/beta
    else
      print '(A)', 'terminal_m_s=NA'
    end if
  end subroutine
end module
! NS-01
program caida_amortiguada
  use modelo
  implicit none
  real(real64) :: p,e,H,beta
  real(real64), parameter :: step=0.01_real64
  integer :: n,status,u,ios
  logical :: ok
  type(landing) :: r
  ok=read_number('Masa del paracaidista (kg):',p)
  if(ok) ok=read_number('Masa del equipamiento (kg):',e)
  if(ok) ok=read_number('Altura del salto (m):',H)
  if(ok) ok=valid(p,e,H)
  status=-2
  if(ok) then
    open(newunit=u,file='biseccion.csv',status='replace',action='write',iostat=ios)
    status=-1
    if(ios==0) then
      call search(p+e,H,step,beta,n,status,u); close(u)
      if(status==1) then
        open(newunit=u,file='trayectoria.csv',status='replace',action='write',iostat=ios)
        if(ios==0) then
          r=simulate(p+e,H,beta,step,u); close(u)
          if(r%ok) then
            call show(p+e,beta,r,n)
          else
            status=-1
          end if
        else
          status=-1
        end if
      end if
    end if
    if(status==0) print '(A)', 'estado=SIN_SOLUCION'
    if(status==-1) print '(A)', 'estado=LIMITE_NUMERICO_O_ARCHIVO'
  else
    print '(A)', 'estado=ENTRADA_INVALIDA'
  end if
  if(status/=1) stop 1
end program
