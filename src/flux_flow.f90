!flux flow equation module
!max wood
!version : 2.0.1
!updated : 16-12-26

!module 
module flux_flow
use flux_data
contains 

!speed of sound ===============
function speed_of_sound(p,rho,gamma) result(c)
implicit none 
!$acc routine seq

!variables - inout 
real(dp) :: p,rho,gamma,c 

!evaluate 
c = sqrt(gamma*(p/rho))
return 
end function speed_of_sound

!speed of sound (complex) ===============
function speed_of_sound_cpx(p,rho,gamma) result(c)
implicit none 
!$acc routine seq

!variables - inout 
complex(dp) :: p,rho,gamma,c 

!evaluate 
c = sqrt(gamma*(p/rho))
return 
end function speed_of_sound_cpx

!pressure coefficient ===============
function pressure_coefficient(p,options) result(cp)
implicit none 
!$acc routine seq

!variables - inout 
real(dp) :: p,cp
type(options_type) :: options 

!evaluate
cp =  ((p/options%pinf) - 1.0d0)/(0.5d0*options%gamma*options%machinf*options%machinf)
return 
end function pressure_coefficient 

!energy ===============
function energy(p,rho,vel,gamma) result(e)
implicit none 
!$acc routine seq

!variables - inout 
real(dp) :: p,rho,vel,gamma,e 

!evaluate 
e = (p/((gamma - 1.0d0)*rho)) + 0.5d0*vel*vel
return 
end function energy

!energy (complex) ===============
function energy_cpx(p,rho,vel,gamma) result(e)
implicit none 
!$acc routine seq

!variables - inout 
complex(dp) :: p,rho,vel,gamma,e 

!evaluate 
e = (p/((gamma - 1.0d0)*rho)) + 0.5d0*vel*vel
return 
end function energy_cpx

!stagnation pressure ===============
function stagnation_pressure(p,mach,gamma) result(p0)
implicit none 

!variables - inout 
real(dp) :: p,mach,gamma,p0 

!evaluate
p0 = p*(1.0d0 + 0.5d0*(gamma - 1.0d0)*mach*mach)**(gamma/(gamma - 1.0d0))
return 
end function stagnation_pressure 

!stagnation density ===============
function stagnation_density(rho,mach,gamma) result(rho0)
implicit none 

!variables - inout 
real(dp) :: rho,mach,gamma,rho0 

!evaluate
rho0 = rho*(1.0d0 + 0.5d0*(gamma - 1.0d0)*mach*mach)**(gamma/(gamma - 1.0d0))
return 
end function stagnation_density

!stagnation temperature ===============
function stagnation_temperature(temp,mach,gamma) result(temp0)
implicit none 

!variables - inout 
real(dp) :: temp,mach,gamma,temp0 

!evaluate
temp0 = temp*(1.0d0 + 0.5d0*(gamma - 1.0d0)*mach*mach)
return 
end function stagnation_temperature

!primative to conservative variables ===============
subroutine prim2con(rho,u,v,p,gamma,w1,w2,w3,w4)
implicit none 
!$acc routine seq

!variables - inout
real(dp) :: rho,u,v,p,gamma,w1,w2,w3,w4

!evaluate
w1 = rho
w2 = rho*u 
w3 = rho*v  
w4 = rho*energy(p,rho,sqrt(u*u + v*v),gamma)
return 
end subroutine prim2con

!primative to conservative variables (complex) ===============
subroutine prim2con_cpx(rho,u,v,p,gamma,w1,w2,w3,w4)
implicit none 
!$acc routine seq

!variables - inout
complex(dp) :: rho,u,v,p,gamma,w1,w2,w3,w4

!evaluate
w1 = rho
w2 = rho*u 
w3 = rho*v  
w4 = rho*energy_cpx(p,rho,sqrt(u*u + v*v),gamma)
return 
end subroutine prim2con_cpx

!conservative to primative variables ===============
subroutine con2prim(rho,u,v,p,e,gamma,w1,w2,w3,w4)
implicit none 
!$acc routine seq

!variables - inout
real(dp) :: rho,u,v,p,e,gamma,w1,w2,w3,w4

!variables - local 
real(dp) :: vel2

!evaluate
rho = w1
u = w2/w1
v = w3/w1
e = w4/w1
vel2 = u*u + v*v 
p = (e - 0.5d0*vel2)*(gamma - 1.0)*w1
return 
end subroutine con2prim

!conservative to primative variables (complex) ===============
subroutine con2prim_cpx(rho,u,v,p,e,gamma,w1,w2,w3,w4)
implicit none 
!$acc routine seq

!variables - inout
complex(dp) :: rho,u,v,p,e,gamma,w1,w2,w3,w4

!variables - local 
complex(dp) :: vel2

!evaluate
rho = w1
u = w2/w1
v = w3/w1
e = w4/w1
vel2 = u*u + v*v 
p = (e - 0.5d0*vel2)*(gamma - 1.0)*w1
return 
end subroutine con2prim_cpx

end module flux_flow 