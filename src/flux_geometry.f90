!flux 2d geometry module 
!max wood
!version : 1.0.0
!updated : 19-11-26

!module 
module flux_geometry
use flux_data
contains

!edge volume ===============
function edge_volume(v1,v2) result(aseg) !+ve area for CCW oriented shapes
implicit none 

!variables - import
real(dp) :: v1(2),v2(2)

!result
real(dp) :: aseg

!segment area
aseg = 0.5d0*(v1(1)*v2(2) - v2(1)*v1(2))
return 
end function edge_volume

!edge volume (complex) ===============
function edge_volume_cpx(v1,v2) result(aseg) !+ve area for CCW oriented shapes
implicit none 

!variables - import
complex(dp) :: v1(2),v2(2)

!result
complex(dp) :: aseg

!segment area
aseg = 0.5d0*(v1(1)*v2(2) - v2(1)*v1(2))
return 
end function edge_volume_cpx

!change basis =========================
function change_basis(Ma2b,va) result(vb)
implicit none
!$acc routine seq

!variables - inout
real(dp) :: va(2),vb(2)
real(dp) :: Ma2b(2,2)

!evaluate 
vb(1) = Ma2b(1,1)*va(1) + Ma2b(1,2)*va(2)
vb(2) = Ma2b(2,1)*va(1) + Ma2b(2,2)*va(2)
return 
end function change_basis

!change basis (complex) =========================
function change_basis_cpx(Ma2b,va) result(vb)
implicit none
!$acc routine seq

!variables - inout
complex(dp) :: va(2),vb(2)
complex(dp) :: Ma2b(2,2)

!evaluate 
vb(1) = Ma2b(1,1)*va(1) + Ma2b(1,2)*va(2)
vb(2) = Ma2b(2,1)*va(1) + Ma2b(2,2)*va(2)
return 
end function change_basis_cpx

!get change of basis matrices =========================
subroutine get_basis_change_2d(Ma2b,Mb2a,bx,by)
implicit none 
!$acc routine seq

!variables - inout
real(dp) :: bx(2),by(2)
real(dp) :: Ma2b(2,2),Mb2a(2,2)

!variables - local 
real(dp) :: det 

!get transform from b2a (assuming bx and by are represented as vectors in basis a)
Mb2a(1,1) = bx(1)
Mb2a(1,2) = by(1)
Mb2a(2,1) = bx(2)
Mb2a(2,2) = by(2)

!get transform from a2b
det = 1.0d0/(Mb2a(1,1)*Mb2a(2,2) - Mb2a(1,2)*Mb2a(2,1))
Ma2b(1,1) = Mb2a(2,2)*det
Ma2b(1,2) = -Mb2a(1,2)*det
Ma2b(2,1) = -Mb2a(2,1)*det
Ma2b(2,2) = Mb2a(1,1)*det
return 
end subroutine get_basis_change_2d

!get change of basis matrices (complex) =========================
subroutine get_basis_change_2d_cpx(Ma2b,Mb2a,bx,by)
implicit none 
!$acc routine seq

!variables - inout
complex(dp) :: bx(2),by(2)
complex(dp) :: Ma2b(2,2),Mb2a(2,2)

!variables - local 
complex(dp) :: det 

!get transform from b2a (assuming bx and by are represented as vectors in basis a)
Mb2a(1,1) = bx(1)
Mb2a(1,2) = by(1)
Mb2a(2,1) = bx(2)
Mb2a(2,2) = by(2)

!get transform from a2b
det = 1.0d0/(Mb2a(1,1)*Mb2a(2,2) - Mb2a(1,2)*Mb2a(2,1))
Ma2b(1,1) = Mb2a(2,2)*det
Ma2b(1,2) = -Mb2a(1,2)*det
Ma2b(2,1) = -Mb2a(2,1)*det
Ma2b(2,2) = Mb2a(1,1)*det
return 
end subroutine get_basis_change_2d_cpx

end module flux_geometry
