!flux 2d data module 
!max wood
!version : 2.0.0
!updated : 15-11-26

!module 
module flux_data

!data types
use ISO_FORTRAN_ENV, only: in16=>int16
use ISO_FORTRAN_ENV, only: in32=>int32
use ISO_FORTRAN_ENV, only: in64=>int64
use ISO_FORTRAN_ENV, only: sp=>real32 
use ISO_FORTRAN_ENV, only: dp=>real64

!imports 
use io_utilities

!define constant pi 
real(dp) :: pi = 4.0d0*atan(1.0d0)

!define rk weightings
real(dp) :: rk4_alpha(4) = (/1.0d0/4.0d0,1.0d0/3.0d0,1.0d0/2.0d0,1.0d0/) !rk4 

!options type
type options_type
    logical :: cdisplay
    logical, dimension(:), allocatable :: rk_dissipation
    integer(in64) :: niter_max,rk_niter,flux_method_idx
    real(dp) :: cfl,aoadeg,aoarad,gamma,R,k2,k4,residual_convtol,outflow_pratio
    real(dp) :: machinf,tinf,rhoinf,cinf,pinf,velinf,uinf,vinf,p0inf,rho0inf,t0inf
    character(len=:), allocatable :: meshpath,meshname,mode,flux_method,adjoint_objective
end type options_type 

!mesh type
type mesh_type
    integer(in32) :: nvertex,nedge,ncell 
    integer(in32) :: cell_max_nedge,cell_min_nedge,ncell_edges
    integer(in32), dimension(:), allocatable :: edge_order,cell_order
    integer(in32), dimension(:), allocatable :: edges_v1,edges_v2,edges_c1,edges_c2,edges_tag
    integer(in32), dimension(:), allocatable :: cells_edges_start,cells_edges,cells_colour,vertices_colour
    integer(in32), dimension(:), allocatable :: vertex_cells_start,vertex_cells,cells_ncadj
    real(dp) :: cx,cy,cl,cd,rhores,psires
    real(dp), dimension(:), allocatable :: cells_edges_sign,cells_dt,residual,cells_psensor,cells_specrad
    real(dp), dimension(:), allocatable :: edges_length,edges_nx,edges_ny,edges_dx,edges_dy,cells_volume
    real(dp), dimension(:,:), allocatable :: vertices
    real(dp), dimension(:), allocatable :: rho,u,v,p,e,cp,mach
    real(dp), dimension(:), allocatable :: w10,w20,w30,w40,w1,w2,w3,w4,l1,l2,l3,l4
    real(dp), dimension(:), allocatable :: edges_r1,edges_r2,edges_r3,edges_r4
    real(dp), dimension(:), allocatable :: edges_l1,edges_l2,edges_l3,edges_l4
    real(dp), dimension(:), allocatable :: edges_d1,edges_d2,edges_d3,edges_d4,edges_specrad
    real(dp), dimension(:), allocatable :: edges_pn,edges_pd

    real(dp), dimension(:), allocatable :: psi0,psi,psi_rho,psi_u,psi_v,psi_e,psi_dRdw_prd
    real(dp), dimension(:), allocatable :: vertex_derivative_x,vertex_derivative_y
    
end type mesh_type

!mesh type (complex)
type mesh_type_cpx
    integer(in32) :: nvertex,nedge,ncell 
    integer(in32) :: cell_max_nedge,cell_min_nedge,ncell_edges
    integer(in32), dimension(:), allocatable :: edge_order,cell_order
    integer(in32), dimension(:), allocatable :: edges_v1,edges_v2,edges_c1,edges_c2,edges_tag
    integer(in32), dimension(:), allocatable :: cells_edges_start,cells_edges,cells_colour,vertices_colour
    integer(in32), dimension(:), allocatable :: vertex_cells_start,vertex_cells,cells_ncadj
    complex(dp) :: cx,cy,cl,cd,rhores,psires
    complex(dp), dimension(:), allocatable :: cells_edges_sign,cells_dt,residual,cells_psensor,cells_specrad
    complex(dp), dimension(:), allocatable :: edges_length,edges_nx,edges_ny,edges_dx,edges_dy,cells_volume
    complex(dp), dimension(:,:), allocatable :: vertices
    complex(dp), dimension(:), allocatable :: rho,u,v,p,e,cp,mach
    complex(dp), dimension(:), allocatable :: w10,w20,w30,w40,w1,w2,w3,w4,l1,l2,l3,l4
    complex(dp), dimension(:), allocatable :: edges_r1,edges_r2,edges_r3,edges_r4
    complex(dp), dimension(:), allocatable :: edges_l1,edges_l2,edges_l3,edges_l4
    complex(dp), dimension(:), allocatable :: edges_d1,edges_d2,edges_d3,edges_d4,edges_specrad
    complex(dp), dimension(:), allocatable :: edges_pn,edges_pd

    real(dp), dimension(:), allocatable :: psi0,psi,psi_rho,psi_u,psi_v,psi_e,psi_dRdw_prd
    real(dp), dimension(:), allocatable :: vertex_derivative_x,vertex_derivative_y
    
end type mesh_type_cpx


!csc matrix type 
type csc_matrix
    integer(in64) :: nnz,nrow,ncol 
    integer(in64), dimension(:), allocatable :: row,column
    integer(in64), dimension(:), allocatable :: col_pointer
    real(dp), dimension(:), allocatable :: value
end type csc_matrix


!methods
contains

!set default options ===============
subroutine set_default_options(options)

!variables - inout 
type(options_type) :: options 

!general
options%cdisplay = .true.
options%meshpath = 'grid'

!flow conditions
options%aoadeg = 0.0d0 
options%machinf = 0.5d0 
options%gamma = 1.4d0 
options%R = 287.058d0
options%tinf = 288.0d0
options%rhoinf = 1.225d0 
options%outflow_pratio = 0.8d0

!solve options
options%niter_max = 10000
options%cfl = 2.0
options%k2 = 0.5d0 
options%k4 = 0.1d0
options%residual_convtol = -8.0 
options%flux_method = 'vanleer'
options%flux_method_idx = 0

!adjoint options
options%adjoint_objective = 'cd'

!rk options
options%rk_niter = 4
allocate(options%rk_dissipation(options%rk_niter))
options%rk_dissipation(1) = .false.
options%rk_dissipation(2) = .false.
options%rk_dissipation(3) = .false.
options%rk_dissipation(4) = .false.
end subroutine set_default_options

end module flux_data
