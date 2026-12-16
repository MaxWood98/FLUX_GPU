!flux 2d adjoint module 
!max wood
!version : 0.0.5
!updated : 04-07-26

module flux_adjoint
use flux_io
use flux_data
use flux_solve
use ieee_arithmetic
contains 

! !dMdotdW (mass flux objective) ===============
! subroutine mflux_objective(mesh,options,dJdW,dJdX)
! implicit none 

! !variables - inout
! type(flux_mesh) :: mesh 
! type(flux_options) :: options 
! real(dp), dimension(:), allocatable :: dJdW,dJdX

! !variables - local 
! integer(in64) :: cc 
! real(dp) :: dmfluxw1,dmfluxw2,dmfluxw3,dmfluxw4

! !allocate the jacobians
! allocate(dJdW(4*mesh%ncell))
! allocate(dJdX(2*mesh%nvertex))
! dJdW(:) = 0.0d0 
! dJdX(:) = 0.0d0 !this is zero on surfaces as mass flux is not a directly surface driven property (technically non-zero on the measurment surface but we will ignore this)

! !get the conservative variables
! do cc=1,mesh%ncell
!     call prim2con(mesh%rho(cc),mesh%u(cc),mesh%v(cc),mesh%p(cc),options%gamma,mesh%w1(cc),mesh%w2(cc),mesh%w3(cc),mesh%w4(cc))
!     mesh%cp(cc) = pressure_coefficient(mesh%p(cc),options)
! end do 

! !evaluate the jacobian
! do cc=1,mesh%ncell

!     !evaluate the primitive variable gradients
!     call get_drhodw_dvelndw(mesh,options,cc,-3_in64,dmfluxw1,dmfluxw2,dmfluxw3,dmfluxw4)

!     !populate dJdW
!     dJdW(cc) = dmfluxw1
!     dJdW(cc+mesh%ncell) = dmfluxw2
!     dJdW(cc+2*mesh%ncell) = dmfluxw3
!     dJdW(cc+3*mesh%ncell) = dmfluxw4
! end do 
! return 
! end subroutine mflux_objective

! !get drhodw and dvelndw in cell c for edges with the specified boundary condition ===============
! subroutine get_drhodw_dvelndw(mesh,options,c,bc,dmfluxw1,dmfluxw2,dmfluxw3,dmfluxw4)
! implicit none 

! !variables - inout
! integer(in64) :: c,bc
! ! real(dp) :: grhow1,grhow2,grhow3,grhow4,gvelw1,gvelw2,gvelw3,gvelw4

! real(dp) :: dmfluxw1,dmfluxw2,dmfluxw3,dmfluxw4

! type(flux_mesh) :: mesh 
! type(flux_options) :: options 

! !variables - local 
! integer(in64) :: ee 
! integer(in64) :: etgt
! real(dp) :: w1,w2,w3,w4,h
! ! real(dp) :: grho1,grho2,grho3,grho4
! ! real(dp) :: gu1,gu2,gu3,gu4
! ! real(dp) :: gv1,gv2,gv3,gv4
! complex(dp) :: gmf1,gmf2,gmf3,gmf4
! complex(dp) :: rhoc,uc,vc,pc,ec,gammac,velc

! !set the complex step stepsize
! h = 1e-40_dp  

! !get complex gamma
! gammac = cmplx(options%gamma,0.0d0,dp)

! !extract the conservative variables 
! w1 = mesh%w1(c)
! w2 = mesh%w2(c)
! w3 = mesh%w3(c)
! w4 = mesh%w4(c)

! !evaluate the gradient components
! gmf1 = 0.0d0 
! call con2prim_cpx(rhoc,uc,vc,pc,ec,gammac,cmplx(w1,h,dp),cmplx(w2,0.0d0,dp),cmplx(w3,0.0d0,dp),cmplx(w4,0.0d0,dp))
! do ee=1,mesh%cells(c)%nedge
!     etgt = mesh%cells(c)%edge(ee)
!     if (mesh%edges(etgt)%c2 == bc) then 
!         velc = uc*cmplx(mesh%edges(etgt)%nx,0.0d0,dp) + vc*cmplx(mesh%edges(etgt)%ny,0.0d0,dp)
!         gmf1 = gmf1 + rhoc*velc*cmplx(mesh%edges(etgt)%length,0.0d0,dp)
!     end if 
! end do 
! dmfluxw1 = aimag(gmf1)/h

! gmf2 = 0.0d0 
! call con2prim_cpx(rhoc,uc,vc,pc,ec,gammac,cmplx(w1,0.0d0,dp),cmplx(w2,h,dp),cmplx(w3,0.0d0,dp),cmplx(w4,0.0d0,dp))
! do ee=1,mesh%cells(c)%nedge
!     etgt = mesh%cells(c)%edge(ee)
!     if (mesh%edges(etgt)%c2 == bc) then 
!         velc = uc*cmplx(mesh%edges(etgt)%nx,0.0d0,dp) + vc*cmplx(mesh%edges(etgt)%ny,0.0d0,dp)
!         gmf2 = gmf2 + rhoc*velc*cmplx(mesh%edges(etgt)%length,0.0d0,dp)
!     end if 
! end do 
! dmfluxw2 = aimag(gmf2)/h

! gmf3 = 0.0d0 
! call con2prim_cpx(rhoc,uc,vc,pc,ec,gammac,cmplx(w1,0.0d0,dp),cmplx(w2,0.0d0,dp),cmplx(w3,h,dp),cmplx(w4,0.0d0,dp))
! do ee=1,mesh%cells(c)%nedge
!     etgt = mesh%cells(c)%edge(ee)
!     if (mesh%edges(etgt)%c2 == bc) then 
!         velc = uc*cmplx(mesh%edges(etgt)%nx,0.0d0,dp) + vc*cmplx(mesh%edges(etgt)%ny,0.0d0,dp)
!         gmf3 = gmf3 + rhoc*velc*cmplx(mesh%edges(etgt)%length,0.0d0,dp)
!     end if 
! end do 
! dmfluxw3 = aimag(gmf3)/h

! gmf4 = 0.0d0 
! call con2prim_cpx(rhoc,uc,vc,pc,ec,gammac,cmplx(w1,0.0d0,dp),cmplx(w2,0.0d0,dp),cmplx(w3,0.0d0,dp),cmplx(w4,h,dp))
! do ee=1,mesh%cells(c)%nedge
!     etgt = mesh%cells(c)%edge(ee)
!     if (mesh%edges(etgt)%c2 == bc) then 
!         velc = uc*cmplx(mesh%edges(etgt)%nx,0.0d0,dp) + vc*cmplx(mesh%edges(etgt)%ny,0.0d0,dp)
!         gmf4 = gmf4 + rhoc*velc*cmplx(mesh%edges(etgt)%length,0.0d0,dp)
!     end if 
! end do 
! dmfluxw4 = aimag(gmf4)/h



! ! grho1 = aimag(rhoc)/h
! ! gu1 = aimag(uc)/h
! ! gv1 = aimag(vc)/h
! ! call con2prim_cpx(rhoc,uc,vc,pc,ec,gammac,complex(w1,0.0d0),complex(w2,h),complex(w3,0.0d0),complex(w4,0.0d0))
! ! ! grho2 = aimag(rhoc)/h
! ! ! gu2 = aimag(uc)/h
! ! ! gv2 = aimag(vc)/h
! ! call con2prim_cpx(rhoc,uc,vc,pc,ec,gammac,complex(w1,0.0d0),complex(w2,0.0d0),complex(w3,h),complex(w4,0.0d0))
! ! ! grho3 = aimag(rhoc)/h
! ! ! gu3 = aimag(uc)/h
! ! ! gv3 = aimag(vc)/h
! ! call con2prim_cpx(rhoc,uc,vc,pc,ec,gammac,complex(w1,0.0d0),complex(w2,0.0d0),complex(w3,0.0d0),complex(w4,h))
! ! grho4 = aimag(rhoc)/h
! ! gu4 = aimag(uc)/h
! ! gv4 = aimag(vc)/h

! ! !evaluate the sum of the gradients over all target edges in the cell 
! ! gvelw1 = 0.0d0 
! ! gvelw2 = 0.0d0 
! ! gvelw3 = 0.0d0 
! ! gvelw4 = 0.0d0 
! ! grhow1 = 0.0d0 
! ! grhow2 = 0.0d0 
! ! grhow3 = 0.0d0 
! ! grhow4 = 0.0d0 
! ! do ee=1,mesh%cells(c)%nedge
! !     etgt = mesh%cells(c)%edge(ee)
! !     if (mesh%edges(etgt)%c2 == bc) then 
! !         gvelw1 = gvelw1 + (gu1*mesh%edges(etgt)%nx + gv1*mesh%edges(etgt)%ny)*mesh%edges(etgt)%length*mesh%rho(c)*mesh%cells(c)%edge_sign(ee)
! !         gvelw2 = gvelw2 + (gu2*mesh%edges(etgt)%nx + gv2*mesh%edges(etgt)%ny)*mesh%edges(etgt)%length*mesh%rho(c)*mesh%cells(c)%edge_sign(ee)
! !         gvelw3 = gvelw3 + (gu3*mesh%edges(etgt)%nx + gv3*mesh%edges(etgt)%ny)*mesh%edges(etgt)%length*mesh%rho(c)*mesh%cells(c)%edge_sign(ee)
! !         gvelw4 = gvelw4 + (gu4*mesh%edges(etgt)%nx + gv4*mesh%edges(etgt)%ny)*mesh%edges(etgt)%length*mesh%rho(c)*mesh%cells(c)%edge_sign(ee)


! !         grhow1 = grhow1 + grho1*(mesh%u(c)*mesh%edges(etgt)%nx + mesh%v(c)*mesh%edges(etgt)%ny)*mesh%edges(etgt)%length*mesh%cells(c)%edge_sign(ee)
! !         grhow2 = grhow2 + grho2*(mesh%u(c)*mesh%edges(etgt)%nx + mesh%v(c)*mesh%edges(etgt)%ny)*mesh%edges(etgt)%length*mesh%cells(c)%edge_sign(ee)
! !         grhow3 = grhow3 + grho3*(mesh%u(c)*mesh%edges(etgt)%nx + mesh%v(c)*mesh%edges(etgt)%ny)*mesh%edges(etgt)%length*mesh%cells(c)%edge_sign(ee)
! !         grhow4 = grhow4 + grho4*(mesh%u(c)*mesh%edges(etgt)%nx + mesh%v(c)*mesh%edges(etgt)%ny)*mesh%edges(etgt)%length*mesh%cells(c)%edge_sign(ee)
! !     end if 
! ! end do 

! !debug fd check --
! !
! !debug fd check --
! return 
! end subroutine get_drhodw_dvelndw

!dCddW (drag objective) ===============
subroutine cd_objective(mesh,options,dJdW,dJdX)
implicit none 

!variables - inout
type(mesh_type) :: mesh 
type(options_type) :: options 
real(dp), dimension(:), allocatable :: dJdW,dJdX

!variables - local 
integer(in64) :: cc,ee 
real(dp) :: gradc,gw1,gw2,gw3,gw4,wcos,wsin
real(dp) :: dcddp(mesh%ncell)

!allocate the jacobians
allocate(dJdW(4*mesh%ncell))
allocate(dJdX(2*mesh%nvertex))
dJdW(:) = 0.0d0 
dJdX(:) = 0.0d0 

!get the pressure coefficient 
do cc=1,mesh%ncell
    call prim2con(mesh%rho(cc),mesh%u(cc),mesh%v(cc),mesh%p(cc),options%gamma,mesh%w1(cc),mesh%w2(cc),mesh%w3(cc),mesh%w4(cc))
    mesh%cp(cc) = pressure_coefficient(mesh%p(cc),options)
end do 

!set incidence weightings
wcos = cos(options%aoarad)
wsin = sin(options%aoarad)

!contribution from each surface edge (dcx/dcp)*(dcp/dp) = dcddp
mesh%cd = 0.0d0 
dcddp(:) = 0.0d0 
do ee=1,mesh%nedge
    if (mesh%edges_c2(ee) == -1) then 

        !accumulate cd
        mesh%cd = mesh%cd + (wcos*mesh%edges_dy(ee) - wsin*mesh%edges_dx(ee))*mesh%cp(mesh%edges_c1(ee))

        !accumulate dcddp
        gradc = (wcos*mesh%edges_dy(ee) - wsin*mesh%edges_dx(ee))*(2.0d0/(options%gamma*options%pinf*options%machinf*options%machinf))
        dcddp(mesh%edges_c1(ee)) = dcddp(mesh%edges_c1(ee)) + gradc

        !accumulate dJdX x (dcydx -> dcydy = 0)
        dJdX(mesh%edges_v1(ee)) = dJdX(mesh%edges_v1(ee)) + wsin*mesh%cp(mesh%edges_c1(ee))
        dJdX(mesh%edges_v2(ee)) = dJdX(mesh%edges_v2(ee)) - wsin*mesh%cp(mesh%edges_c1(ee)) 

        !accumulate dJdX y (dcxdy -> dcxdx = 0)
        dJdX(mesh%edges_v1(ee)+mesh%nvertex) = dJdX(mesh%edges_v1(ee)+mesh%nvertex) - wcos*mesh%cp(mesh%edges_c1(ee))
        dJdX(mesh%edges_v2(ee)+mesh%nvertex) = dJdX(mesh%edges_v2(ee)+mesh%nvertex) + wcos*mesh%cp(mesh%edges_c1(ee))
    end if 
end do 

!evaluate the jacobian
do cc=1,mesh%ncell

    !evaluate the gradient of pressure wrt to each conservative variable
    call get_dpdw(mesh,options,cc,gw1,gw2,gw3,gw4)

    !populate dJdW
    dJdW(cc) = dcddp(cc)*gw1
    dJdW(cc+mesh%ncell) = dcddp(cc)*gw2
    dJdW(cc+2*mesh%ncell) = dcddp(cc)*gw3
    dJdW(cc+3*mesh%ncell) = dcddp(cc)*gw4
end do 

!display 
if (options%cdisplay) then
    write(*,'(A,f16.14,A)') '    {cd = ',mesh%cd,'}' 
end if 
return 
end subroutine cd_objective

!get dpdw in cell c ===============
subroutine get_dpdw(mesh,options,c,gw1,gw2,gw3,gw4)
implicit none 

!variables - inout
integer(in64) :: c
real(dp) :: gw1,gw2,gw3,gw4
type(mesh_type) :: mesh 
type(options_type) :: options 

!variables - local 
real(dp) :: w1,w2,w3,w4,h
complex(dp) :: rhoc,uc,vc,pc,ec,gammac

!set the complex step stepsize
h = 1e-40_dp  

!get complex gamma
gammac = cmplx(options%gamma,0.0d0,dp)

!extract the conservative variables 
w1 = mesh%w1(c)
w2 = mesh%w2(c)
w3 = mesh%w3(c)
w4 = mesh%w4(c)

!evaluate the gradients 
call con2prim_cpx(rhoc,uc,vc,pc,ec,gammac,cmplx(w1,h,dp),cmplx(w2,0.0d0,dp),cmplx(w3,0.0d0,dp),cmplx(w4,0.0d0,dp))
gw1 = aimag(pc)/h
call con2prim_cpx(rhoc,uc,vc,pc,ec,gammac,cmplx(w1,0.0d0,dp),cmplx(w2,h,dp),cmplx(w3,0.0d0,dp),cmplx(w4,0.0d0,dp))
gw2 = aimag(pc)/h
call con2prim_cpx(rhoc,uc,vc,pc,ec,gammac,cmplx(w1,0.0d0,dp),cmplx(w2,0.0d0,dp),cmplx(w3,h,dp),cmplx(w4,0.0d0,dp))
gw3 = aimag(pc)/h
call con2prim_cpx(rhoc,uc,vc,pc,ec,gammac,cmplx(w1,0.0d0,dp),cmplx(w2,0.0d0,dp),cmplx(w3,0.0d0,dp),cmplx(w4,h,dp))
gw4 = aimag(pc)/h

!debug fd check --
! call con2prim(rhop,up,vp,pp,ep,options%gamma,w1+1e-8,w2,w3,w4)
! print *, (pp - mesh%p(c))/1e-8
!debug fd check --
return 
end subroutine get_dpdw

!colour cells ===============
subroutine colour_cells(mesh,options)
implicit none 

!variables - inout
type(mesh_type) :: mesh
type(options_type) :: options

!variables - local 
logical :: shared_colour
integer(in32) :: ii,cc,ee,ee2
integer(in32) :: colour,cadj,cadj2 

!colour cells 
allocate(mesh%cells_colour(mesh%ncell))
mesh%cells_colour(:) = -1
do cc=1,mesh%ncell

    !initialise colour
    colour = 1

    !check against neighbours and update
    do ii=1,10*mesh%ncell
        shared_colour = .false. 
        do ee=mesh%cells_edges_start(cc),mesh%cells_edges_start(cc+1)-1
            if (mesh%edges_c1(mesh%cells_edges(ee)) == cc) then 
                cadj = mesh%edges_c2(mesh%cells_edges(ee))
            else
                cadj = mesh%edges_c1(mesh%cells_edges(ee))
            end if 
            if (cadj .GT. 0) then 
                if (mesh%cells_colour(cadj) == colour) then 
                    shared_colour = .true.
                    exit  
                end if 
                do ee2=mesh%cells_edges_start(cadj),mesh%cells_edges_start(cadj+1)-1
                    if (mesh%edges_c1(mesh%cells_edges(ee2)) == cadj) then 
                        cadj2 = mesh%edges_c2(mesh%cells_edges(ee2))
                    else
                        cadj2 = mesh%edges_c1(mesh%cells_edges(ee2))
                    end if 
                    if (cadj2 .GT. 0) then 
                        if (cadj2 .NE. cc) then 
                            if (mesh%cells_colour(cadj2) == colour) then 
                                shared_colour = .true.
                                exit  
                            end if 
                        end if 
                    end if 
                end do 
                if (shared_colour) then 
                    exit
                end if 
            end if
        end do 
        if (shared_colour) then 
            colour = colour + 1 
        else
            exit
        end if 
    end do 

    !set colour 
    mesh%cells_colour(cc) = colour
end do 

!display
if (options%cdisplay) then
    write(*,'(A,I0,A,I0,A)') '    {cell colour min/max = ',minval(mesh%cells_colour),'/',maxval(mesh%cells_colour),'}' 
end if 
return 
end subroutine colour_cells

!colour vertices ===============
subroutine colour_vertices(mesh,options)
implicit none 

!variables - inout
type(mesh_type) :: mesh
type(options_type) :: options

!variables - local 
logical :: shared_colour
integer(in32) :: ii,vv,ee,ee2
integer(in32) :: colour,cadj,vidx  
integer(in32), dimension(:), allocatable :: cell_vertices

!colour vertices 
call link_vertices2cells(mesh)
allocate(mesh%vertices_colour(mesh%nvertex))
mesh%vertices_colour(:) = -1
do vv=1,mesh%nvertex

    !initialise colour
    colour = 1

    !check against neighbours and update
    do ii=1,10*mesh%nvertex
        shared_colour = .false. 
        do ee=mesh%vertex_cells_start(vv),mesh%vertex_cells_start(vv+1)-1
            cadj = mesh%vertex_cells(ee)
            cell_vertices = get_cell_vertices(mesh,cadj)
            do ee2=1,size(cell_vertices)
                vidx = cell_vertices(ee2)
                if (vidx .NE. vv) then 
                    if (mesh%vertices_colour(vidx) == colour) then 
                        shared_colour = .true.
                        exit  
                    end if 
                end if 
            end do 
            if (shared_colour) then 
                exit
            end if 
        end do 
        if (shared_colour) then 
            colour = colour + 1 
        else
            exit
        end if 
    end do 

    !set colour 
    mesh%vertices_colour(vv) = colour
end do 

!display
if (options%cdisplay) then
    write(*,'(A,I0,A,I0,A)') '    {vertex colour min/max = ',minval(mesh%vertices_colour),'/',maxval(mesh%vertices_colour),'}' 
end if 
return 
end subroutine colour_vertices

! !full flow jacobian ===============
! subroutine build_flow_jacobian_full(mesh,options,dRdW)
! implicit none

! !variables - inout
! type(flux_mesh) :: mesh 
! type(flux_options) :: options 

! real(dp), dimension(:,:), allocatable :: dRdW

! !variables - local 
! integer(in64) :: cc,vv,ee,cc2
! integer(in64) :: cidx

! real(dp) :: r1,r2,r3,r4,h
! real(dp) :: w10(mesh%ncell),w20(mesh%ncell),w30(mesh%ncell),w40(mesh%ncell)
! real(dp) :: r10(mesh%ncell),r20(mesh%ncell),r30(mesh%ncell),r40(mesh%ncell)
! real(dp) :: pr1(mesh%ncell),pr2(mesh%ncell),pr3(mesh%ncell),pr4(mesh%ncell)

! h = 1e-8_dp 

! mesh%edges_d1(:) = 0.0d0 
! mesh%edges_d2(:) = 0.0d0 
! mesh%edges_d3(:) = 0.0d0 
! mesh%edges_d4(:) = 0.0d0 
! do cc=1,mesh%ncell
!     call prim2con(mesh%rho(cc),mesh%u(cc),mesh%v(cc),mesh%p(cc),options%gamma,mesh%w1(cc),mesh%w2(cc),mesh%w3(cc),mesh%w4(cc))
! end do 
! w10 = mesh%w1 
! w20 = mesh%w2 
! w30 = mesh%w3 
! w40 = mesh%w4 


! call get_edge_fluxes(mesh,options,.False.)
! do cc=1,mesh%ncell
!     r1 = 0.0d0 
!     r2 = 0.0d0 
!     r3 = 0.0d0 
!     r4 = 0.0d0 
!     do ee=1,mesh%cells(cc)%nedge
!         r1 = r1 + (mesh%edges_r1(mesh%cells(cc)%edge(ee)) + mesh%edges_d1(mesh%cells(cc)%edge(ee)))*mesh%cells(cc)%edge_sign(ee)
!         r2 = r2 + (mesh%edges_r2(mesh%cells(cc)%edge(ee)) + mesh%edges_d2(mesh%cells(cc)%edge(ee)))*mesh%cells(cc)%edge_sign(ee)
!         r3 = r3 + (mesh%edges_r3(mesh%cells(cc)%edge(ee)) + mesh%edges_d3(mesh%cells(cc)%edge(ee)))*mesh%cells(cc)%edge_sign(ee)
!         r4 = r4 + (mesh%edges_r4(mesh%cells(cc)%edge(ee)) + mesh%edges_d4(mesh%cells(cc)%edge(ee)))*mesh%cells(cc)%edge_sign(ee)
!     end do 
!     r10(cc) = r1
!     r20(cc) = r2
!     r30(cc) = r3
!     r40(cc) = r4
! end do 


! !allocate the flow jacobian 
! allocate(dRdW(4*mesh%ncell,4*mesh%ncell))
! dRdW = 0.0d0 

! !construct the jacobian 
! do cc=1,mesh%ncell !perturb each cell
!     write(*,'(A,I0,A,I0)') 'cell: ',cc,'/',mesh%ncell
!     do vv=1,4 !perturb each conservative variable in this cell

!         !update to complex step ==========================
!         !perturb the conservative variable w_vv in cell cc
!         mesh%w1 = w10 
!         mesh%w2 = w20 
!         mesh%w3 = w30 
!         mesh%w4 = w40 
!         if (vv == 1) then 
!             mesh%w1(cc) = mesh%w1(cc) + h
!         elseif (vv == 2) then 
!             mesh%w2(cc) = mesh%w2(cc) + h
!         elseif (vv == 3) then 
!             mesh%w3(cc) = mesh%w3(cc) + h
!         elseif (vv == 4) then 
!             mesh%w4(cc) = mesh%w4(cc) + h
!         end if 
        
!         do cc2=1,mesh%ncell
!             call con2prim(mesh%rho(cc2),mesh%u(cc2),mesh%v(cc2),mesh%p(cc2),mesh%e(cc2),options%gamma,mesh%w1(cc2),mesh%w2(cc2),mesh%w3(cc2),mesh%w4(cc2))
!         end do 

!         !evaluate the flow residual
!         call get_edge_fluxes(mesh,options,.False.)
!         do cc2=1,mesh%ncell
!             pr1(cc2) = 0.0d0 
!             pr2(cc2) = 0.0d0 
!             pr3(cc2) = 0.0d0 
!             pr4(cc2) = 0.0d0 
!             do ee=1,mesh%cells(cc2)%nedge
!                 pr1(cc2) = pr1(cc2) + (mesh%edges_r1(mesh%cells(cc2)%edge(ee)) + mesh%edges_d1(mesh%cells(cc2)%edge(ee)))*mesh%cells(cc2)%edge_sign(ee)
!                 pr2(cc2) = pr2(cc2) + (mesh%edges_r2(mesh%cells(cc2)%edge(ee)) + mesh%edges_d2(mesh%cells(cc2)%edge(ee)))*mesh%cells(cc2)%edge_sign(ee)
!                 pr3(cc2) = pr3(cc2) + (mesh%edges_r3(mesh%cells(cc2)%edge(ee)) + mesh%edges_d3(mesh%cells(cc2)%edge(ee)))*mesh%cells(cc2)%edge_sign(ee)
!                 pr4(cc2) = pr4(cc2) + (mesh%edges_r4(mesh%cells(cc2)%edge(ee)) + mesh%edges_d4(mesh%cells(cc2)%edge(ee)))*mesh%cells(cc2)%edge_sign(ee)
!             end do 
!         end do 
!         !update to complex step ==========================


        
!         !set the column index
!         cidx = cc + (vv - 1)*mesh%ncell

!         !unpack residuals 
!         dRdW(1:mesh%ncell,cidx) = (pr1(:) - r10(:))/h
!         dRdW(mesh%ncell+1:2*mesh%ncell,cidx) = (pr2(:) - r20(:))/h
!         dRdW(2*mesh%ncell+1:3*mesh%ncell,cidx) = (pr3(:) - r30(:))/h
!         dRdW(3*mesh%ncell+1:4*mesh%ncell,cidx) = (pr4(:) - r40(:))/h
!     end do
! end do 
! return
! end subroutine build_flow_jacobian_full

!sparse flow jacobian ===============
subroutine build_flow_jacobian_sparse(mesh_cpx,options,dRdW)
implicit none

!variables - inout
type(mesh_type_cpx) :: mesh_cpx 
type(options_type) :: options 
type(csc_matrix) :: dRdW

!variables - local 
integer(in64) :: clr,cc,vv,ee,rr,aa
integer(in64) :: ncolour,r0,col_offset,row,col,cadj,nblock
integer(in64) :: column_offset_index
real(dp) :: h
complex(dp) :: w10(mesh_cpx%ncell),w20(mesh_cpx%ncell),w30(mesh_cpx%ncell),w40(mesh_cpx%ncell)
complex(dp) :: pr1c(mesh_cpx%ncell),pr2c(mesh_cpx%ncell),pr3c(mesh_cpx%ncell),pr4c(mesh_cpx%ncell)
complex(dp) :: pr1ct,pr2ct,pr3ct,pr4ct

!define the complex stepsize
h = 1e-40_dp 

!initialise dissipation
mesh_cpx%edges_d1(:) = cmplx(0.0d0,0.0d0,dp) 
mesh_cpx%edges_d2(:) = cmplx(0.0d0,0.0d0,dp) 
mesh_cpx%edges_d3(:) = cmplx(0.0d0,0.0d0,dp) 
mesh_cpx%edges_d4(:) = cmplx(0.0d0,0.0d0,dp) 

!initialise gpu data
!$acc parallel loop
do ee=1,mesh_cpx%nedge
    mesh_cpx%edges_d1(ee) = cmplx(0.0d0,0.0d0,dp) 
    mesh_cpx%edges_d2(ee) = cmplx(0.0d0,0.0d0,dp) 
    mesh_cpx%edges_d3(ee) = cmplx(0.0d0,0.0d0,dp) 
    mesh_cpx%edges_d4(ee) = cmplx(0.0d0,0.0d0,dp) 
end do 
!$acc enter data create(pr1c,pr2c,pr3c,pr4c)
!$acc enter data create(w10,w20,w30,w40)

!initialise conservative variables
!$acc parallel loop gang
do cc=1,mesh_cpx%ncell
    call prim2con_cpx(mesh_cpx%rho(cc),mesh_cpx%u(cc),mesh_cpx%v(cc),mesh_cpx%p(cc),cmplx(options%gamma,0.0d0,dp),mesh_cpx%w1(cc),mesh_cpx%w2(cc),mesh_cpx%w3(cc),mesh_cpx%w4(cc))
    w10(cc) = mesh_cpx%w1(cc)
    w20(cc) = mesh_cpx%w2(cc)
    w30(cc) = mesh_cpx%w3(cc)
    w40(cc) = mesh_cpx%w4(cc)
end do 
!$acc update self(mesh_cpx%w1,mesh_cpx%w2,mesh_cpx%w3,mesh_cpx%w4)
!$acc update self(w10,w20,w30,w40)

!allocate the sparse flow jacobian 
dRdW%nnz = (sum(mesh_cpx%cells_ncadj) + mesh_cpx%ncell)*16 
if (options%cdisplay) then
    write(*,'(A,I0,A)') '    {flow jacobian nnz = ',dRdW%nnz,'}'
    write(*,'(A,F8.6,A)') '    {flow jacobian sparsity = ',(real(dRdW%nnz,dp)/real(16_in64*mesh_cpx%ncell*mesh_cpx%ncell,dp))*100.0d0,'%}'
end if 
dRdW%nrow = 4*mesh_cpx%ncell
dRdW%ncol = 4*mesh_cpx%ncell
allocate(dRdW%row(dRdW%nnz))
allocate(dRdW%column(dRdW%nnz))
allocate(dRdW%value(dRdW%nnz))
allocate(dRdW%col_pointer(4*mesh_cpx%ncell + 1))
dRdW%row(:) = 0
dRdW%column(:) = 0
dRdW%value(:) = 0.0d0 
dRdW%col_pointer(:) = 0 

!evaluate the jacobian 
dRdW%col_pointer(1) = 1
nblock = (sum(mesh_cpx%cells_ncadj) + mesh_cpx%ncell)*4 
ncolour = maxval(mesh_cpx%cells_colour)
do clr=1,ncolour
    if (options%cdisplay) then 
        write(*,'(A,I0,A,I0)') '    colour: ',clr,'/',ncolour
    end if 
    do vv=1,4 !perturb each conservative variable in all cells of this colour

        !perturb variables 
        !$acc parallel loop gang
        do cc=1,mesh_cpx%ncell
            if (mesh_cpx%cells_colour(cc) == clr) then 
                if (vv == 1) then 
                    mesh_cpx%w1(cc) = mesh_cpx%w1(cc) + cmplx(0.0d0,h,dp)
                elseif (vv == 2) then 
                    mesh_cpx%w2(cc) = mesh_cpx%w2(cc) + cmplx(0.0d0,h,dp)
                elseif (vv == 3) then 
                    mesh_cpx%w3(cc) = mesh_cpx%w3(cc) + cmplx(0.0d0,h,dp)
                elseif (vv == 4) then 
                    mesh_cpx%w4(cc) = mesh_cpx%w4(cc) + cmplx(0.0d0,h,dp)
                end if 
            end if  
        end do 
        !$acc parallel loop gang
        do cc=1,mesh_cpx%ncell
            call con2prim_cpx(mesh_cpx%rho(cc),mesh_cpx%u(cc),mesh_cpx%v(cc),mesh_cpx%p(cc),mesh_cpx%e(cc),cmplx(options%gamma,0.0d0,dp),mesh_cpx%w1(cc),mesh_cpx%w2(cc),mesh_cpx%w3(cc),mesh_cpx%w4(cc))
        end do 

        !evaluate the residual and dissipations
        if (options%rk_dissipation(1)) then 
            call get_edge_fluxes_cpx(mesh_cpx,options,.True.)
        else
            call get_edge_fluxes_cpx(mesh_cpx,options,.False.)
        end if 
        if (options%rk_dissipation(1)) then 
            !$acc parallel loop gang
            do cc=1,mesh_cpx%ncell
                call cell_pressure_sensor_cpx(mesh_cpx,cc) 
                ! call cell_laplacian_cpx(mesh_cpx,cc) !keep this frozen as the stencil is to big for the cell colouring 
            end do 
            call get_edge_dissipations_cpx(mesh_cpx,options)
        end if  
        !$acc parallel loop gang private(ee,pr1ct,pr2ct,pr3ct,pr4ct)
        do cc=1,mesh_cpx%ncell
            pr1ct = cmplx(0.0d0,0.0d0,dp) 
            pr2ct = cmplx(0.0d0,0.0d0,dp) 
            pr3ct = cmplx(0.0d0,0.0d0,dp) 
            pr4ct = cmplx(0.0d0,0.0d0,dp) 
            do ee=mesh_cpx%cells_edges_start(cc),mesh_cpx%cells_edges_start(cc+1)-1
                pr1ct = pr1ct + (mesh_cpx%edges_r1(mesh_cpx%cells_edges(ee)) + mesh_cpx%edges_d1(mesh_cpx%cells_edges(ee)))*mesh_cpx%cells_edges_sign(ee)
                pr2ct = pr2ct + (mesh_cpx%edges_r2(mesh_cpx%cells_edges(ee)) + mesh_cpx%edges_d2(mesh_cpx%cells_edges(ee)))*mesh_cpx%cells_edges_sign(ee)
                pr3ct = pr3ct + (mesh_cpx%edges_r3(mesh_cpx%cells_edges(ee)) + mesh_cpx%edges_d3(mesh_cpx%cells_edges(ee)))*mesh_cpx%cells_edges_sign(ee)
                pr4ct = pr4ct + (mesh_cpx%edges_r4(mesh_cpx%cells_edges(ee)) + mesh_cpx%edges_d4(mesh_cpx%cells_edges(ee)))*mesh_cpx%cells_edges_sign(ee)
            end do 
            pr1c(cc) = pr1ct
            pr2c(cc) = pr2ct
            pr3c(cc) = pr3ct
            pr4c(cc) = pr4ct
        end do
        !$acc update self(pr1c,pr2c,pr3c,pr4c)

        !extract non-zero values and populate the flow jacobian 
        do cc=1,mesh_cpx%ncell
            if (mesh_cpx%cells_colour(cc) == clr) then 
                
                !reset the column index offset
                column_offset_index = 0 

                !get the location of the start of this column in the sparse structure
                r0 = (sum(mesh_cpx%cells_ncadj(1:cc-1)) + cc - 1)*4 + nblock*(vv - 1) + 1

                !get the column corrsponding to this cell cc and this conservative variable vv
                col = cc + (vv - 1)*mesh_cpx%ncell

                !extract each residual for this cell
                do rr=1,4

                    !get the row index of this entry 
                    row = cc + (rr - 1)*mesh_cpx%ncell
                    
                    !get the col_offset of the entry for this cell in this column
                    col_offset = column_offset_index
                    column_offset_index = column_offset_index + 1

                    !insert the values
                    if (rr == 1) then 
                        dRdW%value(r0 + col_offset) = aimag(pr1c(cc))/h
                    elseif (rr == 2) then 
                        dRdW%value(r0 + col_offset) = aimag(pr2c(cc))/h
                    elseif (rr == 3) then 
                        dRdW%value(r0 + col_offset) = aimag(pr3c(cc))/h
                    elseif (rr == 4) then 
                        dRdW%value(r0 + col_offset) = aimag(pr4c(cc))/h
                    end if 
                    dRdW%column(r0 + col_offset) = col
                    dRdW%row(r0 + col_offset) = row
                end do 

                !extract each residual for this cells adjacent cells
                do aa=mesh_cpx%cells_edges_start(cc),mesh_cpx%cells_edges_start(cc+1)-1
                    
                    !get the adjacent cell 
                    if (mesh_cpx%edges_c1(mesh_cpx%cells_edges(aa)) .NE. cc) then 
                        cadj = mesh_cpx%edges_c1(mesh_cpx%cells_edges(aa))
                    else
                        cadj = mesh_cpx%edges_c2(mesh_cpx%cells_edges(aa))
                    end if 
                    if (cadj .LT. 0) then !skip if boundary condition 
                        cycle 
                    end if 

                    !extract each residual for this cell
                    do rr=1,4
                        
                        !get the row index of this entry 
                        row = cadj + (rr - 1)*mesh_cpx%ncell

                        !get the col_offset of the entry for this cell in this column
                        col_offset = column_offset_index
                        column_offset_index = column_offset_index + 1

                        !insert the values
                        if (rr == 1) then 
                            dRdW%value(r0 + col_offset) = aimag(pr1c(cadj))/h
                        elseif (rr == 2) then 
                            dRdW%value(r0 + col_offset) = aimag(pr2c(cadj))/h
                        elseif (rr == 3) then 
                            dRdW%value(r0 + col_offset) = aimag(pr3c(cadj))/h
                        elseif (rr == 4) then 
                            dRdW%value(r0 + col_offset) = aimag(pr4c(cadj))/h
                        end if 
                        dRdW%column(r0 + col_offset) = col
                        dRdW%row(r0 + col_offset) = row
                    end do 
                end do 
                
                !set the column end pointer 
                dRdW%col_pointer(col+1) = r0 + col_offset + 1
            end if 
        end do 

        !reset variables 
        !$acc parallel loop gang 
        do cc=1,mesh_cpx%ncell
            if (mesh_cpx%cells_colour(cc) == clr) then 
                if (vv == 1) then 
                    mesh_cpx%w1(cc) = w10(cc)
                elseif (vv == 2) then 
                    mesh_cpx%w2(cc) = w20(cc)
                elseif (vv == 3) then 
                    mesh_cpx%w3(cc) = w30(cc)
                elseif (vv == 4) then 
                    mesh_cpx%w4(cc) = w40(cc)
                end if 
            end if  
        end do 
    end do 
end do 

!reset the primative variables 
!$acc parallel loop gang
do cc=1,mesh_cpx%ncell
    mesh_cpx%w1(cc) = w10(cc)
    mesh_cpx%w2(cc) = w20(cc) 
    mesh_cpx%w3(cc) = w30(cc) 
    mesh_cpx%w4(cc) = w40(cc) 
    call con2prim_cpx(mesh_cpx%rho(cc),mesh_cpx%u(cc),mesh_cpx%v(cc),mesh_cpx%p(cc),mesh_cpx%e(cc),cmplx(options%gamma,0.0d0,dp),mesh_cpx%w1(cc),mesh_cpx%w2(cc),mesh_cpx%w3(cc),mesh_cpx%w4(cc))
end do 
!$acc update self(mesh_cpx%w1,mesh_cpx%w2,mesh_cpx%w3,mesh_cpx%w4)

!clean up 
!$acc exit data delete(pr1c,pr2c,pr3c,pr4c)
!$acc exit data delete(w10,w20,w30,w40)
return 
end subroutine build_flow_jacobian_sparse

!sparse grid jacobian ===============
subroutine build_grid_jacobian_sparse(mesh_cpx,options,dRdX)
implicit none

!variables - inout
type(mesh_type_cpx) :: mesh_cpx 
type(options_type) :: options 
type(csc_matrix) :: dRdX

!variables - local 
integer(in64) :: clr,cc,vv,ee,rr,aa
integer(in64) :: ncolour,r0,col_offset,row,col,cadj,nblock,vertex_ncell
integer(in64) :: column_offset_index,sum_vncell
integer(in64) :: vertex_ncells(mesh_cpx%nvertex)
real(dp) :: h
complex(dp) :: pr1ct,pr2ct,pr3ct,pr4ct
complex(dp) :: pr1c(mesh_cpx%ncell),pr2c(mesh_cpx%ncell),pr3c(mesh_cpx%ncell),pr4c(mesh_cpx%ncell)
complex(dp) :: coordinatetes0(mesh_cpx%nvertex,2)

!define the complex stepsize
h = 1e-40_dp 

!initialise dissipation
mesh_cpx%edges_d1(:) = cmplx(0.0d0,0.0d0,dp) 
mesh_cpx%edges_d2(:) = cmplx(0.0d0,0.0d0,dp) 
mesh_cpx%edges_d3(:) = cmplx(0.0d0,0.0d0,dp) 
mesh_cpx%edges_d4(:) = cmplx(0.0d0,0.0d0,dp) 

!initialise gpu data
!$acc parallel loop
do ee=1,mesh_cpx%nedge
    mesh_cpx%edges_d1(ee) = cmplx(0.0d0,0.0d0,dp) 
    mesh_cpx%edges_d2(ee) = cmplx(0.0d0,0.0d0,dp) 
    mesh_cpx%edges_d3(ee) = cmplx(0.0d0,0.0d0,dp) 
    mesh_cpx%edges_d4(ee) = cmplx(0.0d0,0.0d0,dp) 
end do 
!$acc enter data create(pr1c,pr2c,pr3c,pr4c)

!store the initial coordinates
coordinatetes0 = mesh_cpx%vertices
!$acc enter data copyin(coordinatetes0)

!get the vertex-cell sum
sum_vncell = 0
do vv=1,mesh_cpx%nvertex
    vertex_ncell =  get_vertex_ncell_cpx(mesh_cpx,vv)
    vertex_ncells(vv) = vertex_ncell
    sum_vncell = sum_vncell + vertex_ncell 
end do 

!allocate the sparse flow jacobian 
dRdX%nnz = sum_vncell*8 !sum(mesh_cpx%vertices%ncell)*8
if (options%cdisplay) then
    write(*,'(A,I0,A)') '    {grid jacobian nnz = ',dRdX%nnz,'}'
    write(*,'(A,F8.6,A)') '    {grid jacobian sparsity = ',(real(dRdX%nnz,dp)/real(8_in64*mesh_cpx%ncell*mesh_cpx%nvertex,dp))*100.0d0,'%}'
end if 
dRdX%nrow = 4*mesh_cpx%ncell
dRdX%ncol = 2*mesh_cpx%nvertex
allocate(dRdX%row(dRdX%nnz))
allocate(dRdX%column(dRdX%nnz))
allocate(dRdX%value(dRdX%nnz))
allocate(dRdX%col_pointer(2*mesh_cpx%nvertex + 1))
dRdX%row(:) = 0
dRdX%column(:) = 0
dRdX%value(:) = 0.0d0 
dRdX%col_pointer(:) = 0 
 
!evaluate the jacobian 
dRdX%col_pointer(1) = 1
nblock = sum_vncell*4 !sum(mesh_cpx%vertices%ncell)*4 
ncolour = maxval(mesh_cpx%vertices_colour)
do clr=1,ncolour
    if (options%cdisplay) then 
        write(*,'(A,I0,A,I0)') '    colour: ',clr,'/',ncolour
    end if 
    do vv=1,2 !perturb each coordinate at vertices of this colour

        !perturb variables 
        do cc=1,mesh_cpx%nvertex
            if (mesh_cpx%vertices_colour(cc) == clr) then 
                mesh_cpx%vertices(cc,vv) = mesh_cpx%vertices(cc,vv) + cmplx(0.0d0,h,dp)
            end if  
        end do 
        
        !update edge geometries
        call get_edge_geometries_cpx(mesh_cpx) 
        !$acc update device(mesh_cpx%edges_length,mesh_cpx%edges_nx,mesh_cpx%edges_ny,mesh_cpx%edges_dx,mesh_cpx%edges_dy)

        !evaluate the residual
        if (options%rk_dissipation(1)) then 
            call get_edge_fluxes_cpx(mesh_cpx,options,.True.)
        else
            call get_edge_fluxes_cpx(mesh_cpx,options,.False.)
        end if 
        if (options%rk_dissipation(1)) then 
            !$acc parallel loop gang
            do cc=1,mesh_cpx%ncell
                call cell_pressure_sensor_cpx(mesh_cpx,cc) 
                ! call cell_laplacian_cpx(mesh_cpx,cc) !keep this frozen as the stencil is to big for the cell colouring 
            end do 
            call get_edge_dissipations_cpx(mesh_cpx,options)
        end if 

        ! call get_edge_fluxes_cpx(mesh_cpx,options,.False.)
        !$acc parallel loop gang private(ee,pr1ct,pr2ct,pr3ct,pr4ct)
        do cc=1,mesh_cpx%ncell
            pr1ct = cmplx(0.0d0,0.0d0,dp) 
            pr2ct = cmplx(0.0d0,0.0d0,dp) 
            pr3ct = cmplx(0.0d0,0.0d0,dp) 
            pr4ct = cmplx(0.0d0,0.0d0,dp) 
            do ee=mesh_cpx%cells_edges_start(cc),mesh_cpx%cells_edges_start(cc+1)-1
                pr1ct = pr1ct + (mesh_cpx%edges_r1(mesh_cpx%cells_edges(ee)) + mesh_cpx%edges_d1(mesh_cpx%cells_edges(ee)))*mesh_cpx%cells_edges_sign(ee)
                pr2ct = pr2ct + (mesh_cpx%edges_r2(mesh_cpx%cells_edges(ee)) + mesh_cpx%edges_d2(mesh_cpx%cells_edges(ee)))*mesh_cpx%cells_edges_sign(ee)
                pr3ct = pr3ct + (mesh_cpx%edges_r3(mesh_cpx%cells_edges(ee)) + mesh_cpx%edges_d3(mesh_cpx%cells_edges(ee)))*mesh_cpx%cells_edges_sign(ee)
                pr4ct = pr4ct + (mesh_cpx%edges_r4(mesh_cpx%cells_edges(ee)) + mesh_cpx%edges_d4(mesh_cpx%cells_edges(ee)))*mesh_cpx%cells_edges_sign(ee)
            end do 
            pr1c(cc) = pr1ct
            pr2c(cc) = pr2ct
            pr3c(cc) = pr3ct
            pr4c(cc) = pr4ct
        end do
        !$acc update self(pr1c,pr2c,pr3c,pr4c)

        !extract non-zero values and populate the grid jacobian 
        do cc=1,mesh_cpx%nvertex
            if (mesh_cpx%vertices_colour(cc) == clr) then 

                !reset the column index offset
                column_offset_index = 0 

                !get the location of the start of this column in the sparse structure
                vertex_ncell = vertex_ncells(cc) 
                r0 = sum(vertex_ncells(1:cc-1))*4 + nblock*(vv - 1) + 1
                ! r0 = sum(mesh_cpx%vertices(1:cc-1)%ncell)*4 + nblock*(vv - 1) + 1

                !get the column corrsponding to this vertex cc and this coordinate vv
                col = cc + (vv - 1)*mesh_cpx%nvertex

                !extract each residual for this vertices adjacent cells
                do aa=mesh_cpx%vertex_cells_start(cc),mesh_cpx%vertex_cells_start(cc+1)-1

                    !get the adjacent cell 
                    cadj = mesh_cpx%vertex_cells(aa)

                    !extract each residual for this cell
                    do rr=1,4
                        
                        !get the row index of this entry 
                        row = cadj + (rr - 1)*mesh_cpx%ncell

                        !get the col_offset of the entry for this cell in this column
                        col_offset = column_offset_index
                        column_offset_index = column_offset_index + 1

                        !insert the values
                        if (rr == 1) then 
                            dRdX%value(r0 + col_offset) = aimag(pr1c(cadj))/h
                        elseif (rr == 2) then 
                            dRdX%value(r0 + col_offset) = aimag(pr2c(cadj))/h
                        elseif (rr == 3) then 
                            dRdX%value(r0 + col_offset) = aimag(pr3c(cadj))/h
                        elseif (rr == 4) then 
                            dRdX%value(r0 + col_offset) = aimag(pr4c(cadj))/h
                        end if 
                        ! print *, dRdX%value(r0 + col_offset)
                        dRdX%column(r0 + col_offset) = col
                        dRdX%row(r0 + col_offset) = row
                    end do 
                end do 
                
                !set the column end pointer 
                dRdX%col_pointer(col+1) = r0 + col_offset + 1
            end if 
        end do 

        !reset variables 
        do cc=1,mesh_cpx%nvertex
            if (mesh_cpx%vertices_colour(cc) == clr) then 
                mesh_cpx%vertices(cc,:) = coordinatetes0(cc,:)
            end if  
        end do 
    end do 
end do 

!clean up 
!$acc exit data delete(pr1c,pr2c,pr3c,pr4c)
!$acc exit data delete(coordinatetes0)
return 
end subroutine build_grid_jacobian_sparse

!construct complex mesh
subroutine construct_complex_mesh(mesh_cpx,mesh,options)
implicit none 

!variables - inout
type(mesh_type) :: mesh 
type(mesh_type_cpx) :: mesh_cpx 
type(options_type) :: options 

!variables - local 
integer(in64) :: ii

!set item counts
mesh_cpx%nvertex = mesh%nvertex
mesh_cpx%nedge = mesh%nedge
mesh_cpx%ncell = mesh%ncell

!allocate and populate the mesh arrays 
allocate(mesh_cpx%edges_v1(mesh%nedge))
allocate(mesh_cpx%edges_v2(mesh%nedge))
allocate(mesh_cpx%edges_c1(mesh%nedge))
allocate(mesh_cpx%edges_c2(mesh%nedge))
do ii=1,mesh%nedge
    mesh_cpx%edges_v1(ii) = mesh%edges_v1(ii)
    mesh_cpx%edges_v2(ii) = mesh%edges_v2(ii)
    mesh_cpx%edges_c1(ii) = mesh%edges_c1(ii)
    mesh_cpx%edges_c2(ii) = mesh%edges_c2(ii)
end do 
allocate(mesh_cpx%vertices(mesh%nvertex,2))
do ii=1,mesh%nvertex
    mesh_cpx%vertices(ii,1) = cmplx(mesh%vertices(ii,1),0.0d0,dp)
    mesh_cpx%vertices(ii,2) = cmplx(mesh%vertices(ii,2),0.0d0,dp)
end do 

!initialise indexing 
allocate(mesh_cpx%cells_edges_start(size(mesh%cells_edges_start)))
allocate(mesh_cpx%cells_edges(size(mesh%cells_edges)))
allocate(mesh_cpx%cells_edges_sign(size(mesh%cells_edges)))
allocate(mesh_cpx%vertex_cells_start(size(mesh%vertex_cells_start)))
allocate(mesh_cpx%vertex_cells(size(mesh%vertex_cells)))
mesh_cpx%cells_edges_start = mesh%cells_edges_start
mesh_cpx%cells_edges = mesh%cells_edges
mesh_cpx%cells_edges_sign = mesh%cells_edges_sign
mesh_cpx%vertex_cells_start = mesh%vertex_cells_start
mesh_cpx%vertex_cells = mesh%vertex_cells

!initialise the mesh geometry 
call get_edge_geometries_cpx(mesh_cpx)
call get_cell_volumes_cpx(mesh_cpx)

!initialise the mesh connectivity
allocate(mesh_cpx%cells_ncadj(mesh%ncell))
mesh_cpx%cells_ncadj(:) = mesh%cells_ncadj(:) 

!allocate flow properties
allocate(mesh_cpx%rho(mesh%ncell))
allocate(mesh_cpx%u(mesh%ncell))
allocate(mesh_cpx%v(mesh%ncell))
allocate(mesh_cpx%p(mesh%ncell))
allocate(mesh_cpx%e(mesh%ncell))
allocate(mesh_cpx%cp(mesh%ncell))
allocate(mesh_cpx%mach(mesh%ncell))

allocate(mesh_cpx%cells_specrad(mesh%ncell))
allocate(mesh_cpx%cells_dt(mesh%ncell))
allocate(mesh_cpx%residual(mesh%ncell))
allocate(mesh_cpx%cells_psensor(mesh%ncell))

allocate(mesh_cpx%w10(mesh%ncell))
allocate(mesh_cpx%w20(mesh%ncell))
allocate(mesh_cpx%w30(mesh%ncell))
allocate(mesh_cpx%w40(mesh%ncell))
allocate(mesh_cpx%w1(mesh%ncell))
allocate(mesh_cpx%w2(mesh%ncell))
allocate(mesh_cpx%w3(mesh%ncell))
allocate(mesh_cpx%w4(mesh%ncell))
allocate(mesh_cpx%l1(mesh%ncell))
allocate(mesh_cpx%l2(mesh%ncell))
allocate(mesh_cpx%l3(mesh%ncell))
allocate(mesh_cpx%l4(mesh%ncell))

allocate(mesh_cpx%edges_r1(mesh%nedge))
allocate(mesh_cpx%edges_r2(mesh%nedge))
allocate(mesh_cpx%edges_r3(mesh%nedge))
allocate(mesh_cpx%edges_r4(mesh%nedge))
allocate(mesh_cpx%edges_l1(mesh%nedge))
allocate(mesh_cpx%edges_l2(mesh%nedge))
allocate(mesh_cpx%edges_l3(mesh%nedge))
allocate(mesh_cpx%edges_l4(mesh%nedge))

allocate(mesh_cpx%edges_d1(mesh%nedge))
allocate(mesh_cpx%edges_d2(mesh%nedge))
allocate(mesh_cpx%edges_d3(mesh%nedge))
allocate(mesh_cpx%edges_d4(mesh%nedge))
allocate(mesh_cpx%edges_specrad(mesh%nedge))
allocate(mesh_cpx%edges_pn(mesh%nedge))
allocate(mesh_cpx%edges_pd(mesh%nedge))

!set the primative conditions in each cell 
do ii=1,mesh%ncell
    mesh_cpx%rho(ii) = cmplx(mesh%rho(ii),0.0d0,dp)
    mesh_cpx%u(ii) = cmplx(mesh%u(ii),0.0d0,dp)
    mesh_cpx%v(ii) = cmplx(mesh%v(ii),0.0d0,dp)
    mesh_cpx%p(ii) = cmplx(mesh%p(ii),0.0d0,dp)
    mesh_cpx%mach(ii) = cmplx(mesh%mach(ii),0.0d0,dp)
    mesh_cpx%e(ii) = cmplx(mesh%e(ii),0.0d0,dp)
    mesh_cpx%cp(ii) = cmplx(mesh%cp(ii),0.0d0,dp)
end do 

!set the conservative variables in each cell 
do ii=1,mesh_cpx%ncell
    call prim2con_cpx(mesh_cpx%rho(ii),mesh_cpx%u(ii),mesh_cpx%v(ii),mesh_cpx%p(ii),cmplx(options%gamma,0.0d0,dp),mesh_cpx%w1(ii),mesh_cpx%w2(ii),mesh_cpx%w3(ii),mesh_cpx%w4(ii))
end do 

!assign colours and adjoint properties
allocate(mesh_cpx%cells_colour(mesh%ncell))
allocate(mesh_cpx%vertices_colour(mesh%nvertex))
mesh_cpx%cells_colour = mesh%cells_colour
mesh_cpx%vertices_colour = mesh%vertices_colour
return 
end subroutine construct_complex_mesh

!rk iterate ===============
subroutine rk_iterate_adj(dRdW_sp,dJdW,mesh,options,cell_timestep)
implicit none 

!variables - inout
type(mesh_type) :: mesh 
type(options_type) :: options 
type(csc_matrix) :: dRdW_sp
real(dp) :: dJdW(4*mesh%ncell),cell_timestep(4*mesh%ncell)

!variables - local
integer(in64) :: rr,cc

!store the initial psi
!$acc parallel loop gang
do cc=1,4*mesh%ncell
    mesh%psi0(cc) = mesh%psi(cc)
end do  

!iterate
do rr=1,options%rk_niter

    !evaluate the residual 
    call csc_vector_product(dRdW_sp,mesh%psi,mesh%psi_dRdw_prd)

    !evaluate dissipation if enabled


    !step each cell 
    !$acc parallel loop gang
    do cc=1,4*mesh%ncell
        mesh%psi(cc) = mesh%psi0(cc) - rk4_alpha(rr)*cell_timestep(cc)*(mesh%psi_dRdw_prd(cc) - dJdW(cc))
    end do 
end do 

!store the mesh residual
!$acc parallel loop gang
do cc=1,mesh%ncell
    mesh%residual(cc) = mesh%psi_dRdw_prd(cc) - dJdW(cc)
end do 
return 
end subroutine rk_iterate_adj

!csc vector product ===============
subroutine csc_vector_product(matrix,vector,result)
implicit none 

!variables inout
type(csc_matrix) :: matrix
real(dp) :: vector(matrix%nrow),result(matrix%ncol)

!variables local 
integer(in64) :: ii,jj
real(dp) :: result_temp

!evaluate
!$acc parallel loop gang private(jj,result_temp)
do ii=1,matrix%ncol
    result_temp = 0.0d0 
    !$acc loop vector reduction(+:result_temp)
    do jj=matrix%col_pointer(ii),matrix%col_pointer(ii+1)-1
        result_temp = result_temp + matrix%value(jj)*vector(matrix%row(jj))
    end do 
    result(ii) = result_temp 
end do 
return 
end subroutine csc_vector_product

!flux adjoint solve ===============
subroutine flux_adjoint_solve(mesh,options)
implicit none 

!variables - inout
type(mesh_type) :: mesh
type(options_type) :: options

!variables - local 
integer(in64) :: iteration,cc,ee
real(dp) :: psirhores,psirhores0,specrad
real(dp) :: cell_timestep(4*mesh%ncell)
real(dp), dimension(:), allocatable :: dJdW,dJdX,dtotal
type(csc_matrix) :: dRdW_sp,dRdX_sp
type(mesh_type_cpx) :: mesh_cpx 

!get the number of adjacent cells for each mesh cell
call get_cells_ncadj(mesh)

! !get the vertex connectivity
! call mesh%get_vertex_cells()

!colour the cells
if (options%cdisplay) then
    write(*,'(A)') '--> colouring cells'
end if 
call colour_cells(mesh,options)

!colour the vertices
if (options%cdisplay) then
    write(*,'(A)') '--> colouring vertices'
end if 
call colour_vertices(mesh,options)

!construct the complex mesh 
if (options%cdisplay) then
    write(*,'(A)') '--> casting to complex variables '
end if 
call construct_complex_mesh(mesh_cpx,mesh,options)



!allocate meshes on the gpu
call allocate_mesh_gpu(mesh)
call allocate_mesh_gpu_cpx(mesh_cpx)




!evalaute the adjoint timesteps for each cell
if (options%cdisplay) then
    write(*,'(A)') '--> evaluating cell adjoint timesteps'
end if 
!$acc parallel loop gang
do ee=1,mesh%nedge
    call edge_spectral_radius(mesh,options,ee)
end do 
!$acc parallel loop gang private(ee,specrad)
do cc=1,mesh%ncell
    specrad = 0.0d0 
    do ee=mesh%cells_edges_start(cc),mesh%cells_edges_start(cc+1)-1
        specrad = specrad + mesh%edges_specrad(mesh%cells_edges(ee))
    end do 
    mesh%cells_specrad(cc) = specrad
    mesh%cells_dt(cc) = options%cfl*(mesh%cells_volume(cc)/specrad)
end do 
!$acc update self(mesh%cells_dt)
do cc=1,mesh%ncell
    cell_timestep(cc) = (mesh%cells_dt(cc)/mesh%cells_volume(cc))
    cell_timestep(cc + mesh%ncell) = cell_timestep(cc)
    cell_timestep(cc + 2*mesh%ncell) = cell_timestep(cc)
    cell_timestep(cc + 3*mesh%ncell) = cell_timestep(cc)
end do 

!sync the spectral radii to the gpu
!$acc parallel loop gang
do ee=1,mesh%nedge
    mesh_cpx%edges_specrad(ee) = cmplx(mesh%edges_specrad(ee),0.0d0,dp)
end do 
!$acc parallel loop gang
do cc=1,mesh%ncell
    mesh_cpx%cells_specrad(cc) = cmplx(mesh%cells_specrad(cc),0.0d0,dp)
end do 
!$acc update self(mesh%edges_specrad,mesh%cells_specrad)
!$acc update self(mesh_cpx%edges_specrad,mesh_cpx%cells_specrad)





!evaluate the frozen cell laplacians 
!$acc parallel loop gang
do cc=1,mesh_cpx%ncell
    call prim2con_cpx(mesh_cpx%rho(cc),mesh_cpx%u(cc),mesh_cpx%v(cc),mesh_cpx%p(cc),cmplx(options%gamma,0.0d0,dp),mesh_cpx%w1(cc),mesh_cpx%w2(cc),mesh_cpx%w3(cc),mesh_cpx%w4(cc))
end do 
!$acc parallel loop gang
do ee=1,mesh_cpx%nedge
    if (options%rk_dissipation(1)) then !dissipation components
        call edge_pressure_sensor_cpx(mesh_cpx,ee) 
        call edge_laplacian_cpx(mesh_cpx,ee)
        ! print *, mesh_cpx%edges_l1(ee)
    end if 
end do 
!$acc parallel loop gang
do cc=1,mesh_cpx%ncell
    call cell_pressure_sensor_cpx(mesh_cpx,cc) 
    call cell_laplacian_cpx(mesh_cpx,cc) 
end do 





!evaluate the flow jacobian 
if (options%cdisplay) then
    write(*,'(A)') '--> evaluating the flow jacobian'
end if 
call build_flow_jacobian_sparse(mesh_cpx,options,dRdW_sp)

!evaluate the flow objective jacobian 
if (options%cdisplay) then
    write(*,'(A,A)') '--> evaluating the objective gradient: ',options%adjoint_objective
end if 
if (options%adjoint_objective == 'cd') then 
    call cd_objective(mesh,options,dJdW,dJdX)
elseif (options%adjoint_objective == 'mflux') then 
    ! call mflux_objective(mesh,options,dJdW,dJdX)
else
    write(*,'(A,A)') '** invalid adjoint objective specified: ',options%adjoint_objective
    stop
end if 



!display
if (options%cdisplay) then
    write(*,'(A)') '--> solving'
end if 

!initialise psi
allocate(mesh%psi0(4*mesh%ncell))
allocate(mesh%psi(4*mesh%ncell))
allocate(mesh%psi_dRdw_prd(4*mesh%ncell))
mesh%psi0(:) = 0.0d0 
mesh%psi(:) = 0.0d0 
mesh%psi_dRdw_prd(:) = 0.0d0 

!copy mesh to the GPU
call allocate_mesh_gpu(mesh)
!$acc enter data create(mesh%psi0)
!$acc enter data create(mesh%psi)
!$acc enter data create(mesh%psi_dRdw_prd)
!$acc parallel loop
do cc=1,4*mesh%ncell
    mesh%psi0(cc) = 0.0d0 
    mesh%psi(cc) = 0.0d0 
    mesh%psi_dRdw_prd(cc) = 0.0d0 
end do 
!$acc enter data create(mesh%residual)
!$acc enter data copyin(cell_timestep)

!copy dRdW_sp and dJdW to the GPU
!$acc enter data copyin(dRdW_sp)
!$acc enter data copyin(dRdW_sp%row)
!$acc enter data copyin(dRdW_sp%column)
!$acc enter data copyin(dRdW_sp%col_pointer)
!$acc enter data copyin(dRdW_sp%value)
!$acc enter data copyin(dJdW)

!initial display
if (options%cdisplay) then     
    write(*,'(A)') '    ittn    |  psirhores   '
    write(*,'(A)') '+-----------+-------------+'
end if 

!solve 
do iteration=1,options%niter_max

    !rk itterate
    call rk_iterate_adj(dRdW_sp,dJdW,mesh,options,cell_timestep)

    !check convergence
    if (iteration == 1) then 
        psirhores0 = 0.0d0 
        !$acc parallel loop reduction(+:psirhores0)
        do cc=1,mesh%ncell
            psirhores0 = psirhores0 + mesh%residual(cc)**2                    
        end do 
        psirhores0 = sqrt(psirhores0)
    end if 
    psirhores = 0.0d0 
    !$acc parallel loop reduction(+:psirhores)
    do cc=1,mesh%ncell
        psirhores = psirhores + mesh%residual(cc)**2                    
    end do 
    psirhores = log10(sqrt(psirhores)/psirhores0)
    mesh%psires = psirhores
    if (psirhores .LE. options%residual_convtol) then 
        exit
    end if 

    !display 
    if (options%cdisplay) then     
        if (mod(iteration,100) == 0) then
            write(*,'(A)') '    ittn    |  psirhores   '
            write(*,'(A)') '+-----------+-------------+'
        end if 
        write(*,'(A,I8,A,F11.8)') '    ',iteration,'  ',psirhores
    end if

    !nan exit 
    if (ieee_is_nan(psirhores)) then 
        exit
    end if 
end do 

!retirive data from the gpu
!$acc update self(mesh%psi,mesh%residual)

!extract the results to the mesh variables
allocate(mesh%psi_rho(mesh%ncell))
allocate(mesh%psi_u(mesh%ncell))
allocate(mesh%psi_v(mesh%ncell))
allocate(mesh%psi_e(mesh%ncell))
if (ieee_is_nan(psirhores)) then 
    mesh%psi = ieee_value(1.0d0,ieee_quiet_nan)
end if 
mesh%psi_rho = mesh%psi(1:mesh%ncell)
mesh%psi_u = mesh%psi(mesh%ncell+1:2*mesh%ncell)
mesh%psi_v = mesh%psi(2*mesh%ncell+1:3*mesh%ncell)
mesh%psi_e = mesh%psi(3*mesh%ncell+1:4*mesh%ncell)

!evaluate the grid jacobian 
call build_grid_jacobian_sparse(mesh_cpx,options,dRdX_sp)

!evaluate the total derivative
allocate(dtotal(2*mesh%nvertex))
call csc_vector_product(dRdX_sp,mesh%psi,dtotal)
dtotal = dtotal - dJdX
dtotal = -dtotal

!extract the total derivative
allocate(mesh%vertex_derivative_x(mesh%nvertex))
allocate(mesh%vertex_derivative_y(mesh%nvertex))
mesh%vertex_derivative_x = dtotal(1:mesh%nvertex)
mesh%vertex_derivative_y = dtotal(mesh%nvertex+1:2*mesh%nvertex)
return 
end subroutine flux_adjoint_solve

end module flux_adjoint
