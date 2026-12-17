!flux 2d io module 
!max wood
!version : 2.0.1
!updated : 16-12-26

!module 
module flux_io
use flux_data
use flux_flow
use flux_mesh 
contains 

!read command arguments subroutine ===============
subroutine get_command_arguments(options)
implicit none

!variables - import
type(options_type) :: options 

!variables - local 
integer(in64) :: nargs

!check and process supplied command arguments 
nargs = command_argument_count()

!set mode
if (nargs == 0) then !default to solve mode
    options%mode = 'solve'
else !set mode from first argument 
    options%mode = get_command_argument_n_str(1)
end if 
end subroutine get_command_arguments

!read options ===============
subroutine read_options(options)
implicit none

!variables - inout
type(options_type) :: options 

!variables - Local
integer(in32) :: fh
integer(in32) :: ii
integer(in64) :: itemtemp
integer(in64), dimension(:), allocatable :: dissflags

!check if file exists 
if (.NOT. file_exists('flux_options')) then 
    write(*,'(A)') '** cannot locate options file: '//trim('flux_options')
    stop 
end if 

!open file 
open(newunit=fh,file='flux_options')

!set options 
call set_log_opt(options%cdisplay,fh,'console_display')
call set_str_opt(options%meshpath,fh,'meshpath')
call set_real_opt(options%aoadeg,fh,'aoadeg')
call set_real_opt(options%machinf,fh,'machinf')
call set_real_opt(options%gamma,fh,'gamma')
call set_real_opt(options%R,fh,'R')
call set_real_opt(options%tinf,fh,'tinf')
call set_real_opt(options%rhoinf,fh,'rhoinf')
call set_real_opt(options%outflow_pratio,fh,'outflow_pratio')
itemtemp = -1 
call set_int_opt(itemtemp,fh,'niter_max')
if (itemtemp .GE. 0) then 
    options%niter_max = int(itemtemp,in64)
end if 
call set_real_opt(options%cfl,fh,'cfl')
call set_real_opt(options%k2,fh,'k2')
call set_real_opt(options%k4,fh,'k4')
call set_str_opt(options%flux_method,fh,'flux_method')
if (options%flux_method == 'vanleer') then 
    options%flux_method_idx = 0
elseif (options%flux_method == 'ausm') then 
    options%flux_method_idx = 1
elseif (options%flux_method == 'ausm+up') then 
    options%flux_method_idx = 2
elseif (options%flux_method == 'roe') then 
    options%flux_method_idx = 3
elseif (options%flux_method == 'jameson') then 
    options%flux_method_idx = 4
end if 
call set_str_opt(options%adjoint_objective,fh,'adjoint_objective')
call set_real_opt(options%residual_convtol,fh,'residual_convtol')
call set_int_opt_arr1(dissflags,fh,'RKstagediss_eval')
if (allocated(dissflags)) then 
    if (allocated(options%rk_dissipation)) then 
        deallocate(options%rk_dissipation)
    end if 
    allocate(options%rk_dissipation(size(dissflags)))
    do ii=1,size(dissflags)
        if (dissflags(ii) == 1) then 
            options%rk_dissipation(ii) = .true.
        else
            options%rk_dissipation(ii) = .false.
        end if 
    end do 
    deallocate(dissflags)
end if 

!close file 
close(fh)
end subroutine read_options

!read mesh ===============
subroutine read_mesh(mesh,filename)
implicit none

!variables - inout
character(*) :: filename
type(mesh_type) :: mesh 

!variables - local
integer(in64) :: ii
integer(in64) :: iostatus
character(len=100) :: rtemp 

!check if file exists 
if (.NOT. file_exists(trim(filename))) then 
    write(*,'(A)') '** cannot locate mesh file: '//trim(filename)
    stop 
end if 

!open mesh file
open(11,file=filename) 

!read number of cells
iostatus = 0 
do while (iostatus == 0)
    read(11,'(A)',iostat=iostatus) rtemp
    if (rtemp(1:5) == 'ncell') then 
        read(rtemp(9:len_trim(rtemp)),*) mesh%ncell
    end if 
end do 
rewind(11)

!read edges
iostatus = 0 
do while (iostatus == 0)
    read(11,'(A)',iostat=iostatus) rtemp
    if (rtemp(1:5) == 'nedge') then 
        read(rtemp(8:len_trim(rtemp)),*) mesh%nedge
        allocate(mesh%edges_v1(mesh%nedge))
        allocate(mesh%edges_v2(mesh%nedge))
        allocate(mesh%edges_c1(mesh%nedge))
        allocate(mesh%edges_c2(mesh%nedge))
        do ii=1,mesh%nedge
            read(11,*) mesh%edges_v1(ii),mesh%edges_v2(ii),mesh%edges_c1(ii),mesh%edges_c2(ii)
        end do 
        exit
    end if 
end do 
rewind(11)

!read vertices
iostatus = 0 
do while (iostatus == 0)
    read(11,'(A)',iostat=iostatus) rtemp
    if (rtemp(1:7) == 'nvertex') then 
        read(rtemp(11:len_trim(rtemp)),*) mesh%nvertex
        allocate(mesh%vertices(mesh%nvertex,2))
        do ii=1,mesh%nvertex
            read(11,*) mesh%vertices(ii,:)
        end do 
        exit 
    end if 
end do 

!close mesh file 
close(11)
end subroutine read_mesh

!write flowfield vtu ===============
subroutine write_flowfield_vtu(mesh,options,filename)
implicit none 

!variables - inout
character(*) :: filename
type(mesh_type) :: mesh 
type(options_type) :: options 

!variables - local
integer(in32) :: ii,jj,offset,cnedge
integer(in32), dimension(:), allocatable :: cell_vertices

!open vtu file
open(11,file=filename) 

!write headers
write(11,'(A)') '<VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian">'
write(11,'(A)') ' <UnstructuredGrid>'

!write mesh data header
write(11,'(A,I0,A,I0,A)') '  <Piece NumberOfPoints="',mesh%nvertex,'" NumberOfCells="',mesh%ncell,'">'

!write vertices
write(11,'(A)') '   <Points>'
write(11,'(A)') '    <DataArray type="Float64" NumberOfComponents="3" Format="ascii">'
do ii=1,mesh%nvertex
    write(11,'(A,E23.16,A,E23.16,A,E23.16)') '     ',mesh%vertices(ii,1),' ',mesh%vertices(ii,2),' ',0.0d0
end do 
write(11,'(A)') '    </DataArray>'
write(11,'(A)') '   </Points>'

!write cells header
write(11,'(A)') '   <Cells>'

!write cells
mesh%edges_tag(:) = 0 
write(11,'(A)') '    <DataArray type="Int32" Name="connectivity" Format="ascii">'
do ii=1,mesh%ncell
    cell_vertices = get_cell_vertices(mesh,ii)
    do jj=1,size(cell_vertices)
        write(11,'(A,I0)') '     ',cell_vertices(jj) - 1
    end do 
end do 
write(11,'(A)') '    </DataArray>'

!write offsets
write(11,'(A)') '    <DataArray type="Int32" Name="offsets" Format="ascii">'
offset = 0
do ii=1,mesh%ncell
    offset = offset + (mesh%cells_edges_start(ii+1) - mesh%cells_edges_start(ii)) 
    write(11,'(A,I0)') '     ',offset
end do 
write(11,'(A)') '    </DataArray>'

!write cell types 
write(11,'(A)') '    <DataArray type="UInt8" Name="types" Format="ascii">'
do ii=1,mesh%ncell
    cnedge = mesh%cells_edges_start(ii+1) - mesh%cells_edges_start(ii)
    if (cnedge == 3) then 
        write(11,'(A)') '     5'
    elseif (cnedge == 4) then 
        write(11,'(A)') '     9'
    else
        write(11,'(A)') '     7'
    end if 
end do 
write(11,'(A)') '    </DataArray>'

!write cells footer
write(11,'(A)') '   </Cells>'

!write cell data  ====================
!write cell data header
write(11,'(A)') '   <CellData>'

!mach
write(11,'(A)') '    <DataArray type="Float64" Name="Mach" format="ascii" NumberOfComponents="1">'
do ii=1,mesh%ncell
    mesh%mach(ii) = sqrt(mesh%u(ii)**2 + mesh%v(ii)**2)/speed_of_sound(mesh%p(ii),mesh%rho(ii),options%gamma)
    write(11,'(A,E23.16)')'     ',mesh%mach(ii)
end do 
write(11,'(A)') '    </DataArray>'

!cp
write(11,'(A)') '    <DataArray type="Float64" Name="Cp" format="ascii" NumberOfComponents="1">'
do ii=1,mesh%ncell
    mesh%cp(ii) = pressure_coefficient(mesh%p(ii),options)
    write(11,'(A,E23.16)')'     ',mesh%cp(ii)
end do 
write(11,'(A)') '    </DataArray>'

!p
write(11,'(A)') '    <DataArray type="Float64" Name="Pressure" format="ascii" NumberOfComponents="1">'
do ii=1,mesh%ncell
    write(11,'(A,E23.16)')'     ',mesh%p(ii)
end do 
write(11,'(A)') '    </DataArray>'

!rho 
write(11,'(A)') '    <DataArray type="Float64" Name="Density" format="ascii" NumberOfComponents="1">'
do ii=1,mesh%ncell
    write(11,'(A,E23.16)')'     ',mesh%rho(ii)
end do 
write(11,'(A)') '    </DataArray>'

!velocity 
write(11,'(A)') '    <DataArray type="Float64" Name="Velocity" format="ascii" NumberOfComponents="3">'
do ii=1,mesh%ncell
    write(11,'(A,E23.16,A,E23.16,A,E23.16)')'     ',mesh%u(ii),' ',mesh%v(ii),' ',0.0d0 
end do 
write(11,'(A)') '    </DataArray>'

!rhores
if (options%mode == 'solve') then 
    write(11,'(A)') '    <DataArray type="Float64" Name="Density Resdidual" format="ascii" NumberOfComponents="1">'
    do ii=1,mesh%ncell
        write(11,'(A,E23.16)')'     ',mesh%residual(ii)
    end do 
    write(11,'(A)') '    </DataArray>'
end if 

!write adjoint variables
if (options%mode == 'adjoint') then 

    !cell colour 
    write(11,'(A)') '    <DataArray type="Int32" Name="cell_colour" format="ascii" NumberOfComponents="1">'
    do ii=1,mesh%ncell
        write(11,'(A,I0)')'     ',mesh%cells_colour(ii)
    end do 
    write(11,'(A)') '    </DataArray>'


    !psirho 
    write(11,'(A)') '    <DataArray type="Float64" Name="psi_rho" format="ascii" NumberOfComponents="1">'
    do ii=1,mesh%ncell
        write(11,'(A,E23.16)')'     ',mesh%psi_rho(ii)
    end do 
    write(11,'(A)') '    </DataArray>'

    !psiuv 
    write(11,'(A)') '    <DataArray type="Float64" Name="psi_uv" format="ascii" NumberOfComponents="3">'
    do ii=1,mesh%ncell
        write(11,'(A,E23.16,A,E23.16,A,E23.16)')'     ',mesh%psi_u(ii),' ',mesh%psi_v(ii),' ',0.0d0 
    end do 
    write(11,'(A)') '    </DataArray>'

    !psie 
    write(11,'(A)') '    <DataArray type="Float64" Name="psi_e" format="ascii" NumberOfComponents="1">'
    do ii=1,mesh%ncell
        write(11,'(A,E23.16)')'     ',mesh%psi_e(ii)
    end do 
    write(11,'(A)') '    </DataArray>'
end if 

!write cell data footer
write(11,'(A)') '   </CellData>'
!write cell data  ====================

!write point data  ====================
!write point data header
write(11,'(A)') '   <PointData>'

!write adjoint variables
if (options%mode == 'adjoint') then 

    !vertex colour 
    write(11,'(A)') '    <DataArray type="Int32" Name="vertex_colour" format="ascii" NumberOfComponents="1">'
    do ii=1,mesh%nvertex
        write(11,'(A,I0)')'     ',mesh%vertices_colour(ii)
    end do 
    write(11,'(A)') '    </DataArray>'

    !vertex derivative 
    write(11,'(A)') '    <DataArray type="Float64" Name="vertex_derivative" format="ascii" NumberOfComponents="3">'
    do ii=1,mesh%nvertex
        write(11,'(A,E23.16,A,E23.16,A,E23.16)')'     ',mesh%vertex_derivative_x(ii),' ',mesh%vertex_derivative_y(ii),' ',0.0d0 
    end do 
    write(11,'(A)') '    </DataArray>'
end if 

!write point data footer
write(11,'(A)') '   </PointData>'
!write point data  ====================

!write footers
write(11,'(A)') '  </Piece>'
write(11,'(A)') ' </UnstructuredGrid>'
write(11,'(A)') '</VTKFile>'

!close vtu file 
close(11)
return 
end subroutine write_flowfield_vtu

!write surface vtu =========================
subroutine write_surface_vtu(mesh,options,filename)
implicit none 

!variables - inout
character(*) :: filename
type(mesh_type) :: mesh 
type(options_type) :: options 

!variables - local
integer(in32) :: ii,offset,snvtx,eidx,cadj
integer(in32) :: vertex_index(mesh%nvertex)
integer(in32), dimension(:), allocatable :: surface_edges
integer(in32), dimension(:,:), allocatable :: surface_edges_local
integer(in32), dimension(:,:), allocatable :: vdata_int
real(dp), dimension(:,:), allocatable :: surface_vertices_local
real(dp), dimension(:,:), allocatable :: vdata_real

!extract the mesh surface
surface_edges = extract_edges(mesh,-1)
allocate(surface_edges_local(size(surface_edges),2))
snvtx = 0
vertex_index(:) = 0 
do ii=1,size(surface_edges)
    eidx = surface_edges(ii)
    if (vertex_index(mesh%edges_v1(eidx)) == 0) then 
        snvtx = snvtx + 1
        vertex_index(mesh%edges_v1(eidx)) = snvtx
    end if 
    if (vertex_index(mesh%edges_v2(eidx)) == 0) then 
        snvtx = snvtx + 1
        vertex_index(mesh%edges_v2(eidx)) = snvtx
    end if 
end do 
allocate(surface_vertices_local(snvtx,2))
surface_vertices_local(:,:) = 0.0d0
do ii=1,size(surface_edges)
    eidx = surface_edges(ii)
    surface_edges_local(ii,1) = vertex_index(mesh%edges_v1(eidx)) 
    surface_edges_local(ii,2) = vertex_index(mesh%edges_v2(eidx)) 
    surface_vertices_local(vertex_index(mesh%edges_v1(eidx)),:) = mesh%vertices(mesh%edges_v1(eidx),:)
    surface_vertices_local(vertex_index(mesh%edges_v2(eidx)),:) = mesh%vertices(mesh%edges_v2(eidx),:)
end do 
allocate(vdata_int(size(surface_vertices_local,1),2))
allocate(vdata_real(size(surface_vertices_local,1),2))

!open vtu file
open(11,file=filename) 

!write headers
write(11,'(A)') '<VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian">'
write(11,'(A)') ' <UnstructuredGrid>'

!write mesh data header
write(11,'(A,I0,A,I0,A)') '  <Piece NumberOfPoints="',size(surface_vertices_local,1),'" NumberOfCells="',size(surface_edges),'">'

!write vertices
write(11,'(A)') '   <Points>'
write(11,'(A)') '    <DataArray type="Float64" NumberOfComponents="3" Format="ascii">'
do ii=1,size(surface_vertices_local,1)
    write(11,'(A,E23.16,A,E23.16,A,E23.16)') '     ',surface_vertices_local(ii,1),' ',surface_vertices_local(ii,2),' ',0.0d0
end do 
write(11,'(A)') '    </DataArray>'
write(11,'(A)') '   </Points>'

!write cells header
write(11,'(A)') '   <Cells>'

!write cells
mesh%edges_tag(:) = 0 
write(11,'(A)') '    <DataArray type="Int32" Name="connectivity" Format="ascii">'
do ii=1,size(surface_edges)
    write(11,'(A,I0)') '     ',surface_edges_local(ii,1) - 1
    write(11,'(A,I0)') '     ',surface_edges_local(ii,2) - 1
end do 
write(11,'(A)') '    </DataArray>'

!write offsets
write(11,'(A)') '    <DataArray type="Int32" Name="offsets" Format="ascii">'
offset = 0
do ii=1,size(surface_edges)
    offset = offset + 2
    write(11,'(A,I0)') '     ',offset
end do 
write(11,'(A)') '    </DataArray>'

!write cell types 
write(11,'(A)') '    <DataArray type="UInt8" Name="types" Format="ascii">'
do ii=1,size(surface_edges)
    write(11,'(A)') '     3'
end do 
write(11,'(A)') '    </DataArray>'

!write cells footer
write(11,'(A)') '   </Cells>'

!write cell data  ====================
!write cell data header
write(11,'(A)') '   <CellData>'

!mach
write(11,'(A)') '    <DataArray type="Float64" Name="Mach" format="ascii" NumberOfComponents="1">'
do ii=1,size(surface_edges)
    eidx = surface_edges(ii)
    if (mesh%edges_c1(eidx) .GT. 0) then 
        cadj = mesh%edges_c1(eidx) 
    else
        cadj = mesh%edges_c2(eidx) 
    end if 
    mesh%mach(cadj) = sqrt(mesh%u(cadj)**2 + mesh%v(cadj)**2)/speed_of_sound(mesh%p(cadj),mesh%rho(cadj),options%gamma)
    write(11,'(A,E23.16)')'     ',mesh%mach(cadj)
end do 
write(11,'(A)') '    </DataArray>'

!cp
write(11,'(A)') '    <DataArray type="Float64" Name="Cp" format="ascii" NumberOfComponents="1">'
do ii=1,size(surface_edges)
    eidx = surface_edges(ii)
    if (mesh%edges_c1(eidx) .GT. 0) then 
        cadj = mesh%edges_c1(eidx) 
    else
        cadj = mesh%edges_c2(eidx) 
    end if 
    mesh%cp(cadj) = pressure_coefficient(mesh%p(cadj),options)
    write(11,'(A,E23.16)')'     ',mesh%cp(cadj)
end do 
write(11,'(A)') '    </DataArray>'

!p
write(11,'(A)') '    <DataArray type="Float64" Name="Pressure" format="ascii" NumberOfComponents="1">'
do ii=1,size(surface_edges)
    eidx = surface_edges(ii)
    if (mesh%edges_c1(eidx) .GT. 0) then 
        cadj = mesh%edges_c1(eidx) 
    else
        cadj = mesh%edges_c2(eidx) 
    end if 
    write(11,'(A,E23.16)')'     ',mesh%p(cadj)
end do 
write(11,'(A)') '    </DataArray>'

!rho 
write(11,'(A)') '    <DataArray type="Float64" Name="Density" format="ascii" NumberOfComponents="1">'
do ii=1,size(surface_edges)
    eidx = surface_edges(ii)
    if (mesh%edges_c1(eidx) .GT. 0) then 
        cadj = mesh%edges_c1(eidx) 
    else
        cadj = mesh%edges_c2(eidx) 
    end if 
    write(11,'(A,E23.16)')'     ',mesh%rho(cadj)
end do 
write(11,'(A)') '    </DataArray>'

!velocity 
write(11,'(A)') '    <DataArray type="Float64" Name="Velocity" format="ascii" NumberOfComponents="3">'
do ii=1,size(surface_edges)
    eidx = surface_edges(ii)
    if (mesh%edges_c1(eidx) .GT. 0) then 
        cadj = mesh%edges_c1(eidx) 
    else
        cadj = mesh%edges_c2(eidx) 
    end if 
    write(11,'(A,E23.16,A,E23.16,A,E23.16)')'     ',mesh%u(cadj),' ',mesh%v(cadj),' ',0.0d0 
end do 
write(11,'(A)') '    </DataArray>'

!rhores
if (options%mode == 'solve') then 
    write(11,'(A)') '    <DataArray type="Float64" Name="Density Resdidual" format="ascii" NumberOfComponents="1">'
    do ii=1,size(surface_edges)
        eidx = surface_edges(ii)
        if (mesh%edges_c1(eidx) .GT. 0) then 
            cadj = mesh%edges_c1(eidx) 
        else
            cadj = mesh%edges_c2(eidx) 
        end if 
        write(11,'(A,E23.16)')'     ',mesh%residual(cadj)
    end do 
    write(11,'(A)') '    </DataArray>'
end if 

!write adjoint variables
if (options%mode == 'adjoint') then 

    !cell colour 
    write(11,'(A)') '    <DataArray type="Int32" Name="cell_colour" format="ascii" NumberOfComponents="1">'
    do ii=1,size(surface_edges)
        eidx = surface_edges(ii)
        if (mesh%edges_c1(eidx) .GT. 0) then 
            cadj = mesh%edges_c1(eidx) 
        else
            cadj = mesh%edges_c2(eidx) 
        end if 
        write(11,'(A,I0)')'     ',mesh%cells_colour(cadj)
    end do 
    write(11,'(A)') '    </DataArray>'

    !psirho 
    write(11,'(A)') '    <DataArray type="Float64" Name="psi_rho" format="ascii" NumberOfComponents="1">'
    do ii=1,size(surface_edges)
        eidx = surface_edges(ii)
        if (mesh%edges_c1(eidx) .GT. 0) then 
            cadj = mesh%edges_c1(eidx) 
        else
            cadj = mesh%edges_c2(eidx) 
        end if 
        write(11,'(A,E23.16)')'     ',mesh%psi_rho(cadj)
    end do 
    write(11,'(A)') '    </DataArray>'

    !psiuv 
    write(11,'(A)') '    <DataArray type="Float64" Name="psi_uv" format="ascii" NumberOfComponents="3">'
    do ii=1,size(surface_edges)
        eidx = surface_edges(ii)
        if (mesh%edges_c1(eidx) .GT. 0) then 
            cadj = mesh%edges_c1(eidx) 
        else
            cadj = mesh%edges_c2(eidx) 
        end if 
        write(11,'(A,E23.16,A,E23.16,A,E23.16)')'     ',mesh%psi_u(cadj),' ',mesh%psi_v(cadj),' ',0.0d0 
    end do 
    write(11,'(A)') '    </DataArray>'

    !psie 
    write(11,'(A)') '    <DataArray type="Float64" Name="psi_e" format="ascii" NumberOfComponents="1">'
    do ii=1,size(surface_edges)
        eidx = surface_edges(ii)
        if (mesh%edges_c1(eidx) .GT. 0) then 
            cadj = mesh%edges_c1(eidx) 
        else
            cadj = mesh%edges_c2(eidx) 
        end if 
        write(11,'(A,E23.16)')'     ',mesh%psi_e(cadj)
    end do 
    write(11,'(A)') '    </DataArray>'
end if 

!write cell data footer
write(11,'(A)') '   </CellData>'
!write cell data  ====================

!write point data  ====================
!write point data header
write(11,'(A)') '   <PointData>'

!write adjoint variables
if (options%mode == 'adjoint') then 

    !vertex colour 
    write(11,'(A)') '    <DataArray type="Int32" Name="vertex_colour" format="ascii" NumberOfComponents="1">'
    vdata_int(:,1) = 0
    do ii=1,mesh%nvertex
        if (vertex_index(ii) .NE. 0) then 
            vdata_int(vertex_index(ii),1) = mesh%vertices_colour(ii)
        end if 
    end do
    do ii=1,size(surface_vertices_local,1)
        write(11,'(A,I0)')'     ',vdata_int(ii,1)
    end do 
    write(11,'(A)') '    </DataArray>'

    !vertex derivative 
    write(11,'(A)') '    <DataArray type="Float64" Name="vertex_derivative" format="ascii" NumberOfComponents="3">'
    vdata_real(:,:) = 0.0d0 
    do ii=1,mesh%nvertex
        if (vertex_index(ii) .NE. 0) then 
            vdata_real(vertex_index(ii),1) = mesh%vertex_derivative_x(ii)
            vdata_real(vertex_index(ii),2) = mesh%vertex_derivative_y(ii)
        end if 
    end do
    do ii=1,size(surface_vertices_local,1)
        write(11,'(A,E23.16,A,E23.16,A,E23.16)')'     ',vdata_real(ii,1),' ',vdata_real(ii,2),' ',0.0d0 
    end do 
    write(11,'(A)') '    </DataArray>'
end if 

!write point data footer
write(11,'(A)') '   </PointData>'
!write point data  ====================

!write footers
write(11,'(A)') '  </Piece>'
write(11,'(A)') ' </UnstructuredGrid>'
write(11,'(A)') '</VTKFile>'
end subroutine write_surface_vtu

!write flow field =========================
subroutine write_flow_field(filename,mesh)
implicit none 

!variables - inout
character(*), intent(in) :: filename
type(mesh_type) :: mesh 

!variables local
integer(in64) :: cc 

!write flow data 
open(11,file=filename) 
do cc=1,mesh%ncell
    write(11,'(E23.16,A,E23.16,A,E23.16,A,E23.16,A,E23.16)') mesh%rho(cc),' ',mesh%u(cc),' ',mesh%v(cc),' ',mesh%p(cc),' ',mesh%e(cc)
end do 
close(11)
return 
end subroutine write_flow_field

!read flow field =========================
subroutine read_flow_field(filename,mesh)
implicit none 

!variables - inout
character(*), intent(in) :: filename
type(mesh_type) :: mesh 

!variables local
integer(in64) :: cc 

!write flow data 
open(11,file=filename) 
do cc=1,mesh%ncell
    read(11,*) mesh%rho(cc),mesh%u(cc),mesh%v(cc),mesh%p(cc),mesh%e(cc)
end do 
close(11)
return 
end subroutine read_flow_field

!write gradient =========================
subroutine write_gradient(filename,mesh)
implicit none 

!variables - inout
character(*), intent(in) :: filename
type(mesh_type) :: mesh 

!variables local
integer(in64) :: vv  

!write
open(11,file=filename) 
do vv=1,mesh%nvertex
    write(11,'(E23.16,A,E23.16)') mesh%vertex_derivative_x(vv),' ',mesh%vertex_derivative_y(vv)
end do 
close(11)
return 
end subroutine write_gradient

!write forces =========================
subroutine write_forces(filename,mesh)
implicit none 

!variables - inout
character(*), intent(in) :: filename
type(mesh_type) :: mesh 

!write
open(11,file=filename) 
write(11,'(A,E23.16)') 'cl = ',mesh%cl
write(11,'(A,E23.16)') 'cd = ',mesh%cd
write(11,'(A,E23.16)') 'rhores = ',mesh%rhores
write(11,'(A,E23.16)') 'psires = ',mesh%psires
close(11)
return 
end subroutine write_forces

end module flux_io
