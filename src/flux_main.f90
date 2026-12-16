!flux 2d - a cell based euler solver
!max wood
!version : 2.0.2
!updated : 16-12-26

!program 
program flux2d
use flux_io
use flux_data
use flux_mesh
use flux_solve
use flux_adjoint
implicit none 

!variables
type(mesh_type) :: mesh
type(options_type) :: options

!set default options 
call set_default_options(options)

!read command arguments 
call get_command_arguments(options)

!read options 
call read_options(options)

!display splash 
if (options%cdisplay) then
    write(*,'(A)') ' '
    write(*,'(A)')'+--------------------------------------------+'
    write(*,'(A)')'|                flux GPU 2d                 |'
    write(*,'(A)')'|      2d unstructured euler flow solver     |'
    write(*,'(A)')'|       Version 2.0.2 || 16/12/2026          |'
    write(*,'(A)')'|                 Max Wood                   |'
    write(*,'(A)')'|           University of Bristol            |'
    write(*,'(A)')'|    Department of Aerospace Engineering     |'
    write(*,'(A)')'+--------------------------------------------+'
    if (options%mode == 'solve') then !primal solve
        write(*,'(A)') '                {primal solve}                 '
    elseif (options%mode == 'adjoint') then !adjoint solve
        write(*,'(A)') '                {adjoint solve}                 '
    end if 
    write(*,'(A)') ' '
end if

!import and preprocess mesh 
if (options%cdisplay) then
    write(*,'(A)') '--> reading mesh: '//trim(options%meshpath)//trim(options%meshname)
end if 
call read_mesh(mesh,options%meshpath)
if (options%cdisplay) then
    write(*,'(A,I0,A)') '    {ncell = ',mesh%ncell,'}' 
    write(*,'(A,I0,A)') '    {nedge = ',mesh%nedge,'}' 
    write(*,'(A,I0,A)') '    {nvertex = ',mesh%nvertex,'}' 
end if 
if (options%cdisplay) then
    write(*,'(A)') '--> preprocessing mesh'
end if 
call initialise_mesh(mesh)
if (options%cdisplay) then
    write(*,'(A,I0,A,I0,A)') '    {cell nedge (max/min) = ',mesh%cell_max_nedge,' / ',mesh%cell_min_nedge,'}'
    write(*,'(A,E12.6,A,E12.6,A)') '    {cell volume (max/min) = ',maxval(mesh%cells_volume),' / ',minval(mesh%cells_volume),'}' 
end if 

!initialise the flowfield
if (options%cdisplay) then
    write(*,'(A)') '--> initialising'
end if 
call allocate_mesh_flowvars(mesh)
call initialise_flow(mesh,options)

!mode switch 
if (options%mode == 'solve') then !primal solve

    !solve 
    if (options%cdisplay) then
        write(*,'(A)') '--> solving'
    end if 
    call flux_flow_solve(mesh,options)

    !post-process 
    call write_flowfield_vtu(mesh,options,'flow.vtu')
    call write_surface_vtu(mesh,options,'surface.vtu')
    call write_flow_field('flowfield',mesh)
    call write_forces('forces',mesh)
elseif (options%mode == 'adjoint') then !adjoint solve

    !import solution
    call read_flow_field('flowfield',mesh)

    !adjoint solve 
    call flux_adjoint_solve(mesh,options)

    !post-process 
    call write_flowfield_vtu(mesh,options,'flow.vtu')
    call write_surface_vtu(mesh,options,'surface.vtu')
    call write_gradient('gradient',mesh)
    call write_forces('forces',mesh)
end if 
if (options%cdisplay) then
    print *, 'COMPLETE'
end if 
end program flux2d