!flux 2d mesh module 
!max wood
!version : 2.0.0
!updated : 15-11-26

!module 
module flux_mesh
use flux_data
use flux_geometry
contains

!mesh from gpu ===============
subroutine retrive_mesh_from_gpu(mesh)
implicit none 

!variables - inout
type(mesh_type) :: mesh 

!retirive data
!$acc update self(mesh%rho,mesh%u,mesh%v,mesh%p,mesh%residual)
return 
end subroutine retrive_mesh_from_gpu

!allocate mesh gpu ===============
subroutine allocate_mesh_gpu(mesh)
implicit none 

!variables - inout 
type(mesh_type) :: mesh

!copy the mesh object
!$acc enter data copyin(mesh)

!copy the allocated arrays
!$acc enter data copyin( &
!$acc& mesh%rho, &
!$acc& mesh%u, &
!$acc& mesh%v, &
!$acc& mesh%p, &
!$acc& mesh%e, &
!$acc& mesh%cp, &
!$acc& mesh%mach, &
!$acc& mesh%edges_length, &
!$acc& mesh%edges_nx, &
!$acc& mesh%edges_ny, &
!$acc& mesh%edges_dx, &
!$acc& mesh%edges_dy, &
!$acc& mesh%edges_c1, &
!$acc& mesh%edges_c2, &
!$acc& mesh%cells_edges_start, &
!$acc& mesh%cells_edges, &
!$acc& mesh%cells_edges_sign, &
!$acc& mesh%cells_volume)

!allocate the temporary solution arrays on the gpu 
!$acc enter data create(mesh%w10)
!$acc enter data create(mesh%w20)
!$acc enter data create(mesh%w30)
!$acc enter data create(mesh%w40)
!$acc enter data create(mesh%w1)
!$acc enter data create(mesh%w2)
!$acc enter data create(mesh%w3)
!$acc enter data create(mesh%w4)

!$acc enter data create(mesh%l1)
!$acc enter data create(mesh%l2)
!$acc enter data create(mesh%l3)
!$acc enter data create(mesh%l4)

!$acc enter data create(mesh%cells_specrad)
!$acc enter data create(mesh%cells_dt)
!$acc enter data create(mesh%residual)
!$acc enter data create(mesh%cells_psensor)



!$acc enter data create(mesh%edges_r1)
!$acc enter data create(mesh%edges_r2)
!$acc enter data create(mesh%edges_r3)
!$acc enter data create(mesh%edges_r4)

!$acc enter data create(mesh%edges_l1)
!$acc enter data create(mesh%edges_l2)
!$acc enter data create(mesh%edges_l3)
!$acc enter data create(mesh%edges_l4)

!$acc enter data create(mesh%edges_d1)
!$acc enter data create(mesh%edges_d2)
!$acc enter data create(mesh%edges_d3)
!$acc enter data create(mesh%edges_d4)
!$acc enter data create(mesh%edges_specrad)

!$acc enter data create(mesh%edges_pn)
!$acc enter data create(mesh%edges_pd)



end subroutine allocate_mesh_gpu

!allocate mesh gpu (complex) ===============
subroutine allocate_mesh_gpu_cpx(mesh)
implicit none 

!variables - inout 
type(mesh_type_cpx) :: mesh

!copy the mesh object
!$acc enter data copyin(mesh)

!copy the allocated arrays
!$acc enter data copyin( &
!$acc& mesh%rho, &
!$acc& mesh%u, &
!$acc& mesh%v, &
!$acc& mesh%p, &
!$acc& mesh%e, &
!$acc& mesh%cp, &
!$acc& mesh%mach, &
!$acc& mesh%edges_length, &
!$acc& mesh%edges_nx, &
!$acc& mesh%edges_ny, &
!$acc& mesh%edges_dx, &
!$acc& mesh%edges_dy, &
!$acc& mesh%edges_c1, &
!$acc& mesh%edges_c2, &
!$acc& mesh%cells_edges_start, &
!$acc& mesh%cells_edges, &
!$acc& mesh%cells_edges_sign, &
!$acc& mesh%cells_volume)

!allocate the temporary solution arrays on the gpu 
!$acc enter data create(mesh%w10)
!$acc enter data create(mesh%w20)
!$acc enter data create(mesh%w30)
!$acc enter data create(mesh%w40)
!$acc enter data create(mesh%w1)
!$acc enter data create(mesh%w2)
!$acc enter data create(mesh%w3)
!$acc enter data create(mesh%w4)

!$acc enter data create(mesh%l1)
!$acc enter data create(mesh%l2)
!$acc enter data create(mesh%l3)
!$acc enter data create(mesh%l4)

!$acc enter data create(mesh%cells_specrad)
!$acc enter data create(mesh%cells_dt)
!$acc enter data create(mesh%residual)
!$acc enter data create(mesh%cells_psensor)



!$acc enter data create(mesh%edges_r1)
!$acc enter data create(mesh%edges_r2)
!$acc enter data create(mesh%edges_r3)
!$acc enter data create(mesh%edges_r4)

!$acc enter data create(mesh%edges_l1)
!$acc enter data create(mesh%edges_l2)
!$acc enter data create(mesh%edges_l3)
!$acc enter data create(mesh%edges_l4)

!$acc enter data create(mesh%edges_d1)
!$acc enter data create(mesh%edges_d2)
!$acc enter data create(mesh%edges_d3)
!$acc enter data create(mesh%edges_d4)
!$acc enter data create(mesh%edges_specrad)

!$acc enter data create(mesh%edges_pn)
!$acc enter data create(mesh%edges_pd)



end subroutine allocate_mesh_gpu_cpx

!allocate mesh flowvars ===============
subroutine allocate_mesh_flowvars(mesh)
implicit none 

!variables - inout 
type(mesh_type) :: mesh

!allocate
allocate(mesh%rho(mesh%ncell))
allocate(mesh%u(mesh%ncell))
allocate(mesh%v(mesh%ncell))
allocate(mesh%p(mesh%ncell))
allocate(mesh%e(mesh%ncell))
allocate(mesh%cp(mesh%ncell))
allocate(mesh%mach(mesh%ncell))

allocate(mesh%cells_specrad(mesh%ncell))
allocate(mesh%cells_dt(mesh%ncell))
allocate(mesh%residual(mesh%ncell))
allocate(mesh%cells_psensor(mesh%ncell))

allocate(mesh%w10(mesh%ncell))
allocate(mesh%w20(mesh%ncell))
allocate(mesh%w30(mesh%ncell))
allocate(mesh%w40(mesh%ncell))
allocate(mesh%w1(mesh%ncell))
allocate(mesh%w2(mesh%ncell))
allocate(mesh%w3(mesh%ncell))
allocate(mesh%w4(mesh%ncell))
allocate(mesh%l1(mesh%ncell))
allocate(mesh%l2(mesh%ncell))
allocate(mesh%l3(mesh%ncell))
allocate(mesh%l4(mesh%ncell))

allocate(mesh%edges_r1(mesh%nedge))
allocate(mesh%edges_r2(mesh%nedge))
allocate(mesh%edges_r3(mesh%nedge))
allocate(mesh%edges_r4(mesh%nedge))
allocate(mesh%edges_l1(mesh%nedge))
allocate(mesh%edges_l2(mesh%nedge))
allocate(mesh%edges_l3(mesh%nedge))
allocate(mesh%edges_l4(mesh%nedge))

allocate(mesh%edges_d1(mesh%nedge))
allocate(mesh%edges_d2(mesh%nedge))
allocate(mesh%edges_d3(mesh%nedge))
allocate(mesh%edges_d4(mesh%nedge))
allocate(mesh%edges_specrad(mesh%nedge))
allocate(mesh%edges_pn(mesh%nedge))
allocate(mesh%edges_pd(mesh%nedge))
end subroutine allocate_mesh_flowvars

!initialise mesh ===============
subroutine initialise_mesh(mesh)
implicit none

!variables - inout 
type(mesh_type) :: mesh

!variables - local
! integer(in32) :: ii,jj 
! integer(in32) :: ceentry

!sort edges 
call sort_mesh_edges(mesh)

!build cell-edge linking csr arrays
call link_cells2edges(mesh)

!debug ===
! do ii = 1,2!mesh%ncell
!     print *, '====== cell: ',ii, 'nedge = ',mesh%cells_edges_start(ii+1) - mesh%cells_edges_start(ii)
!     do jj=mesh%cells_edges_start(ii),mesh%cells_edges_start(ii+1)-1
!         ceentry = mesh%cells_edges(jj)
!         print *, 'edge = ',ceentry,' : ',mesh%edges_c1(ceentry),mesh%edges_c2(ceentry),' sign = ',mesh%cells_edges_sign(jj)
!     end do 
! end do 
!debug ===

!evaluate cell volumes 
call get_cell_volumes(mesh)

!get edge geometries 
call get_edge_geometries(mesh)
end subroutine initialise_mesh

!get cell nvertex ===============
function get_cell_nvertex(mesh,cidx) result(nvertex)
implicit none

!variables - inout
integer(in32) :: cidx,nvertex
type(mesh_type) :: mesh

!evaluate
nvertex = mesh%cells_edges_start(cidx+1) - mesh%cells_edges_start(cidx)
end function get_cell_nvertex

!get cell vertices ===============
function get_cell_vertices(mesh,cidx) result(cell_vertices)
implicit none

!variables - inout
integer(in32) :: cidx
type(mesh_type) :: mesh
integer(in32), dimension(:), allocatable :: cell_vertices

!variables - local
integer(in32) :: ii,jj 
integer(in32) :: vidx,eidx,etgt,cnvtx,nvf

!set array size 
cnvtx = get_cell_nvertex(mesh,cidx)
allocate(cell_vertices(cnvtx))

!get first vertex at start of edge on this cell
eidx = mesh%cells_edges(mesh%cells_edges_start(cidx))
if (mesh%edges_c1(eidx) == cidx) then 
    vidx = mesh%edges_v1(eidx)
else
    vidx = mesh%edges_v2(eidx)
end if 

!accumulate vertices
cell_vertices(:) = -1
cell_vertices(1) = vidx
do ii=2,cnvtx

    !get next vertex
    if (mesh%edges_v1(eidx) == vidx) then 
        vidx = mesh%edges_v2(eidx)
    elseif (mesh%edges_v2(eidx) == vidx) then 
        vidx = mesh%edges_v1(eidx)
    end if  

    !get next edge 
    nvf = 0 
    do jj=mesh%cells_edges_start(cidx),mesh%cells_edges_start(cidx+1)-1
        etgt = mesh%cells_edges(jj)
        if (etgt .NE. eidx) then 
            if (mesh%edges_v1(etgt) == vidx) then 
                eidx = etgt
                nvf = 1
                exit
            elseif (mesh%edges_v2(etgt) == vidx) then 
                eidx = etgt
                nvf = 1
                exit
            end if 
        end if 
    end do 
    if (nvf == 0) then 
        print *, '** cell next edge not located'
    end if 

    !accumulate
    cell_vertices(ii) = vidx
end do 
end function get_cell_vertices

!get vertex ncell ===============
function get_vertex_ncell(mesh,vidx) result(ncell)
implicit none

!variables - inout
integer(in64) :: vidx,ncell
type(mesh_type) :: mesh

!evaluate
ncell = mesh%vertex_cells_start(vidx+1) - mesh%vertex_cells_start(vidx)
end function get_vertex_ncell

!get vertex ncell (complex) ===============
function get_vertex_ncell_cpx(mesh,vidx) result(ncell)
implicit none

!variables - inout
integer(in64) :: vidx,ncell
type(mesh_type_cpx) :: mesh

!evaluate
ncell = mesh%vertex_cells_start(vidx+1) - mesh%vertex_cells_start(vidx)
end function get_vertex_ncell_cpx

!build vertex-cell csr ===============
subroutine link_vertices2cells(mesh)
implicit none 

!variables - inout
type(mesh_type) :: mesh

!variables - local
integer(in32) :: ii,jj 
integer(in32) :: vidx,vcidx,nvertexcells
integer(in32) :: vertex_ncell(mesh%nvertex)
integer(in32), dimension(:), allocatable :: cell_vertices

!count cells on each vertex
vertex_ncell(:) = 0
do ii=1,mesh%ncell
    cell_vertices = get_cell_vertices(mesh,ii)
    do jj=1,size(cell_vertices)
        vertex_ncell(cell_vertices(jj)) = vertex_ncell(cell_vertices(jj)) + 1
    end do 
end do 

!get vertex start indices 
allocate(mesh%vertex_cells_start(mesh%nvertex+1))
mesh%vertex_cells_start(:) = 0 
mesh%vertex_cells_start(1) = 1
do ii=2,mesh%nvertex+1 
    mesh%vertex_cells_start(ii) = mesh%vertex_cells_start(ii-1) + vertex_ncell(ii-1)
end do 

!accumulate cells to vertices
nvertexcells = mesh%vertex_cells_start(mesh%nvertex+1) - 1
allocate(mesh%vertex_cells(nvertexcells))
vertex_ncell(:) = 0
do ii=1,mesh%ncell
    cell_vertices = get_cell_vertices(mesh,ii)
    do jj=1,size(cell_vertices)
        vidx = cell_vertices(jj)
        vcidx = mesh%vertex_cells_start(vidx) + vertex_ncell(vidx)
        mesh%vertex_cells(vcidx) = ii
        vertex_ncell(cell_vertices(jj)) = vertex_ncell(cell_vertices(jj)) + 1
    end do 
end do 
end subroutine link_vertices2cells

!build cell-edge csr ===============
subroutine link_cells2edges(mesh)
implicit none 

!variables - inout
type(mesh_type) :: mesh

!variables - local
integer(in32) :: ii 
integer(in32) :: cidx,ceidx
integer(in32) :: cell_nedge(mesh%ncell)

!count edges in each cell
cell_nedge(:) = 0
do ii=1,mesh%nedge
    cell_nedge(mesh%edges_c1(ii)) = cell_nedge(mesh%edges_c1(ii)) + 1
    if (mesh%edges_c2(ii) > 0) then
        cell_nedge(mesh%edges_c2(ii)) = cell_nedge(mesh%edges_c2(ii)) + 1
    end if 
end do
mesh%cell_max_nedge = maxval(cell_nedge)
mesh%cell_min_nedge = minval(cell_nedge)

!get cell start indices 
allocate(mesh%cells_edges_start(mesh%ncell+1))
mesh%cells_edges_start(:) = 0 
mesh%cells_edges_start(1) = 1
do ii=2,mesh%ncell+1 
    mesh%cells_edges_start(ii) = mesh%cells_edges_start(ii-1) + cell_nedge(ii-1)
end do 

!accumulate edges to cells and set the edge sign 
mesh%ncell_edges = mesh%cells_edges_start(mesh%ncell+1) - 1
allocate(mesh%cells_edges(mesh%ncell_edges))
allocate(mesh%cells_edges_sign(mesh%ncell_edges))
cell_nedge(:) = 0 
do ii=1,mesh%nedge
    cidx = mesh%edges_c1(ii)
    ceidx = mesh%cells_edges_start(cidx) + cell_nedge(cidx)
    mesh%cells_edges(ceidx) = ii
    mesh%cells_edges_sign(ceidx) = 1.0d0
    cell_nedge(cidx) = cell_nedge(cidx) + 1
    cidx = mesh%edges_c2(ii)
    if (cidx > 0) then
        ceidx = mesh%cells_edges_start(cidx) + cell_nedge(cidx)
        mesh%cells_edges(ceidx) = ii
        mesh%cells_edges_sign(ceidx) = -1.0d0
        cell_nedge(cidx) = cell_nedge(cidx) + 1
    end if 
end do 
end subroutine link_cells2edges

!get number of cells adjacent to each cell ===============
subroutine get_cells_ncadj(mesh)
implicit none 

!variables - inout
type(mesh_type) :: mesh

!variables - local
integer(in64) :: ii

!evaluate 
allocate(mesh%cells_ncadj(mesh%ncell))
mesh%cells_ncadj(:) = 0
do ii=1,mesh%nedge
    if ((mesh%edges_c1(ii) .GT. 0) .AND. (mesh%edges_c2(ii) .GT. 0)) then 
        mesh%cells_ncadj(mesh%edges_c1(ii)) = mesh%cells_ncadj(mesh%edges_c1(ii)) + 1
        mesh%cells_ncadj(mesh%edges_c2(ii)) = mesh%cells_ncadj(mesh%edges_c2(ii)) + 1
    end if 
end do 
return 
end subroutine get_cells_ncadj


!get edge geometries ===============
subroutine get_edge_geometries(mesh)
implicit none

!variables - inout
type(mesh_type) :: mesh

!variables - local
integer(in32) :: ii

!allocate
if (.NOT. allocated(mesh%edges_length)) then 
    allocate(mesh%edges_length(mesh%nedge))
    allocate(mesh%edges_nx(mesh%nedge))
    allocate(mesh%edges_ny(mesh%nedge))
    allocate(mesh%edges_dx(mesh%nedge))
    allocate(mesh%edges_dy(mesh%nedge))
end if 

!evaluate 
do ii=1,mesh%nedge
    mesh%edges_dx(ii) = mesh%vertices(mesh%edges_v2(ii),1) - mesh%vertices(mesh%edges_v1(ii),1)
    mesh%edges_dy(ii) = mesh%vertices(mesh%edges_v2(ii),2) - mesh%vertices(mesh%edges_v1(ii),2)
    mesh%edges_length(ii) = sqrt(mesh%edges_dx(ii)**2 + mesh%edges_dy(ii)**2)
    mesh%edges_nx(ii) = mesh%edges_dy(ii)/mesh%edges_length(ii)
    mesh%edges_ny(ii) = -mesh%edges_dx(ii)/mesh%edges_length(ii)
end do 
end subroutine get_edge_geometries

!get edge geometries (complex) ===============
subroutine get_edge_geometries_cpx(mesh)
implicit none

!variables - inout
type(mesh_type_cpx) :: mesh

!variables - local
integer(in32) :: ii

!allocate
if (.NOT. allocated(mesh%edges_length)) then 
    allocate(mesh%edges_length(mesh%nedge))
    allocate(mesh%edges_nx(mesh%nedge))
    allocate(mesh%edges_ny(mesh%nedge))
    allocate(mesh%edges_dx(mesh%nedge))
    allocate(mesh%edges_dy(mesh%nedge))
end if 

!evaluate 
do ii=1,mesh%nedge
    mesh%edges_dx(ii) = mesh%vertices(mesh%edges_v2(ii),1) - mesh%vertices(mesh%edges_v1(ii),1)
    mesh%edges_dy(ii) = mesh%vertices(mesh%edges_v2(ii),2) - mesh%vertices(mesh%edges_v1(ii),2)
    mesh%edges_length(ii) = sqrt(mesh%edges_dx(ii)**2 + mesh%edges_dy(ii)**2)
    mesh%edges_nx(ii) = mesh%edges_dy(ii)/mesh%edges_length(ii)
    mesh%edges_ny(ii) = -mesh%edges_dx(ii)/mesh%edges_length(ii)
end do 
end subroutine get_edge_geometries_cpx

!get cell volumes ===============
subroutine get_cell_volumes(mesh)
implicit none

!variables - inout
type(mesh_type) :: mesh

!variables - local
integer(in32) :: ii
real(dp) :: evolume

!evaluate 
allocate(mesh%cells_volume(mesh%ncell))
mesh%cells_volume(:) = 0.0d0
do ii = 1,mesh%nedge
    evolume = edge_volume(mesh%vertices(mesh%edges_v1(ii),:),mesh%vertices(mesh%edges_v2(ii),:))
    mesh%cells_volume(mesh%edges_c1(ii)) = mesh%cells_volume(mesh%edges_c1(ii)) + evolume
    if (mesh%edges_c2(ii) > 0) then
        mesh%cells_volume(mesh%edges_c2(ii)) = mesh%cells_volume(mesh%edges_c2(ii)) - evolume
    end if
end do
end subroutine get_cell_volumes

!get cell volumes (complex) ===============
subroutine get_cell_volumes_cpx(mesh)
implicit none

!variables - inout
type(mesh_type_cpx) :: mesh

!variables - local
integer(in32) :: ii
complex(dp) :: evolume

!evaluate 
allocate(mesh%cells_volume(mesh%ncell))
mesh%cells_volume(:) = 0.0d0
do ii = 1,mesh%nedge
    evolume = edge_volume_cpx(mesh%vertices(mesh%edges_v1(ii),:),mesh%vertices(mesh%edges_v2(ii),:))
    mesh%cells_volume(mesh%edges_c1(ii)) = mesh%cells_volume(mesh%edges_c1(ii)) + evolume
    if (mesh%edges_c2(ii) > 0) then
        mesh%cells_volume(mesh%edges_c2(ii)) = mesh%cells_volume(mesh%edges_c2(ii)) - evolume
    end if
end do
end subroutine get_cell_volumes_cpx

!sort cells ===============


!sort edges ===============
subroutine sort_mesh_edges(mesh)
implicit none

!variables - inout
type(mesh_type) :: mesh

!variables - local
integer(in32) :: ii
integer(in32) :: edge_order(mesh%nedge)
integer(in32) :: edge_v1_tmp(mesh%nedge),edge_v2_tmp(mesh%nedge),edge_c1_tmp(mesh%nedge),edge_c2_tmp(mesh%nedge)

!sort edges
call sort_edges(mesh%edges_c1,mesh%edges_c2,edge_order)

!sort arrays
do ii=1,mesh%nedge
    edge_v1_tmp(ii) = mesh%edges_v1(edge_order(ii))
    edge_v2_tmp(ii) = mesh%edges_v2(edge_order(ii))
    edge_c1_tmp(ii) = mesh%edges_c1(edge_order(ii))
    edge_c2_tmp(ii) = mesh%edges_c2(edge_order(ii))
end do
mesh%edges_v1(:) = edge_v1_tmp(:)
mesh%edges_v2(:) = edge_v2_tmp(:)
mesh%edges_c1(:) = edge_c1_tmp(:)
mesh%edges_c2(:) = edge_c2_tmp(:)
end subroutine sort_mesh_edges

!sort edges ===============
subroutine sort_edges(cell1, cell2, order)
    implicit none 
    integer(in32), intent(in) :: cell1(:), cell2(:)
    integer(in32), intent(out) :: order(:)
    integer(in32), allocatable :: temp(:)
    integer(in32) :: n, i

    !sort
    n = size(cell1)
    allocate(temp(n))
    do i = 1, n
        order(i) = i
    end do
    call merge_sort(1,n)
    deallocate(temp)

contains

    ! Recursive merge sort
    recursive subroutine merge_sort(lo,hi)
        implicit none 
        integer(in32), intent(in) :: lo,hi
        integer(in32) :: mid
        if (lo >= hi) return
        mid = (lo+hi)/2
        call merge_sort(lo,mid)
        call merge_sort(mid+1,hi)
        call merge(lo,mid,hi)
    end subroutine merge_sort

    !Compare two edges
    logical function edge_less(e1,e2)
        implicit none
        integer(in32), intent(in) :: e1,e2
        integer(in32) :: a1,b1,a2,b2
        integer(in32) :: t

        !Exract cell indices 
        a1 = cell1(e1)
        b1 = cell2(e1)
        a2 = cell1(e2)
        b2 = cell2(e2)

        !Canonicalise edge 1
        if (a1 < 0) then
            t  = a1
            a1 = b1
            b1 = t
        end if
        if (a1 > 0 .and. b1 > 0) then
            if (a1 > b1) then
                t  = a1
                a1 = b1
                b1 = t
            end if
        end if

        !Canonicalise edge 2
        if (a2 < 0) then
            t  = a2
            a2 = b2
            b2 = t
        end if
        if (a2 > 0 .and. b2 > 0) then
            if (a2 > b2) then
                t  = a2
                a2 = b2
                b2 = t
            end if
        end if

        !Compare first cell
        if (a1 < a2) then
            edge_less = .true.
            return
        else if (a1 > a2) then
            edge_less = .false.
            return
        end if

        !Compare second cell / boundary identifier
        if (b1 < b2) then
            edge_less = .true.
        else if (b1 > b2) then
            edge_less = .false.
        else
            edge_less = e1 < e2
        end if
    end function edge_less

    !Merge two sorted sections
    subroutine merge(lo,mid,hi)
        implicit none 
        integer(in32), intent(in) :: lo,mid,hi
        integer(in32) :: i,j,k
        i = lo
        j = mid+1
        k = lo
        do while (i <= mid .and. j <= hi)
            if (edge_less(order(i),order(j))) then
                temp(k) = order(i)
                i = i+1
            else
                temp(k) = order(j)
                j = j+1
            end if
            k = k+1
        end do
        do while (i <= mid)
            temp(k) = order(i)
            i = i+1
            k = k+1
        end do
        do while (j <= hi)
            temp(k) = order(j)
            j = j+1
            k = k+1
        end do
        order(lo:hi) = temp(lo:hi)
    end subroutine merge
end subroutine sort_edges

!extract edges ===============
function extract_edges(mesh,tag) result(edges_idx)
implicit none 

!variables - inout 
integer(in32) :: tag
type(mesh_type) :: mesh 
integer(in32), dimension(:), allocatable :: edges_idx

!variables - local
integer(in32) :: ii 
integer(in32) :: nedge

!accumulate edges adjacent to tag
nedge = 0 
do ii=1,mesh%nedge
    if ((mesh%edges_c1(ii) == tag) .OR. (mesh%edges_c2(ii) == tag)) then
        nedge = nedge + 1
    end if 
end do 
allocate(edges_idx(nedge))
nedge = 0 
do ii=1,mesh%nedge
    if ((mesh%edges_c1(ii) == tag) .OR. (mesh%edges_c2(ii) == tag)) then
        nedge = nedge + 1
        edges_idx(nedge) = ii 
    end if 
end do 
end function extract_edges

end module flux_mesh