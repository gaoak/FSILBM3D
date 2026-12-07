! SPDX-License-Identifier: GPL-3.0-or-later
!
! FSILBM3D
! Copyright (C) 2025-2026 Ankang Gao and contributors

module SolidBody
    use ConstParams
    use SolidSolver
#ifdef USE_CUDA
    use cudafor
    use cuda_lbm_backend, only: cuda_backend_ibm_setup,cuda_backend_ibm_prepare,cuda_backend_ibm_penalty, &
                                cuda_backend_ibm_tolerance,cuda_backend_ibm_download_force,cuda_backend_spread_ibm_force
    use cuda_lbm_backend, only: cuda_lbm_state
#endif
    implicit none
    private
#ifdef USE_CUDA
    ! number of penalty iterations executed on the device between two
    ! host-side convergence checks
    integer, parameter :: IBM_CHECK_INTERVAL = 1
#endif
    ! Immersed boundary method parameters
    public :: m_nFish,m_nGroup
    integer:: m_nFish,m_nGroup,m_ntolLBM
    real(8):: m_dtolLBM,m_IBPenaltyAlpha,m_denIn,m_uvwIn(3),m_Aref,m_Eref,m_Fref,m_Lref,m_Pref,m_Tref,m_Uref
    integer:: m_boundaryConditions(1:6)
    integer, allocatable :: m_numX(:),m_numY(:),m_numZ(:),m_fishNum(:)
    real(8), allocatable :: m_XYZo(:,:)
    ! nFish     number of bodies
    ! ntolLBM maximum number of iterations for IB force calculation
    ! dtolIBM   tolerance for IB force calculation
    ! Pbeta     coefficient in penalty force calculation
    public :: VBodies,read_solid_files,allocate_solid_memory,Initialise_solid_bodies,Write_solid_v_bodies,Write_solid_v_forces, &
              FSInteraction_force,Calculate_Solid_params,Solver,Write_solid_cont,Read_solid_cont,write_solid_field, &
              Write_solid_Check, write_solid_Information,calculate_reference_params,set_solidbody_parameters
    type :: VirtualBody
        type(BeamSolver):: rbm
        ! vitural body in which fluid ID
        integer :: v_carrierFluidId
        !!!virtual infomation
        !!!virtual body surface
        integer :: v_nelmts
        integer :: v_type
        ! v_type
        ! -1 body given by surface mesh
        ! 1 plate given by line mesh
        ! 2 rod given by line mesh
        integer :: v_move = 0 ! 0 stationary 1 moving
        integer :: count_Interp = 0
        real(8), allocatable :: v_Exyz0(:, :) ! initial element center (x, y, z), required for type 3
        real(8), allocatable :: v_Exyz(:, :) ! element center (x, y, z)
#ifdef USE_CUDA
        ! pinned so the per-step IBM uploads can be queued asynchronously
        real(8), allocatable, pinned :: v_Ea(:) ! element area
#else
        real(8), allocatable :: v_Ea(:) ! element area
#endif
        !area center with equal weight on both sides
#ifdef USE_CUDA
        real(8), allocatable, pinned :: v_Evel(:, :)
        real(8), allocatable, pinned :: v_Eforce(:, :) ! element center (x, y, z)
        integer(2), allocatable, pinned :: v_Ei(:, :) ! element stencial integer index [ix-1,ix,ix1,ix2, iy-1,iy,iy1,iy2, iz-1,iz,iz1,iz2]
        real(4), allocatable, pinned :: v_Ew(:, :) ! element stential weight [wx-1, wx, wx1, wx2, wy-1, wy, wy1, wy2, wz-1, wz, wz1, wz2]
#else
        real(8), allocatable :: v_Evel(:, :)
        real(8), allocatable :: v_Eforce(:, :) ! element center (x, y, z)
        integer(2), allocatable :: v_Ei(:, :) ! element stencial integer index [ix-1,ix,ix1,ix2, iy-1,iy,iy1,iy2, iz-1,iz,iz1,iz2]
        real(4), allocatable :: v_Ew(:, :) ! element stential weight [wx-1, wx, wx1, wx2, wy-1, wy, wy1, wy2, wz-1, wz, wz1, wz2]
#endif
        !calculated using central linear and angular velocities
        integer,allocatable :: vtor(:)! of size fake_npts
        integer,allocatable :: rtov(:)! of size real_npts+1
        
    contains
        procedure :: Initialise => Initialise_
        procedure :: PlateBuild => PlateBuild_
        procedure :: SurfaceBuild => SurfaceBuild_
        procedure :: UpdatePosVelArea => UpdatePosVelArea_
        procedure :: PlateUpdatePosVelArea => PlateUpdatePosVelArea_
        procedure :: SurfaceBuildPosVelArea => SurfaceBuildPosVelArea_
        procedure :: SurfaceUpdatePosVel => SurfaceUpdatePosVel_
        procedure :: Write_body => Write_body_
        procedure :: Write_force => Write_force_
        procedure :: Write_moment => Write_moment_
        procedure :: PlateWrite_body => PlateWrite_body_
        procedure :: SurfaceWrite_body => SurfaceWrite_body_
        procedure :: UpdateElmtInterp => UpdateElmtInterp_
        procedure :: PenaltyForce => PenaltyForce_
        procedure :: FluidVolumeForce => FluidVolumeForce_
        procedure :: vtor_f => vtor_
    end type VirtualBody
    type(VirtualBody), allocatable :: VBodies(:)

    contains

    SUBROUTINE read_solid_files(filename,g)
        ! read global body parameters
        ! GeoGamma     : scaling factor for geometric stiffness in the tangent matrix
        ! NewmarkGamma : Newmark time-integration parameter gamma
        ! NewmarkBeta  : Newmark time-integration parameter beta
        ! dampK        : stiffness-proportional damping coefficient
        ! dampM        : mass-proportional damping coefficient
        implicit none
        character(LEN=40),intent(in):: filename
        real(8),intent(in):: g(3)
        character(LEN=256):: buffer
        real(8):: GeoGamma,NewmarkGamma,NewmarkBeta,dampK,dampM,dtolFEM
        integer:: isKB,ntolFEM
        integer:: iFish,ifishGroup
        character(LEN=40) :: t_FEmeshName,keywordstr
        integer:: t_iBodyModel,t_iBodyType,t_isMotionGiven(6)
        real(8):: t_denR,t_psR,t_EmR,t_tcR,t_KB,t_KS,t_St
        real(8):: t_freq,firstXYZ(1:3),deltaXYZ(1:3)
        real(8):: t_initXYZVel(3),t_XYZAmpl(3),t_XYZPhi(3),t_AoAo(3),t_AoAAmpl(3),t_AoAPhi(3)
        integer:: order1=0,order2=0,order3=0,lineX,lineY,lineZ
        character(LEN=40),allocatable:: FEmeshName(:)
        integer,allocatable:: iBodyModel(:),iBodyType(:),isMotionGiven(:,:)
        real(8),allocatable:: denR(:),psR(:),EmR(:),tcR(:),KB(:),KS(:)
        real(8),allocatable:: initXYZVel(:,:),XYZAmpl(:,:),XYZPhi(:,:),freq(:),St(:)
        real(8),allocatable:: AoAo(:,:),AoAAmpl(:,:),AoAPhi(:,:)
        ! read body parameters from inflow file
        open(unit=111, file=filename, status='old', action='read')
        keywordstr = 'SolidBody'
        call found_keyword(111,keywordstr)
        call readNextData(111, buffer)
        read(buffer,*)    m_IBPenaltyAlpha,GeoGamma
        call readNextData(111, buffer)
        read(buffer,*)    NewmarkGamma,NewmarkBeta
        call readNextData(111, buffer)
        read(buffer,*)    dampK,dampM
        call readNextData(111, buffer)
        read(buffer,*)    dtolFEM,ntolFEM
        call readNextData(111, buffer)
        read(buffer,*)    m_nFish,m_nGroup,isKB
        if(m_IBPenaltyAlpha.le.1.d-6) then
            write(*,*) 'ERROR: IBPenaltyalpha should be positive (default 1)', m_IBPenaltyAlpha
            stop
        endif
        ! set solid solver global parameters
        call Set_SolidSolver_Params(dampK,dampM,GeoGamma,NewmarkGamma,NewmarkBeta,dtolFEM,ntolFEM,isKB,g)
        allocate(FEmeshName(m_nFish),m_fishNum(m_nGroup+1),iBodyModel(m_nFish),iBodyType(m_nFish),isMotionGiven(6,m_nFish), &
                denR(m_nFish),psR(m_nFish),EmR(m_nFish),tcR(m_nFish),KB(m_nFish),KS(m_nFish),initXYZVel(3,m_nFish), & 
                m_XYZo(3,m_nFish),m_numX(m_nGroup),m_numY(m_nGroup),m_numZ(m_nGroup),XYZAmpl(3,m_nFish),XYZPhi(3,m_nFish), &
                freq(m_nFish),St(m_nFish),AoAo(3,m_nFish),AoAAmpl(3,m_nFish),AoAPhi(3,m_nFish))
        ! read fish parameters for each type
        m_fishNum(1)=1
        do ifishGroup = 1,m_nGroup
            call readNextData(111, buffer)
            read(buffer,*)    m_fishNum(ifishGroup+1),m_numX(ifishGroup),m_numY(ifishGroup),m_numZ(ifishGroup)
            call readNextData(111, buffer)
            read(buffer,*)    t_FEmeshName
            call readNextData(111, buffer)
            read(buffer,*)    t_iBodyModel,t_iBodyType
            call readNextData(111, buffer)
            read(buffer,*)    t_isMotionGiven(1:3)
            call readNextData(111, buffer)
            read(buffer,*)    t_isMotionGiven(4:6)
            call readNextData(111, buffer)
            read(buffer,*)    t_denR,t_psR
            call readNextData(111, buffer)
            if(isKB==0) then
                read(buffer,*)    t_EmR,t_tcR
            else
                read(buffer,*)    t_KB,t_KS
            endif
            call readNextData(111, buffer)
            read(buffer,*)    t_freq,t_St
            call readNextData(111, buffer)
            read(buffer,*)    firstXYZ(1:3)
            call readNextData(111, buffer)
            read(buffer,*)    deltaXYZ(1:3)
            call readNextData(111, buffer)
            read(buffer,*)    t_initXYZVel(1:3)
            call readNextData(111, buffer)
            read(buffer,*)    t_XYZAmpl(1:3)
            call readNextData(111, buffer)
            read(buffer,*)    t_XYZPhi(1:3)
            call readNextData(111, buffer)
            read(buffer,*)    t_AoAo(1:3)
            call readNextData(111, buffer)
            read(buffer,*)    t_AoAAmpl(1:3)
            call readNextData(111, buffer)
            read(buffer,*)    t_AoAPhi(1:3)
            if(ifishGroup .lt. m_nGroup) call readequal(111)
            order1 = order1 + m_fishNum(ifishGroup  );
            order2 = order2 + m_fishNum(ifishGroup+1);
            ! read parameters for each fish
            do iFish=order1,order2
                FEmeshName(iFish) = t_FEmeshName
                iBodyModel(iFish) = t_iBodyModel
                iBodyType (iFish) = t_iBodyType
                isMotionGiven(1:6,iFish)=t_isMotionGiven(1:6)
                denR(iFish)= t_denR
                psR(iFish) = t_psR
                if(isKB==0) then
                    EmR(iFish) = t_EmR
                    tcR(iFish) = t_tcR
                elseif(isKB==1) then
                    KB(iFish)  = t_KB
                    KS(iFish)  = t_KS
                else
                    EmR(iFish) = 0.0d0
                    tcR(iFish) = 0.0d0
                    KB(iFish)  = 0.0d0
                    KS(iFish)  = 0.0d0
                endif
                freq(iFish) = t_freq
                St(iFish) = t_St
                initXYZVel(1:3,iFish)= t_initXYZVel(1:3)
                XYZAmpl(1:3,iFish) = t_XYZAmpl(1:3)
                XYZPhi(1:3,iFish)  = t_XYZPhi(1:3)
                AoAo(1:3,iFish)    = t_AoAo(1:3)
                AoAAmpl(1:3,iFish) = t_AoAAmpl(1:3)
                AoAPhi(1:3,iFish)  = t_AoAPhi(1:3)
                ! calculate the initial location for each fish
                order3 = iFish - order1
                lineX = mod(order3,m_numX(ifishGroup))
                lineY = mod(order3 / m_numX(ifishGroup), m_numY(ifishGroup))
                lineZ = order3 / (m_numX(ifishGroup)*m_numY(ifishGroup))
                m_XYZo(1,iFish) = firstXYZ(1) + deltaXYZ(1) * dble(lineX)
                m_XYZo(2,iFish) = firstXYZ(2) + deltaXYZ(2) * dble(lineY)
                m_XYZo(3,iFish) = firstXYZ(3) + deltaXYZ(3) * dble(lineZ)
            enddo
        enddo
        close(111)
        ! allocate bodies memory
        allocate(VBodies(m_nFish))
        do iFish = 1,m_nFish
            VBodies(iFish)%v_type = iBodyType(iFish)
            if (iBodyType(iFish).eq.-1) then
                call SurfacetoBeam_write(FEmeshName(iFish))
            endif
            call VBodies(iFish)%rbm%SetSolver(FEmeshName(iFish),&
                iBodyModel(iFish),isMotionGiven(1:6,iFish), &
                denR(iFish),KB(iFish),KS(iFish),EmR(iFish),psR(iFish),tcR(iFish),St(iFish), &
                freq(iFish),initXYZVel(1:3,iFish),m_XYZo(1:3,iFish),XYZAmpl(1:3,iFish),XYZPhi(1:3,iFish), &
                AoAo(1:3,iFish),AoAAmpl(1:3,iFish),AoAPhi(1:3,iFish))
        enddo
    end subroutine read_solid_files


    SUBROUTINE calculate_reference_params(flow)
        USE ConstParams
        USE FlowCondition, only: FlowCondType
        implicit none
        type(FlowCondType),intent(inout):: flow
        integer:: iFish
        real(8):: nUref(1:m_nFish)
        ! reference length
        if(flow%LrefType==0) then
            if(m_nFish.eq.0) then
                flow%Lref = 1.d0
                write(*,*) 'LrefType and nFish is 0, Lref is adjusted to 1'
            else
                flow%Lref = flow%Lchod
            endif
        else
            write(*,*) 'Use input reference length'
        endif
        ! reference velocity
        if(flow%UrefType==0) then
            flow%Uref = dabs(flow%uvwIn(1))
        elseif(flow%UrefType==1) then
            flow%Uref = dabs(flow%uvwIn(2))
        elseif(flow%UrefType==2) then
            flow%Uref = dabs(flow%uvwIn(3))
        elseif(flow%UrefType==3) then
            flow%Uref = dsqrt(flow%uvwIn(1)**2 + flow%uvwIn(2)**2 + flow%uvwIn(3)**2)
        elseif(flow%UrefType==4) then
            if (flow%velocityKind .eq. 2) then
                flow%Uref = dabs(flow%shearRateIn(1))  ! flow%shearRateIn(1) is Velocity Amplitude
            else
                write(*,*) 'oscillatory flow must set velocityKind to 2'
                stop
            endif
        elseif(flow%UrefType==5) then
            flow%Uref = flow%Lref * MAXVAL(VBodies(:)%rbm%Freq)
        elseif(flow%UrefType==6) then
            do iFish=1,m_nFish
            nUref(iFish)=2.d0*pi*VBodies(iFish)%rbm%Freq*MAXVAL(dabs(VBodies(iFish)%rbm%xyzAmpl(1:3)))
            enddo
            flow%Uref = MAXVAL(nUref(:))
        elseif(flow%UrefType==7) then
            do iFish=1,m_nFish
            nUref(iFish)=2.d0*pi*VBodies(iFish)%rbm%Freq*MAXVAL(dabs(VBodies(iFish)%rbm%xyzAmpl(1:3)))*2.D0 !Park 2017 pof
            enddo
            flow%Uref = MAXVAL(nUref(1:m_nFish))
        else
            write(*,*) 'Use input reference velocity'
        endif
        ! reference time
        if(flow%TrefType==0) then
            flow%Tref = flow%Lref / flow%Uref
        elseif(flow%TrefType==1) then
            flow%Tref = 1 / maxval(VBodies(:)%rbm%Freq)
        else
            write(*,*) 'Use input reference time'
        endif
        ! reference acceleration, force, energy, power
        flow%Aref = flow%Uref/flow%Tref
        flow%Fref = 0.5d0*flow%denIn*flow%Uref**2*flow%Asfac
        flow%Eref = 0.5d0*flow%denIn*flow%Uref**2*flow%Asfac*flow%Lref
        flow%Pref = 0.5d0*flow%denIn*flow%Uref**2*flow%Asfac*flow%Uref
        ! fluid viscosity
        flow%nu =  flow%Uref*flow%Lref/flow%Re
        flow%Mu =  flow%nu*flow%denIn
    END SUBROUTINE

    subroutine allocate_solid_memory(Asfac,Lchod,Lspan,AR)
        real(8),intent(out):: Asfac,Lchod,Lspan,AR
        real(8) :: nAsfac(m_nFish),nLchod(m_nFish)
        integer :: iFish,maxN,i
        write(*,'(A)') '========================================================='
        do iFish = 1,m_nFish
            if (sum(abs(VBodies(iFish)%rbm%initXYZVel(1:3))) .gt. 1d-5 .or. &
                sum(abs(VBodies(iFish)%rbm%XYZAmpl(1:3)))    .gt. 1d-5 .or. &
                sum(abs(VBodies(iFish)%rbm%AoAAmpl(1:3)))    .gt. 1d-5 .or. &
                sum(VBodies(iFish)%rbm%isMotionGiven(1:6))   .lt. 6 ) then
                VBodies(iFish)%v_move = 1
            endif
            call VBodies(iFish)%rbm%ReadBuild(nAsfac(iFish),nLchod(iFish))
            write(*,*)'read FEMeshFile ',iFish,'end,',' isMoving: ',VBodies(iFish)%v_move
        enddo
        write(*,'(A)') '========================================================='
        if (m_nFish .gt. 0) then
            !Use the object with the largest area as the reference object
            maxN  = maxloc(nAsfac, dim=1)
            Asfac = nAsfac(maxN)
            Lchod = nLchod(maxN)
            if (VBodies(maxN)%v_type .eq. 1) then
                Lspan = sum([(VBodies(maxN)%rbm%m_elements(i)%spanlen, i=1,VBodies(maxN)%rbm%nEL)]) / dble(VBodies(maxN)%rbm%nEL)
            else
                Lspan = maxval([(VBodies(maxN)%rbm%m_elements(i)%x00(3), VBodies(maxN)%rbm%m_elements(i)%x00(9), i=1,VBodies(maxN)%rbm%nEL)]) - &
                        minval([(VBodies(maxN)%rbm%m_elements(i)%x00(3), VBodies(maxN)%rbm%m_elements(i)%x00(9), i=1,VBodies(maxN)%rbm%nEL)])
            endif
            if((Lchod-1.0d0)<=1.0d-2)Lchod=1.0d0
            if((Lspan-1.0d0)<=1.0d-2)Lspan=1.0d0
            if (VBodies(maxN)%v_type .eq. 1) then
                AR    = Lspan**2/Asfac
            else
                AR    = 1.d0
            endif
        else
            Asfac = 0.d0
            Lchod = 0.d0
            Lspan = 0.d0
            AR = 0.d0
        endif
    end subroutine allocate_solid_memory

    subroutine set_solidbody_parameters(denIn,uvwIn,BndConds,&
        Aref,Eref,Fref,Lref,Pref,Tref,Uref,ntolLBM,dtolLBM)
        implicit none
        real(8),intent(in):: denIn,uvwIn(1:3),Aref,Eref,Fref,Lref,Pref,Tref,Uref,dtolLBM
        integer,intent(in):: BndConds(1:6),ntolLBM
        real(8):: Lthck,uMax
        ! set gobal parameters
        m_denIn = denIn
        m_uvwIn = uvwIn
        m_boundaryConditions(1:6) = BndConds(1:6)
        m_Aref = Aref
        m_Eref = Eref
        m_Fref = Fref
        m_Lref = Lref
        m_Pref = Pref
        m_Tref = Tref
        m_Uref = Uref
        m_ntolLBM = ntolLBM
        m_dtolLBM = dtolLBM
        call Calculate_Solid_params(uMax,Lthck)
    end subroutine set_solidbody_parameters

    subroutine Initialise_solid_bodies(time)
        implicit none
        real(8),intent(in):: time
        integer :: iFish
        do iFish = 1,m_nFish
            call VBodies(iFish)%rbm%Initialise(time)
            call VBodies(iFish)%Initialise()
        enddo
    end subroutine Initialise_solid_bodies

    subroutine Initialise_(this)
        ! read beam central line file and allocate memory
        implicit none
        class(VirtualBody), intent(inout) :: this
        if (this%v_type .eq. 1) then
            call this%PlateBuild()
        elseif (this%v_type .eq. -1) then
            call this%SurfaceBuild()
        else
            write(*,*) 'not implemented body type', this%v_type
            stop
        endif
    end subroutine Initialise_

    subroutine Calculate_Solid_params(uMax,Lthck)
        implicit none
        real(8),intent(out):: Lthck,uMax
        integer:: iFish
        real(8):: nLthck(m_nFish)
        uMax = 0.d0
        do iFish = 1,m_nFish
            call VBodies(iFish)%rbm%calculate_angle_material(m_Lref, m_Uref, m_denIn, uMax, m_uvwIn, nLthck(iFish))
        enddo
        Lthck = maxval(nLthck)
    end subroutine Calculate_Solid_params

    SUBROUTINE Solver(bodies,time,isubstep,deltat,subdeltat)
        implicit none
        integer,intent(in):: bodies(0:m_nFish)
        integer,intent(in):: isubstep
        real(8),intent(in):: time,deltat,subdeltat
        integer:: iFish, i
        !$OMP PARALLEL DO SCHEDULE(DYNAMIC) PRIVATE(iFish)
        do i = 1,bodies(0)
            iFish = bodies(i)
            call VBodies(iFish)%rbm%structure(iFish,time,isubstep,deltat,subdeltat)
        enddo !do iFish=1,nFish
        !$OMP END PARALLEL DO
    END SUBROUTINE

!    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!    write structure field, tecplot ASCII format
!    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    subroutine Write_solid_v_bodies(time)
        implicit none
        real(8),intent(in):: time
        integer :: i,iFish
        integer,parameter::nameLen=10,idfile=100
        character (LEN=nameLen):: fileName
        !write time titles
        write(fileName,'(I10)') nint(time/m_Tref*1d5)
        fileName = adjustr(fileName)
        do i=1,nameLen
            if(fileName(i:i)==' ')fileName(i:i)='0'
        enddo
        open(idfile, FILE='./DatBodySpan/BodiesVirtual_'//trim(fileName)//'.dat')
        write(idfile,'(A)') 'TITLE = "ASCII File."'
        write(idfile,'(A)') 'VARIABLES = "x" "y" "z"'
        !write fake solids
        do iFish = 1,m_nFish
            call VBodies(iFish)%Write_body(iFish,time,idfile)
        enddo
        close(idfile)
    end subroutine Write_solid_v_bodies

    !    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !    write virtual-body force field, tecplot ASCII format
    !    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    subroutine Write_solid_v_forces(time)
        implicit none
        real(8),intent(in) :: time
        integer :: i, iFish
        integer,parameter :: nameLen=10, idfile=101
        character(LEN=nameLen) :: fileName
        ! write time titles
        write(fileName,'(I10)') nint(time/m_Tref*1d5)
        fileName = adjustr(fileName)
        do i=1,nameLen
            if(fileName(i:i)==' ')fileName(i:i)='0'
        enddo
        open(idfile, FILE='./DatBodySpan/ForcesVirtual_'//trim(fileName)//'.dat')
        write(idfile,'(A)') 'TITLE = "ASCII File."'
        write(idfile,'(A)') 'VARIABLES = "x" "y" "z" "fx" "fy" "fz" "Mx" "My" "Mz"'
        !write fake solid force
        do iFish = 1, m_nFish
            call VBodies(iFish)%Write_force(iFish, idfile)
        enddo
        close(idfile)
    end subroutine Write_solid_v_forces

!    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!    write check point file for restarting simulation
!    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    subroutine Write_solid_cont(fid)
        implicit none
        integer,intent(in):: fid
        integer:: iFish
        do iFish = 1,m_nFish
            call VBodies(iFish)%rbm%write_solid_temp(fid)
        enddo
    end subroutine

!    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!    read check point file for restarting simulation
!    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    subroutine Read_solid_cont(fid)
        implicit none
        integer,intent(in):: fid
        integer:: iFish
        do iFish = 1,m_nFish
            call VBodies(iFish)%rbm%read_solid_temp(fid)
        enddo
    end subroutine

!    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!    write structure field, tecplot ASCII format
!    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    subroutine write_solid_field(time)
        implicit none
        real(8),intent(in):: time
        integer:: i,iFish
        integer,parameter::nameLen=10,idfile=100
        character (LEN=nameLen):: fileName
        ! write time titles
        write(fileName,'(I10)') nint(time/m_Tref*1d5)
        fileName = adjustr(fileName)
        DO  i=1,nameLen
            if(fileName(i:i)==' ')fileName(i:i)='0'
        END DO
        open(idfile,FILE='./DatBody/Bodies_'//trim(fileName)//'.dat')
        write(idfile, '(A)') 'TITLE = "ASCII File."'
        write(idfile, '(A)') 'VARIABLES = "x" "y" "z" "u" "v" "w" "ax" "ay" "az" "fxi" "fyi" "fzi" "fxr" "fyr" "fzr"'
        do iFish=1,m_nFish
            call VBodies(iFish)%rbm%write_solid(m_Lref,m_Uref,m_Aref,m_Fref,iFish,idfile)
        enddo
        close(idfile)
    end subroutine

!    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!    write solid parameters for checking, tecplot ASCII format
!    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    subroutine Write_solid_Check(filename)
        implicit none
        character(len=40):: filename
        character(len=4):: IDstr
        integer:: iFish
        open(111,file=filename,position='append')
        do iFish=1,m_nFish
            write(IDstr,'(I4.4)')iFish
            write(111,'(A,A,A  )')'============================= nFish = ',IDstr,' =============================='
            write(IDstr,'(I4.4)')VBodies(iFish)%v_carrierFluidId
            write(111,'(A,A    )') 'inWhichBlock : ', IDstr
            write(111,'(A,A    )')'---------------------------------------------------------------------------'
            call VBodies(iFish)%rbm%write_solid_params(111)
            call VBodies(iFish)%rbm%write_solid_materials(111)
        enddo
        write(111,'(A      )')'===================================================================='
        close(111)
    end subroutine

!   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!   write solid data
!   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    subroutine write_solid_Information(time,solidProbingNum,solidProbingNode)
        implicit none
        integer,intent(in):: solidProbingNum,solidProbingNode(solidProbingNum)
        real(8),intent(in):: time
        integer,parameter::nameLen1=10,groupLen=3,probeLen=4,idfile=100
        integer:: i,j,iFish,iGroup,order1,order2
        character (LEN=nameLen1):: timeName
        character (LEN=groupLen):: groupNum
        character (LEN=probeLen):: probeNum
        !write time titles
        write(timeName,'(I10)') nint(time/m_Tref*1d5)
        timeName = adjustr(timeName)
        do  i=1,nameLen1
            if(timeName(i:i)==' ')timeName(i:i)='0'
        enddo
        !write solid information in each group
        order1 = 0
        order2 = 0
        do iGroup=1,m_nGroup
            write(groupNum,'(I3)') iGroup
            groupNum = adjustr(groupNum)
            do  i=1,groupLen
                    if(groupNum(i:i)==' ') groupNum(i:i)='0'
            enddo
            ! write zone titles
            open(idfile,file='./DatInfo/Group'//trim(groupNum)//'_forces.dat',position='append')
            write(idfile, '(A,A,A,A,I0,A,I0,A,I0,A)') ' ZONE T = "time',trim(timeName),'"',', I = ',m_numX(iGroup),', J = ',m_numY(iGroup),', K = ',m_numZ(iGroup),', f = point'
            close(idfile)
            ! (Remove the "!" if moment calculation is required)
            ! open(idfile,file='./DatInfo/Group'//trim(groupNum)//'_moment.dat',position='append')
            ! write(idfile, '(A,A,A,A,I0,A,I0,A,I0,A)') ' ZONE T = "time',trim(timeName),'"',', I = ',m_numX(iGroup),', J = ',m_numY(iGroup),', K = ',m_numZ(iGroup),', f = point'
            ! close(idfile)
            open(idfile,file='./DatInfo/Group'//trim(groupNum)//'_firstNode.dat',position='append')
            write(idfile, '(A,A,A,A,I0,A,I0,A,I0,A)') ' ZONE T = "time',trim(timeName),'"',', I = ',m_numX(iGroup),', J = ',m_numY(iGroup),', K = ',m_numZ(iGroup),', f = point'
            close(idfile)
            open(idfile,file='./DatInfo/Group'//trim(groupNum)//'_lastNode.dat',position='append')
            write(idfile, '(A,A,A,A,I0,A,I0,A,I0,A)') ' ZONE T = "time',trim(timeName),'"',', I = ',m_numX(iGroup),', J = ',m_numY(iGroup),', K = ',m_numZ(iGroup),', f = point'
            close(idfile)
            open(idfile,file='./DatInfo/Group'//trim(groupNum)//'_centerNode.dat',position='append')
            write(idfile, '(A,A,A,A,I0,A,I0,A,I0,A)') ' ZONE T = "time',trim(timeName),'"',', I = ',m_numX(iGroup),', J = ',m_numY(iGroup),', K = ',m_numZ(iGroup),', f = point'
            close(idfile)
            open(idfile,file='./DatInfo/Group'//trim(groupNum)//'_nodeAverage.dat',position='append')
            write(idfile, '(A,A,A,A,I0,A,I0,A,I0,A)') ' ZONE T = "time',trim(timeName),'"',', I = ',m_numX(iGroup),', J = ',m_numY(iGroup),', K = ',m_numZ(iGroup),', f = point'
            close(idfile)
            open(idfile,file='./DatInfo/Group'//trim(groupNum)//'_power.dat',position='append')
            write(idfile, '(A,A,A,A,I0,A,I0,A,I0,A)') ' ZONE T = "time',trim(timeName),'"',', I = ',m_numX(iGroup),', J = ',m_numY(iGroup),', K = ',m_numZ(iGroup),', f = point'
            close(idfile)
            open(idfile,file='./DatInfo/Group'//trim(groupNum)//'_energy.dat',position='append')
            write(idfile, '(A,A,A,A,I0,A,I0,A,I0,A)') ' ZONE T = "time',trim(timeName),'"',', I = ',m_numX(iGroup),', J = ',m_numY(iGroup),', K = ',m_numZ(iGroup),', f = point'
            close(idfile)
            do  j=1,solidProbingNum
                write(probeNum,'(I4.4)') j
                open(idfile,file='./DatInfo/Group'//trim(groupNum)//'_solidProbes_'//trim(probeNum)//'.dat',position='append')
                write(idfile, '(A,A,A,A,I0,A,I0,A,I0,A)') ' ZONE T = "time',trim(timeName),'"',', I = ',m_numX(iGroup),', J = ',m_numY(iGroup),', K = ',m_numZ(iGroup),', f = point'
                close(idfile)
            enddo
            !write solid data
            order1 = order1 + m_fishNum(iGroup  );
            order2 = order2 + m_fishNum(iGroup+1);
            do iFish=order1,order2
                call VBodies(iFish)%rbm%write_solid_info(groupNum,m_XYZo(1:3,iFish),m_Lref,m_Uref,m_Aref,m_Fref,m_Pref,m_Eref)
                call VBodies(iFish)%rbm%write_solid_probes(groupNum,m_XYZo(1:3,iFish),solidProbingNum,solidProbingNode(1:solidProbingNum),m_Lref,m_Uref,m_Aref)
                ! (Remove the "!" if moment calculation is required)
                ! call VBodies(iFish)%Write_moment(groupNum, m_XYZo(1:3,iFish), m_Lref, m_Fref)
            enddo
        enddo
    end subroutine

#ifdef USE_CUDA
    subroutine FSInteraction_force(bodies,dt,dh,xmin,ymin,zmin,xDim,yDim,zDim,uuu,force,cuda_state)
#else
    subroutine FSInteraction_force(bodies,dt,dh,xmin,ymin,zmin,xDim,yDim,zDim,uuu,force)
#endif
        implicit none
        integer,intent(in):: bodies(0:m_nFish)
        real(8),intent(in):: dt,dh,xmin,ymin,zmin
        integer,intent(in):: xDim,yDim,zDim
        real(8),intent(inout)::uuu(zDim,yDim,xDim,1:3)
        real(8),intent(inout)::force(zDim,yDim,xDim,1:3)
#ifdef USE_CUDA
        type(cuda_lbm_state), intent(inout), optional :: cuda_state
#endif
        integer :: i,iFish
        do i = 1,bodies(0)
            iFish = bodies(i)
            call VBodies(iFish)%UpdatePosVelArea()
        enddo
#ifdef USE_CUDA
        call calculate_interaction_force(bodies,dt,dh,xmin,ymin,zmin,xDim,yDim,zDim,uuu,force,cuda_state)
#else
        call calculate_interaction_force(bodies,dt,dh,xmin,ymin,zmin,xDim,yDim,zDim,uuu,force)
#endif
    end subroutine

    subroutine PlateUpdatePosVelArea_(this)
        !   compute displacement, velocity, area at surface element center
        IMPLICIT NONE
        class(VirtualBody), intent(inout) :: this
        integer :: i,s,cnt,i1,i2
        real(8) :: tmpxyz(3), tmpvel(3), dirc(3)
        real(8) :: dh, left, len, dl, ls, area, IBPenaltyBeta
        real(8) :: omega(3), rspan(3), wspin(3)
        real(8) :: dir_norm
        IBPenaltyBeta = - m_IBPenaltyalpha* 2.0d0*m_denIn
        do i = 1,this%rbm%nEL
            i1 = this%rbm%m_elements(i)%node0
            i2 = this%rbm%m_elements(i)%node1
            tmpxyz = 0.5d0 * (this%rbm%pos(1:3,i1) + this%rbm%pos(1:3,i2))
            tmpvel = 0.5d0 * (this%rbm%vel(1:3,i1) + this%rbm%vel(1:3,i2))
            omega = 0.5d0 * (this%rbm%vel(4:6,i1) + this%rbm%vel(4:6,i2))
            left = this%rbm%m_elements(i)%Lspan
            len = this%rbm%m_elements(i)%spanlen
            dl = len / dble(this%rbm%m_elements(i)%Nspan)
            dh = this%rbm%m_elements(i)%len1
            area = dl * dh * IBPenaltyBeta
            ! Timoshenko-consistent spanwise/material extension direction
            dirc(1:3) = 0.5d0 * (this%rbm%m_elements(i)%triad_n1(1:3,2) + &
                                 this%rbm%m_elements(i)%triad_n2(1:3,2))
            dir_norm = dsqrt(dot_product(dirc, dirc))
            if (dir_norm .gt. 1.0d-12) then
                dirc = dirc / dir_norm
            else
                dirc = this%rbm%m_elements(i)%triad_ee(1:3,2)
            endif
            cnt = this%rtov(i) - 1
            do s=1,this%rbm%m_elements(i)%Nspan
                ls = dl * (0.5d0 + dble(s-1)) - left
                rspan = dirc * ls
                wspin = [ omega(2)*rspan(3) - omega(3)*rspan(2), &
                          omega(3)*rspan(1) - omega(1)*rspan(3), &
                          omega(1)*rspan(2) - omega(2)*rspan(1) ]
                this%v_Exyz(1:3,cnt+s) = tmpxyz + rspan
                this%v_Evel(1:3,cnt+s) = tmpvel + wspin
                this%v_Ea(cnt+s) = area
            enddo
        enddo
    end subroutine PlateUpdatePosVelArea_

    subroutine SurfaceBuildPosVelArea_(this,Surfacetmpnpts,Surfacetmpnelmts,Surfacetmpxyz,Surfacetmpele)
        !   compute displacement, velocity, area at surface element center
        IMPLICIT NONE
        class(VirtualBody), intent(inout) :: this
        integer:: Surfacetmpnpts, Surfacetmpnelmts
        real(8) :: Surfacetmpxyz(3,Surfacetmpnpts)
        integer :: Surfacetmpele(3,Surfacetmpnelmts)
        integer :: i,i1,i2,i3
        real(8) :: A(3),B(3),C(3),tmparea,IBPenaltyBeta
        IBPenaltyBeta = - m_IBPenaltyalpha* 2.0d0*m_denIn
        do i = 1,Surfacetmpnelmts
            i1 = Surfacetmpele(1,i)
            i2 = Surfacetmpele(2,i)
            i3 = Surfacetmpele(3,i)
            A = Surfacetmpxyz(1:3,i1)
            B = Surfacetmpxyz(1:3,i2)
            C = Surfacetmpxyz(1:3,i3)
            call cpt_incenter(this%v_Exyz0(1:3,i))
            call cpt_area(tmparea)
            this%v_Ea(i) = tmparea*IBPenaltyBeta
        enddo
        call this%SurfaceUpdatePosVel()
        contains
        subroutine cpt_incenter(Exyz)
            implicit none
            real(8), intent(out) :: Exyz(3)
            real(8) :: x1, x2, x3, y1, y2, y3, z1, z2, z3
            real(8) :: la, lb, lc, invC
                x1=A(1)
                x2=B(1)
                x3=C(1)
                y1=A(2)
                y2=B(2)
                y3=C(2)
                z1=A(3)
                z2=B(3)
                z3=C(3)
                la = sqrt((x2 - x3)**2 + (y2 - y3)**2 + (z2 - z3)**2)
                lb = sqrt((x3 - x1)**2 + (y3 - y1)**2 + (z3 - z1)**2)
                lc = sqrt((x1 - x2)**2 + (y1 - y2)**2 + (z1 - z2)**2)
                invC = 1 / (la + lb + lc)
                Exyz(1) = (la*x1 + lb*x2 + lc*x3) * invC
                Exyz(2) = (la*y1 + lb*y2 + lc*y3) * invC
                Exyz(3) = (la*z1 + lb*z2 + lc*z3) * invC
        end subroutine cpt_incenter
        subroutine cpt_area(area)
            implicit none
            real(8), intent(out) :: area
            real(8) :: x1, x2, x3, y1, y2, y3, z1, z2, z3, ax, ay, az
                x1=A(1)
                x2=B(1)
                x3=C(1)
                y1=A(2)
                y2=B(2)
                y3=C(2)
                z1=A(3)
                z2=B(3)
                z3=C(3)
                ax =((z1-z2)*(y3-y2) + (y2-y1)*(z3-z2))
                ay =((x1-x2)*(z3-z2) + (z2-z1)*(x3-x2))
                az =((y1-y2)*(x3-x2) + (x2-x1)*(y3-y2))
                area=dsqrt( ax*ax + ay*ay + az*az)*0.5d0
        end subroutine cpt_area
    end subroutine SurfaceBuildPosVelArea_

    subroutine SurfaceUpdatePosVel_(this)
        IMPLICIT NONE
        class(VirtualBody), intent(inout) :: this
        real(8) :: rel(3), omg(3)
        integer:: i
        do  i=1,this%v_nelmts
            rel = matmul(this%rbm%TTTnxt(1:3,1:3), this%v_Exyz0(1:3,i))
            this%v_Exyz(1:3,i) = rel + this%rbm%XYZ(1:3)
            omg = this%rbm%WWW3(1:3)
            this%v_Evel(1:3,i) = [omg(2)*rel(3)-omg(3)*rel(2), &
                                  omg(3)*rel(1)-omg(1)*rel(3), &
                                  omg(1)*rel(2)-omg(2)*rel(1)] &
                                  + this%rbm%UVW(1:3)
        enddo
    end subroutine SurfaceUpdatePosVel_

    subroutine UpdatePosVelArea_(this)
        IMPLICIT NONE
        class(VirtualBody), intent(inout) :: this
        if (this%v_type .eq. 1 .and. (this%v_move .eq. 1 .or. this%rbm%iBodyModel .eq. 2)) then
            call this%PlateUpdatePosVelArea()
        elseif (this%v_type .eq. -1 .and. (this%v_move .eq. 1 .or. this%rbm%iBodyModel .eq. 2)) then
            call this%SurfaceUpdatePosVel()
        else
        endif
    end subroutine UpdatePosVelArea_

    FUNCTION vtor_(this,x)
        implicit none
        class(VirtualBody), intent(inout) :: this
        integer, intent(in) :: x
        integer :: vtor_
        vtor_ = 0
        if (this%v_type .eq. 1)then
            vtor_ = this%vtor(x)
        elseif (this%v_type .eq. -1)then
            vtor_ = 1
        endif
    ENDFUNCTION vtor_
    FUNCTION rtov_(this,x)
        implicit none
        class(VirtualBody), intent(inout) :: this
        integer, intent(in) :: x
        integer :: rtov_
        rtov_ = this%rtov(x)
    ENDFUNCTION rtov_

    subroutine UpdateElmtInterp_(this,dh,xmin,ymin,zmin,xDim,yDim,zDim)
        use omp_lib
        IMPLICIT NONE
        class(VirtualBody), intent(inout) :: this
        real(8),intent(in):: dh,xmin,ymin,zmin
        integer,intent(in):: xDim,yDim,zDim
        integer:: ix(-1:2),jy(-1:2),kz(-1:2)
        real(8):: rx(-1:2),ry(-1:2),rz(-1:2)
        real(8)::x0,y0,z0,detx,dety,detz,invdh
        integer::i0,j0,k0,iEL,x,y,z,i,j,k
        !==================================================================================================
        invdh = 1.D0/dh
        i0 = floor((this%v_Exyz(1,1) - xmin) * invdh)
        x0 = xmin + dble(i0) * dh
        i0 = i0 + 1
        j0 = floor((this%v_Exyz(2,1) - ymin) * invdh)
        y0 = ymin + dble(j0) * dh
        j0 = j0 + 1
        k0 = floor((this%v_Exyz(3,1) - zmin) * invdh)
        z0 = zmin + dble(k0) * dh
        k0 = k0 + 1
        ! compute the velocity of IB nodes at element center
        !$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(iEL,i,j,k,x,y,z,rx,ry,rz,detx,dety,detz,ix,jy,kz)
        do  iEL=1,this%v_nelmts
            call minloc_fast(this%v_Exyz(1,iEL), x0, i0, invdh, i, detx)
            call minloc_fast(this%v_Exyz(2,iEL), y0, j0, invdh, j, dety)
            call minloc_fast(this%v_Exyz(3,iEL), z0, k0, invdh, k, detz)
            call trimedindex(i, xDim, ix, m_boundaryConditions(1:2))
            call trimedindex(j, yDim, jy, m_boundaryConditions(3:4))
            call trimedindex(k, zDim, kz, m_boundaryConditions(5:6))
            this%v_Ei(1:4,iEL) = int(ix, kind=2)
            this%v_Ei(5:8,iEL) = int(jy, kind=2)
            this%v_Ei(9:12,iEL) = int(kz, kind=2)
            do x=-1,2
                rx(x)=Phi(dble(x)-detx)
            enddo
            do y=-1,2
                ry(y)=Phi(dble(y)-dety)
            enddo
            do z=-1,2
                rz(z)=Phi(dble(z)-detz)
            enddo
            this%v_Ew(1:4,iEL) = real(rx, kind=4)
            this%v_Ew(5:8,iEL) = real(ry, kind=4)
            this%v_Ew(9:12,iEL) = real(rz, kind=4)
        enddo
        !$OMP END PARALLEL DO

        contains
        ! return the array(index) <= x < array(index+1)
        ! assum uniform grid around x(x=i0) = x0
        SUBROUTINE minloc_fast(x_, x0_, i0_, invdh_, index_, offset_)
            implicit none
            integer, intent(in):: i0_
            real(8), intent(in):: x_, x0_, invdh_
            integer, intent(out):: index_
            real(8), intent(out):: offset_
            offset_ = (x_ - x0_)*invdh_
            index_ = floor(offset_)
            offset_ = offset_ - dble(index_)
            index_ = index_ + i0_
        END SUBROUTINE
        FUNCTION Phi(x_)
            IMPLICIT NONE
            real(8)::Phi,x_,r
            r=dabs(x_)
            if(r<1.0d0)then
                Phi=(3.d0-2.d0*r+dsqrt( 1.d0+4.d0*r*(1.d0-r)))*0.125d0
            elseif(r<2.0d0)then
                Phi=(5.d0-2.d0*r-dsqrt(-7.d0+4.d0*r*(3.d0-r)))*0.125d0
            else
                Phi=0.0d0
            endif
        ENDFUNCTION Phi
        SUBROUTINE trimedindex(i_, xDim_, ix_, boundaryConditions_)
            implicit none
            integer, intent(in):: boundaryConditions_(1:2)
            integer, intent(in):: i_, xDim_
            integer, intent(out):: ix_(-1:2)
            integer:: k_
            do k_=-1,2
                ix_(k_) = i_ + k_
                if (ix_(k_)<1) then
                    if(boundaryConditions_(1).eq.BCPeriodic) then
                        ix_(k_) = modulo(ix_(k_) - 1, xDim_) + 1
                    else if((boundaryConditions_(1).eq.BCSymmetric .or. boundaryConditions_(1).eq.BCstationary_Wall) .and. ix_(k_).eq.0) then
                        ix_(k_) = 2
                    else if((boundaryConditions_(1).eq.BCstationary_Wall_halfway) .and. ix_(k_).eq.0) then
                        ix_(k_) = 1
                    else
                        write(*,*) 'index out of xmin bound', ix_(k_)
                        stop
                    endif
                else if(ix_(k_)>xDim_) then
                    if(boundaryConditions_(2).eq.BCPeriodic) then
                        ix_(k_) = modulo(ix_(k_) - 1, xDim_) + 1
                    else if((boundaryConditions_(2).eq.BCSymmetric .or. boundaryConditions_(2).eq.BCstationary_Wall) .and. ix_(k_).eq.xDim_+1) then
                        ix_(k_) = xDim_ - 1
                    else if((boundaryConditions_(2).eq.BCstationary_Wall_halfway) .and. ix_(k_).eq.xDim_+1) then
                        ix_(k_) = xDim_
                    else
                        write(*,*) 'index out of xmax bound', ix_(k_)
                        stop
                    endif
                endif
                if(ix_(k_)<1 .or. ix_(k_)>xDim_) then
                    write(*,*) 'Adjusted interpolation index out of bounds:', ix_(k_), ' grid dimension:', xDim_
                    stop
                endif
            enddo
        END SUBROUTINE trimedindex
    end subroutine UpdateElmtInterp_

#ifdef USE_CUDA
    SUBROUTINE calculate_interaction_force(bodies,dt,dh,xmin,ymin,zmin,xDim,yDim,zDim,uuu,force,cuda_state)
#else
    SUBROUTINE calculate_interaction_force(bodies,dt,dh,xmin,ymin,zmin,xDim,yDim,zDim,uuu,force)
#endif
        ! calculate elements interaction force using IB method
        IMPLICIT NONE
        integer,intent(in):: bodies(0:m_nFish)
        real(8),intent(in):: dt,dh,xmin,ymin,zmin
        integer,intent(in):: xDim,yDim,zDim
        real(8),intent(inout)::uuu(zDim,yDim,xDim,1:3)
        real(8),intent(inout)::force(zDim,yDim,xDim,1:3)
#ifdef USE_CUDA
        type(cuda_lbm_state), intent(inout), optional :: cuda_state
#endif
        !================================
        integer:: iFish, i, iPass
        integer:: iterLBM, nPass
        real(8):: dmaxLBM,dsum
        real(8)::tol,ntol
        logical:: useGPU
        useGPU = .false.
#ifdef USE_CUDA
        useGPU = present(cuda_state)
#endif
        ! update virtual body shape and velocity
        do i = 1, bodies(0)
            iFish = bodies(i)
            if (VBodies(iFish)%v_move .eq. 1 .or. VBodies(iFish)%rbm%iBodyModel .eq. 2 .or. VBodies(iFish)%count_Interp .eq. 0 ) then
                call VBodies(iFish)%UpdateElmtInterp(dh,xmin,ymin,zmin,xDim,yDim,zDim)
                VBodies(iFish)%count_Interp = 1
            endif
            if(.not.useGPU) VBodies(iFish)%v_Eforce = 0.0d0
        enddo
#ifdef USE_CUDA
        if(useGPU) then
            ! the interpolation geometry and the body velocity only change once
            ! per time step, so they are uploaded here instead of inside the
            ! penalty iteration loop
            call cuda_backend_ibm_setup(cuda_state,bodies(0))
            do i = 1, bodies(0)
                iFish = bodies(i)
                call cuda_backend_ibm_prepare(cuda_state,i,VBodies(iFish)%v_Ei,VBodies(iFish)%v_Ew,VBodies(iFish)%v_Ea, &
                                              VBodies(iFish)%v_Evel,VBodies(iFish)%v_Eforce,upload_area=(VBodies(iFish)%rbm%iBodyModel==2))
            enddo
        endif
#endif
        if (bodies(0) .gt. 0) then
            ! calculate interaction force using immersed-boundary method
            iterLBM=0
            dmaxLBM=1d10
            do  while( iterLBM<m_ntolLBM .and. dmaxLBM>m_dtolLBM)
                ! one penalty iteration per convergence check, exactly like
                ! the CPU version; the host only blocks on the small tolerance
                ! transfer, not on the whole fluid solve
                nPass=1
#ifdef USE_CUDA
                if(useGPU) nPass=min(IBM_CHECK_INTERVAL,m_ntolLBM-iterLBM)
#endif
                dmaxLBM = 0.d0
                dsum=0.0d0
                do iPass = 1,nPass
                    do i = 1, bodies(0)
                        iFish = bodies(i)
#ifdef USE_CUDA
                        if(useGPU) then
                            call VBodies(iFish)%PenaltyForce(dt,dh,xDim,yDim,zDim,tol,ntol,uuu,i,cuda_state)
                        else
                            call VBodies(iFish)%PenaltyForce(dt,dh,xDim,yDim,zDim,tol,ntol,uuu,i)
                        endif
#else
                        call VBodies(iFish)%PenaltyForce(dt,dh,xDim,yDim,zDim,tol,ntol,uuu,i)
#endif
                        dmaxLBM = dmaxLBM + tol
                        dsum = dsum + ntol
                    enddo
                enddo
#ifdef USE_CUDA
                if(useGPU) then
                    ! the tolerance accumulated on the device covers all
                    ! passes and all bodies since the previous check
                    call cuda_backend_ibm_tolerance(cuda_state,tol)
                    dmaxLBM = tol
                    dsum = 0.0d0
                    do i = 1, bodies(0)
                        dsum = dsum + dble(VBodies(bodies(i))%v_nelmts)
                    enddo
                    dsum = dsum*dble(nPass)
                endif
#endif
                if(dsum.gt.0.0d0 .and. m_Uref.ne.0.0d0) then
                    dmaxLBM=dmaxLBM/(dsum * m_Uref)
                else
                    stop 'Invalid IBM residual denominator: dsum must be positive and m_Uref nonzero'
                endif
                iterLBM=iterLBM+nPass
            enddo
        endif
#ifdef USE_CUDA
        if(useGPU) then
            ! the element forces accumulated in device memory are only needed
            ! on the host once the iteration is finished
            do i = 1, bodies(0)
                call cuda_backend_ibm_download_force(cuda_state,i,VBodies(bodies(i))%v_Eforce)
            enddo
        endif
#endif
        ! update body load and fluid force
        do i = 1, bodies(0)
            iFish = bodies(i)
            VBodies(iFish)%rbm%lodFlow = 0.0d0
            ! to do, consider gravity
        enddo
        do i = 1, bodies(0)
            iFish = bodies(i)
#ifdef USE_CUDA
            if(useGPU) then
                call VBodies(iFish)%FluidVolumeForce(dh,xDim,yDim,zDim,force,i,cuda_state)
            else
                call VBodies(iFish)%FluidVolumeForce(dh,xDim,yDim,zDim,force,i)
            endif
#else
            call VBodies(iFish)%FluidVolumeForce(dh,xDim,yDim,zDim,force,i)
#endif
        enddo
    END SUBROUTINE

#ifdef USE_CUDA
    SUBROUTINE FluidVolumeForce_(this,dh,xDim,yDim,zDim,force,slot,cuda_state)
#else
    SUBROUTINE FluidVolumeForce_(this,dh,xDim,yDim,zDim,force,slot)
#endif
        USE, INTRINSIC :: IEEE_ARITHMETIC
        IMPLICIT NONE
        class(VirtualBody), intent(inout) :: this
        real(8),intent(in):: dh
        integer,intent(in):: xDim,yDim,zDim,slot
        real(8),intent(inout)::force(zDim,yDim,xDim,1:3)
#ifdef USE_CUDA
        type(cuda_lbm_state), intent(inout), optional :: cuda_state
#endif
        !==================================================================================================
        integer:: ix(-1:2),jy(-1:2),kz(-1:2)
        real(8):: rx(-1:2),ry(-1:2),rz(-1:2),forcetemp(1:3)
        real(8):: forceElemTemp(3),invh3
        !==================================================================================================
        integer:: x,y,z,iEL,iElem,id0(3),id1(3),im0(3),im1(3)
        real(8):: xc(3),xi(3),rr(3)
        real(8):: momentElemTemp(3)
        logical :: gpu_force
        !==================================================================================================
        invh3 = (1.d0/dh)**3
        gpu_force=.false.
#ifdef USE_CUDA
        if(present(cuda_state)) then
            ! the interpolation geometry and the accumulated element force are
            ! already resident on the device
            call cuda_backend_spread_ibm_force(cuda_state,slot,dh)
            gpu_force=.true.
        endif
#endif
        ! compute the velocity of IB nodes at element center
        do  iEL=1,this%v_nelmts
            ix = this%v_Ei(1:4,iEL)
            jy = this%v_Ei(5:8,iEL)
            kz = this%v_Ei(9:12,iEL)
            rx = this%v_Ew(1:4,iEL)
            ry = this%v_Ew(5:8,iEL)
            rz = this%v_Ew(9:12,iEL)
            forceElemTemp = this%v_Eforce(1:3,iEL)
            ! update the beam loads, including the moment induced by the eccentric IB force.
            ! corresponding structural element
            iElem = this%vtor_f(iEL)
            ! translational DOFs
            id0 = this%rbm%m_elements(iElem)%m_localToGlobal(1:3)
            id1 = this%rbm%m_elements(iElem)%m_localToGlobal(7:9)
            ! rotational DOFs
            im0 = this%rbm%m_elements(iElem)%m_localToGlobal(4:6)
            im1 = this%rbm%m_elements(iElem)%m_localToGlobal(10:12)
            ! moment arm from beam axis center to IB force point
            xc = 0.5d0 * (this%rbm%m_elements(iElem)%x1(1:3) + this%rbm%m_elements(iElem)%x1(7:9))
            xi = this%v_Exyz(1:3,iEL)
            rr = xi - xc
            ! moment caused by the IB force
            momentElemTemp(1) = rr(2)*forceElemTemp(3) - rr(3)*forceElemTemp(2)
            momentElemTemp(2) = rr(3)*forceElemTemp(1) - rr(1)*forceElemTemp(3)
            momentElemTemp(3) = rr(1)*forceElemTemp(2) - rr(2)*forceElemTemp(1)
            ! distribute force and moment equally to the two nodes
            this%rbm%lodFlow(id0) = this%rbm%lodFlow(id0) + 0.5d0 * forceElemTemp(1:3)
            this%rbm%lodFlow(id1) = this%rbm%lodFlow(id1) + 0.5d0 * forceElemTemp(1:3)
            this%rbm%lodFlow(im0) = this%rbm%lodFlow(im0) + 0.5d0 * momentElemTemp(1:3)
            this%rbm%lodFlow(im1) = this%rbm%lodFlow(im1) + 0.5d0 * momentElemTemp(1:3)
            if(gpu_force) cycle
            forceElemTemp(1:3) = forceElemTemp(1:3) * invh3
            do x=-1,2
                do y=-1,2
                    do z=-1,2
                        forceTemp(1:3) = -forceElemTemp(1:3)*rx(x)*ry(y)*rz(z)
                        ! add flow body force
                        force(kz(z),jy(y),ix(x),1:3) = force(kz(z),jy(y),ix(x),1:3) + forceTemp(1:3)
                    enddo
                enddo
            enddo
        enddo
    END SUBROUTINE FluidVolumeForce_

#ifdef USE_CUDA
    SUBROUTINE PenaltyForce_(this,dt,dh,xDim,yDim,zDim,tolerance,ntolsum,uuu,slot,cuda_state)
#else
    SUBROUTINE PenaltyForce_(this,dt,dh,xDim,yDim,zDim,tolerance,ntolsum,uuu,slot)
#endif
        USE, INTRINSIC :: IEEE_ARITHMETIC
        IMPLICIT NONE
        real(8),intent(in):: dt,dh
        integer,intent(in):: xDim,yDim,zDim,slot
        real(8),intent(inout)::uuu(zDim,yDim,xDim,1:3)
        class(VirtualBody), intent(inout) :: this
#ifdef USE_CUDA
        type(cuda_lbm_state), intent(inout), optional :: cuda_state
#endif
        real(8),intent(out)::tolerance, ntolsum
        !======================================================
        integer:: ix(-1:2),jy(-1:2),kz(-1:2)
        real(8):: rx(-1:2),ry(-1:2),rz(-1:2),forcetemp(1:3)
        real(8):: velElemIB(3),forceElemTemp(this%v_nelmts,3),invh3
        !======================================================
        integer:: x,y,z,iEL
        !======================================================
        invh3 = 0.5d0*dt*(1.d0/dh)**3/m_denIn
        tolerance = 0.d0
        ntolsum = dble(this%v_nelmts)
#ifdef USE_CUDA
        if(present(cuda_state)) then
            ! one penalty iteration on the device: the element force stays in
            ! device memory and the tolerance is accumulated by the kernel, so
            ! nothing is copied back here
            call cuda_backend_ibm_penalty(cuda_state,slot,dt,dh,m_denIn)
            tolerance = 0.d0
            ntolsum = 0.d0
            return
        endif
#endif
        ! compute the velocity of IB nodes at element center
        !$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(iEL,x,y,z,rx,ry,rz,ix,jy,kz,velElemIB,forceTemp) reduction(+:tolerance)
        do  iEL=1,this%v_nelmts
            ix = this%v_Ei(1:4,iEL)
            jy = this%v_Ei(5:8,iEL)
            kz = this%v_Ei(9:12,iEL)
            rx = this%v_Ew(1:4,iEL)
            ry = this%v_Ew(5:8,iEL)
            rz = this%v_Ew(9:12,iEL)
            velElemIB(1:3)=0.0d0
            do x=-1,2
                do y=-1,2
                    do z=-1,2
                        velElemIB(1:3)=velElemIB(1:3)+uuu(kz(z),jy(y),ix(x),1:3)*rx(x)*ry(y)*rz(z)
                    enddo
                enddo
            enddo
            velElemIB = this%v_Evel(1:3,iEL)-velElemIB(1:3)
            forceTemp(1:3) = velElemIB(1:3)*this%v_Ea(iEL)
            !if ((.not. IEEE_IS_FINITE(forceTemp(1))) .or. (.not. IEEE_IS_FINITE(forceTemp(2))) .or. (.not. IEEE_IS_FINITE(forceTemp(3)))) then
            !    write(*, *) 'Nan found in forceElemTemp', forceTemp
            !    write(*, *) 'Nan found at (ix, jy, kz)', ix(0), jy(0), kz(0)
            !    stop
            !endif
            tolerance = tolerance + dabs(velElemIB(1)) + dabs(velElemIB(2)) + dabs(velElemIB(3))
            this%v_Eforce(1:3,iEL) = this%v_Eforce(1:3,iEL) + forceTemp
            forceElemTemp(iEL,1:3) = forceTemp * invh3
        enddo
        !$OMP END PARALLEL DO
        if (.not. IEEE_IS_FINITE(tolerance)) then
            write(*, *) 'Nan found in PenaltyForce'
            stop
        endif

        ! correct velocity
        do  iEL=1,this%v_nelmts
            ix = this%v_Ei(1:4,iEL)
            jy = this%v_Ei(5:8,iEL)
            kz = this%v_Ei(9:12,iEL)
            rx = this%v_Ew(1:4,iEL)
            ry = this%v_Ew(5:8,iEL)
            rz = this%v_Ew(9:12,iEL)
            do x=-1,2
                do y=-1,2
                    do z=-1,2
                        uuu(kz(z),jy(y),ix(x),1:3) = uuu(kz(z),jy(y),ix(x),1:3) - forceElemTemp(iEL,1:3)*rx(x)*ry(y)*rz(z)
                    enddo
                enddo
            enddo
        enddo
    END SUBROUTINE PenaltyForce_

    subroutine PlateBuild_(this)
        implicit none
        class(VirtualBody), intent(inout) :: this
        integer:: i, j
        allocate(this%rtov(this%rbm%nEL+1))
        this%v_nelmts = 0
        do i=1,this%rbm%nEL
            this%rtov(i) = this%v_nelmts + 1
            this%v_nelmts = this%v_nelmts + this%rbm%m_elements(i)%Nspan
        enddo
        this%rtov(this%rbm%nEL+1) = this%v_nelmts + 1
        allocate(this%vtor(this%v_nelmts))
        do i=1,this%rbm%nEL
            do j= this%rtov(i), this%rtov(i+1)-1
                this%vtor(j) = i
            enddo
        enddo
        allocate(this%v_Exyz(3,this%v_nelmts), this%v_Ea(this%v_nelmts), this%v_Eforce(3,this%v_nelmts))
        allocate(this%v_Evel(3,this%v_nelmts), this%v_Ei(12,this%v_nelmts), this%v_Ew(12,this%v_nelmts))
        call this%PlateUpdatePosVelArea()
    end subroutine PlateBuild_

    subroutine SurfaceBuild_(this)
        implicit none
        class(VirtualBody), intent(inout) :: this
        integer:: Surfacetmpnpts, Surfacetmpnelmts
        real(8),allocatable :: Surfacetmpxyz(:,:)
        integer,allocatable :: Surfacetmpele(:,:)
        call Read_gmsh(this%rbm%FEmeshName,Surfacetmpnpts,Surfacetmpnelmts,Surfacetmpxyz,Surfacetmpele)
        this%v_nelmts = Surfacetmpnelmts
        allocate(this%v_Exyz0(3,this%v_nelmts))
        allocate(this%v_Exyz(3,this%v_nelmts), this%v_Ea(this%v_nelmts), this%v_Eforce(3,this%v_nelmts))
        allocate(this%v_Evel(3,this%v_nelmts), this%v_Ei(12,this%v_nelmts), this%v_Ew(12,this%v_nelmts))
        call this%SurfaceBuildPosVelArea(Surfacetmpnpts,Surfacetmpnelmts,Surfacetmpxyz,Surfacetmpele)
        deallocate(Surfacetmpxyz,Surfacetmpele)
    end subroutine SurfaceBuild_

    subroutine Read_gmsh(FEmeshName,Surfacetmpnpts,Surfacetmpnelmts,Surfacetmpxyz,Surfacetmpele)
        implicit none
        character (LEN=40),intent(in):: FEmeshName
        character (LEN=40):: gmshName
        integer:: Surfacetmpnpts, Surfacetmpnelmts
        real(8),allocatable :: Surfacetmpxyz(:,:)
        integer,allocatable :: Surfacetmpele(:,:)
        integer :: fileiD = 111, num, i, temp_prop(4)
        i = index(FEmeshName, '.')
        gmshName = FEmeshName(:i) // 'msh'
        open(unit=fileiD, file = trim(adjustl(gmshName)) )! read *.msh file
            ! read nodes
            read(fileiD,*)
            read(fileiD,*)
            read(fileiD,*)
            read(fileiD,*)
            read(fileiD,*) num
            Surfacetmpnpts = num
            allocate(Surfacetmpxyz(3,Surfacetmpnpts))
            do i = 1,Surfacetmpnpts
                read(fileiD,*)num,Surfacetmpxyz(1,i),Surfacetmpxyz(2,i),Surfacetmpxyz(3,i)
            enddo
            ! read element
            read(fileiD,*)
            read(fileiD,*)
            read(fileiD,*) num
            Surfacetmpnelmts = num
            do i = 1,Surfacetmpnelmts
                read(fileiD,*)num,temp_prop(1:4)
                if((temp_prop(1)==2) .and. (temp_prop(2)==2) .and. (temp_prop(3)==0)) then
                    Surfacetmpnelmts = Surfacetmpnelmts-num+1
                    exit
                endif
            enddo
            backspace(fileiD)
            allocate(Surfacetmpele(3,Surfacetmpnelmts))
            do i = 1,Surfacetmpnelmts
                read(fileiD,*)num,temp_prop(1:4),Surfacetmpele(1,i),Surfacetmpele(2,i),Surfacetmpele(3,i)
            enddo
        close(fileiD)
    end subroutine Read_gmsh

    subroutine SurfacetoBeam_write(FEmeshName)
        implicit none
        character (LEN=40),intent(inout):: FEmeshName
        integer :: fileiD = 111, i, num
        real(8) :: Surfacetmpxyz(3,2)
        i = index(FEmeshName, '.')
        FEmeshName = FEmeshName(:i) // 'msh'
        open(unit=fileiD, file = trim(adjustl(FEmeshName)) )
            read(fileiD,*)
            read(fileiD,*)
            read(fileiD,*)
            read(fileiD,*)
            read(fileiD,*)
            do i = 1,2
                read(fileiD,*)num,Surfacetmpxyz(1,i),Surfacetmpxyz(2,i),Surfacetmpxyz(3,i)
            enddo
        close(fileiD)
        i = index(FEmeshName, '.')
        FEmeshName = FEmeshName(:i) // 'dat'
        open(unit=fileiD, file = trim(adjustl(FEmeshName)))! write *.dat file
            write(fileiD,'(A)') 'Frame3D : point number, element number, material number'
            write(fileiD,'(3I5)') 2, 1, 1
            write(fileiD,'(A)') 'POINT'
            write(fileiD,'(I5,8(1X,A20))') 2, 'X', 'Y', 'Z', 'Lspan', 'Rspan', 'dirX', 'dirY', 'dirZ'
            do i = 1, 2
                write(fileiD,'(I5,8(1X,F20.10))') i, &
                    Surfacetmpxyz(1,i), Surfacetmpxyz(2,i), Surfacetmpxyz(3,i), 1.0d0, 1.0d0, 0.0d0, 0.0d0, 1.0d0
            enddo
            write(fileiD,'(A)') 'ELEMENT'
            write(fileiD,'(I5,6A6)') 1, 'I', 'J', 'K', 'TYPE', 'MAT', 'Nspan'
            write(fileiD,'(I5,6I6)') 1, 1, 2, 2, 2, 1, 1
            write(fileiD,'(A)') 'CONSTRAINT'
            write(fileiD,'(I5,6A6)') 2, 'XTRA', 'YTRA', 'ZTRA', 'XROT', 'YROT', 'ZROT'
            write(fileiD,'(I5,6I6)') 1, 1, 1, 1, 1, 1, 1
            write(fileiD,'(I5,6I6)') 2, 0, 0, 0, 0, 0, 0
            write(fileiD,'(A)') 'MATERIAL'
            write(fileiD,'(I5,8A12)') 1, 'E', 'G', 'A', 'RHO', 'GAMMA', 'JT', 'IY', 'IZ'
            write(fileiD,'(A)') '    1   0.100D+01   0.100D+01   0.100D+01   0.100D+01   0.000D+00   0.100D+01   0.150D+01   0.500D+00'
            write(fileiD,'(A)') 'END'
        close(fileiD)
    end subroutine SurfacetoBeam_write

    subroutine Write_body_(this,iFish,time,idfile)
        implicit none
        class(VirtualBody), intent(inout) :: this
        integer,intent(in) :: iFish,idfile
        real(8),intent(in) :: time
        if (this%v_type .eq. 1) then
            call this%PlateWrite_body(iFish,idfile)
        elseif (this%v_type .eq. -1) then
            call this%SurfaceWrite_body(iFish,time,idfile)
        else
            write(*, *) "body type not implemented", this%v_type
        endif
    end subroutine Write_body_

    subroutine PlateWrite_body_(this,iFish,idfile)
        ! to do: generate a temporary mesh
        implicit none
        class(VirtualBody), intent(inout) :: this
        integer,intent(in) :: iFish,idfile
        integer :: i, nEL, nSta
        integer, parameter :: nameLen=10
        character(LEN=nameLen) :: idstr
        real(8) :: xc(3), xc1(3), xc2(3)
        real(8) :: Ls, Rs
        real(8) :: dir(3)
        nEL  = this%rbm%nEL
        nSta = nEL + 2
        ! write zone title
        write(idstr,'(I4.4)') iFish ! assume iFish < 10000
        write(idfile,'(A,A,A,I7,A,I7,A)') 'ZONE    T = "fish',trim(idstr), '" N = ', 2*nSta, ', E = ', nSta-1, ', DATAPACKING=POINT, ZONETYPE=FEQUADRILATERAL'
        ! ------------------------------------------------------------
        ! 1. First extrapolated section
        ! ------------------------------------------------------------
        if (nEL >= 2) then
            xc1 = 0.5d0*(this%rbm%m_elements(1)%x1(1:3) + this%rbm%m_elements(1)%x1(7:9))
            xc2 = 0.5d0*(this%rbm%m_elements(2)%x1(1:3) + this%rbm%m_elements(2)%x1(7:9))
            xc  = xc1 - 0.5d0*(xc2 - xc1)
            Ls  = 1.5d0*this%rbm%m_elements(1)%Lspan - 0.5d0*this%rbm%m_elements(2)%Lspan
            Rs  = 1.5d0*(this%rbm%m_elements(1)%spanlen - this%rbm%m_elements(1)%Lspan) - &
                  0.5d0*(this%rbm%m_elements(2)%spanlen - this%rbm%m_elements(2)%Lspan)
            dir = 1.5d0*(0.5d0 * (this%rbm%m_elements(1)%triad_n1(1:3,2) +  this%rbm%m_elements(1)%triad_n2(1:3,2))) - &
                  0.5d0*(0.5d0 * (this%rbm%m_elements(2)%triad_n1(1:3,2) +  this%rbm%m_elements(2)%triad_n2(1:3,2)))
        else
            xc  = this%rbm%m_elements(1)%x1(1:3)
            Ls  = this%rbm%m_elements(1)%Lspan
            Rs  = this%rbm%m_elements(1)%spanlen - this%rbm%m_elements(1)%Lspan
            dir = this%rbm%m_elements(1)%triad_n1(1:3,2)
        endif
        call write_section()
        ! ------------------------------------------------------------
        ! 2. Element-center sections
        ! ------------------------------------------------------------
        do i = 1, nEL
            xc  = 0.5d0*(this%rbm%m_elements(i)%x1(1:3) + this%rbm%m_elements(i)%x1(7:9))
            Ls  = this%rbm%m_elements(i)%Lspan
            Rs  = this%rbm%m_elements(i)%spanlen - this%rbm%m_elements(i)%Lspan
            dir = 0.5d0 * (this%rbm%m_elements(i)%triad_n1(1:3,2) + &
                           this%rbm%m_elements(i)%triad_n2(1:3,2))
            call write_section()
        enddo
        ! ------------------------------------------------------------
        ! 3. Last extrapolated section
        ! ------------------------------------------------------------
        if (nEL >= 2) then
            xc1 = 0.5d0*(this%rbm%m_elements(nEL)%x1(1:3) + this%rbm%m_elements(nEL)%x1(7:9))
            xc2 = 0.5d0*(this%rbm%m_elements(nEL-1)%x1(1:3) + this%rbm%m_elements(nEL-1)%x1(7:9))
            xc  = xc1 + 0.5d0*(xc1 - xc2)
            Ls  = 1.5d0*this%rbm%m_elements(nEL)%Lspan - 0.5d0*this%rbm%m_elements(nEL-1)%Lspan
            Rs  = 1.5d0*(this%rbm%m_elements(nEL)%spanlen - this%rbm%m_elements(nEL)%Lspan) - &
                  0.5d0*(this%rbm%m_elements(nEL-1)%spanlen - this%rbm%m_elements(nEL-1)%Lspan)
            dir = 1.5d0*(0.5d0 * (this%rbm%m_elements(nEL)%triad_n1(1:3,2)   +  this%rbm%m_elements(nEL)%triad_n2(1:3,2))) - &
                  0.5d0*(0.5d0 * (this%rbm%m_elements(nEL-1)%triad_n1(1:3,2) +  this%rbm%m_elements(nEL-1)%triad_n2(1:3,2)))
        else
            xc  = this%rbm%m_elements(1)%x1(7:9)
            Ls  = this%rbm%m_elements(1)%Lspan
            Rs  = this%rbm%m_elements(1)%spanlen - this%rbm%m_elements(1)%Lspan
            dir = this%rbm%m_elements(1)%triad_n2(1:3,2)
        endif
        call write_section()
        ! ------------------------------------------------------------
        ! 4. Connectivity
        ! ------------------------------------------------------------
        do i = 1, nSta-1
            write(idfile,'(4I8)') 2*i-1, 2*i, 2*(i+1), 2*(i+1)-1
        enddo
    
    contains
    
        subroutine write_section()
            implicit none
            real(8) :: d(3), nd
            d = dir
            nd = dsqrt(sum(d**2))
            if (nd > 1.0d-14) d = d / nd
            write(idfile,'(3E20.10)') (xc - Ls*d) / m_Lref
            write(idfile,'(3E20.10)') (xc + Rs*d) / m_Lref
        end subroutine write_section
    
    end subroutine PlateWrite_body_
    
    subroutine Write_force_(this,iFish,idfile)
        implicit none
        class(VirtualBody), intent(inout) :: this
        integer,intent(in) :: iFish, idfile
        integer :: i
        integer,parameter :: nameLen=10
        character(LEN=nameLen) :: idstr
        real(8) :: xyz(3), xyz0(3), rxyz(3)
        real(8) :: forceElem(3), momentElem(3), invLFref

        write(idstr,'(I4.4)') iFish ! assume iFish < 10000
        ! One zone for each fish at the current output time.
        write(idfile,'(A,A,A,I8,A)') 'ZONE    T = "fish', trim(idstr), '" I = ', this%v_nelmts, ', DATAPACKING=POINT'
        invLFref = 1.0d0 / (m_Lref*m_Fref)
    
        ! Moment reference point: current rigid-body reference point.
        xyz0 = this%rbm%pos(1:3,1)
    
        do i = 1, this%v_nelmts
            xyz = this%v_Exyz(1:3,i)
            rxyz = xyz - xyz0
    
            forceElem = this%v_Eforce(1:3,i)
    
            momentElem(1) = rxyz(2)*forceElem(3) - rxyz(3)*forceElem(2)
            momentElem(2) = rxyz(3)*forceElem(1) - rxyz(1)*forceElem(3)
            momentElem(3) = rxyz(1)*forceElem(2) - rxyz(2)*forceElem(1)
    
            write(idfile,'(9E20.10)') xyz/m_Lref, forceElem/m_Fref, momentElem*invLFref
        enddo
    
    end subroutine Write_force_

    subroutine Write_moment_(this, groupNum, XYZo, Lref, Fref)
        implicit none
        class(VirtualBody), intent(inout) :: this
        character(LEN=3), intent(in) :: groupNum
        real(8), intent(in) :: XYZo(3), Lref, Fref
        integer :: iEL
        integer, parameter :: idfile = 102
        real(8) :: xyz(3), xyz0(3), rxyz(3)
        real(8) :: forceElem(3), momentSum(3), invLFref
    
        momentSum = 0.0d0
        xyz0 = this%rbm%pos(1:3,1)
        invLFref = 1.0d0 / (Lref * Fref)
    
        do iEL = 1, this%v_nelmts
            xyz = this%v_Exyz(1:3,iEL)
            rxyz = xyz - xyz0
            forceElem = this%v_Eforce(1:3,iEL)
    
            momentSum(1) = momentSum(1) + rxyz(2)*forceElem(3) - rxyz(3)*forceElem(2)
            momentSum(2) = momentSum(2) + rxyz(3)*forceElem(1) - rxyz(1)*forceElem(3)
            momentSum(3) = momentSum(3) + rxyz(1)*forceElem(2) - rxyz(2)*forceElem(1)
        enddo
    
        open(idfile,file='./DatInfo/Group'//trim(groupNum)//'_moment.dat',position='append')
        write(idfile,'(6E20.10)') XYZo(1:3)/Lref, momentSum(1:3)*invLFref
        close(idfile)
    
    end subroutine Write_moment_
    
    subroutine SurfaceWrite_body_(this,iFish,time,idfile)
        ! to do: generate a temporary mesh
        implicit none
        class(VirtualBody), intent(inout) :: this
        integer,intent(in) :: iFish,idfile
        real(8):: time,tmpxyz(3)
        integer:: i, i1, i2, i3
        integer,parameter::nameLen=10
        character (LEN=nameLen):: idstr
        integer:: Surfacetmpnpts, Surfacetmpnelmts
        real(8),allocatable :: Surfacetmpxyz(:,:)
        integer,allocatable :: Surfacetmpele(:,:)
        write(idstr, '(I4.4)') iFish ! assume iFish < 10000
        if (time .lt. 1d-5) then
            call Read_gmsh(this%rbm%FEmeshName,Surfacetmpnpts,Surfacetmpnelmts,Surfacetmpxyz,Surfacetmpele)
            do  i=1,Surfacetmpnpts
                Surfacetmpxyz(1:3,i)=matmul(this%rbm%TTTnxt(1:3,1:3),Surfacetmpxyz(1:3,i))+this%rbm%XYZ(1:3)
            enddo
            write(idfile, '(A,A,A,I7,A,I7,A)') 'ZONE    T = "fish',trim(idstr), '" N=',Surfacetmpnpts,', E=',Surfacetmpnelmts,', DATAPACKING=POINT, ZONETYPE=FETRIANGLE'
            do i = 1,Surfacetmpnpts
                tmpxyz = Surfacetmpxyz(1:3,i)
                write(idfile,'(3E20.10)') tmpxyz/m_Lref
            enddo
            do  i=1,Surfacetmpnelmts
                i1 = Surfacetmpele(1,i)
                i2 = Surfacetmpele(2,i)
                i3 = Surfacetmpele(3,i)
                write(idfile,'(3I10)') i1, i2, i3
            enddo
            deallocate(Surfacetmpxyz,Surfacetmpele)
        else
            !write(idfile, '(A)') 'variables = "X" "Y" "Z" "TTTnxt(RotMat)"'
            write(idfile, '(A,A,A)') 'ZONE    T = "fish', trim(idstr), '" I=1, DATAPACKING=POINT'
            write(idfile, '(3E20.10)') this%rbm%XYZ(1:3) / m_Lref
            !write(idfile, '(10E20.10)') this%rbm%TTTnxt(1,1),this%rbm%TTTnxt(1,2),this%rbm%TTTnxt(1,3)
            !write(idfile, '(10E20.10)') this%rbm%TTTnxt(2,1),this%rbm%TTTnxt(2,2),this%rbm%TTTnxt(2,3)
            !write(idfile, '(10E20.10)') this%rbm%TTTnxt(3,1),this%rbm%TTTnxt(3,2),this%rbm%TTTnxt(3,3)
        endif
    end subroutine SurfaceWrite_body_

end module SolidBody
