module FreeStreamPreservationSolver_mod
   use mod_arrays
   use mod_nvtx
#ifndef NOACC
   use cudafor
#endif
   use elem_qua
   use elem_hex
   use jacobian_oper
   use quadrature_rules
   use mod_inicond_reader
   use mass_matrix
   use mod_geom
   use time_integ
   use mod_analysis
   use mod_numerical_params
   use mod_time_ops
   use mod_fluid_viscosity
   use mod_postpro
   use mod_aver
   use mod_mpi
   use mod_mpi_mesh
   use mod_hdf5
   use CFDSolverPeriodic_mod
   implicit none
   private

   type, public, extends(CFDSolverPeriodic) :: FreeStreamPreservationSolver

      real(rp) , public  ::  Ma, V0,L,T0,P0,mu,rho0
      logical , public :: transform_mesh

      ! main char variables
      character(512) :: mesh_h5_file_newpath,mesh_h5_file_newname, meshFile_h5_full_newname

   contains
      procedure, public :: initializeParameters  => FreeStreamPreservationSolver_initializeParameters
      procedure, public :: evalInitialConditions => FreeStreamPreservationSolver_evalInitialConditions
      procedure, public :: openMesh => FreeStreamPreservation_openMesh
   end type FreeStreamPreservationSolver
contains

   subroutine FreeStreamPreservationSolver_initializeParameters(this)
      use json_module
      implicit none
      class(FreeStreamPreservationSolver), intent(inout) :: this
      real(rp) :: mul, mur
      logical :: found, found_aux = .false.
      type(json_file) :: json
      character(len=:) , allocatable :: value

      call json%initialize()
      call json%load_file(json_filename)

      ! get(label,target,is found?, default value)

      call json%get("mesh_h5_file_path",value, found,""); call this%checkFound(found,found_aux)
      write(this%mesh_h5_file_path,*) value
      call json%get("mesh_h5_file_name",value, found,"cube"); call this%checkFound(found,found_aux)
      write(this%mesh_h5_file_name,*) value
      call json%get("results_h5_file_path",value, found,""); call this%checkFound(found,found_aux)
      write(this%results_h5_file_path,*) value
      call json%get("results_h5_file_name",value, found,"results"); call this%checkFound(found,found_aux)
      write(this%results_h5_file_name,*) value

      call json%get("save_logFile_first",this%save_logFile_first, found,1); call this%checkFound(found,found_aux)
      call json%get("save_logFile_step",this%save_logFile_step, found,10); call this%checkFound(found,found_aux)

      call json%get("save_resultsFile_first",this%save_resultsFile_first,found,1); call this%checkFound(found,found_aux)
      call json%get("save_resultsFile_step" ,this%save_resultsFile_step,found,1000); call this%checkFound(found,found_aux)

      call json%get("save_restartFile_first",this%save_restartFile_first,found,1); call this%checkFound(found,found_aux)
      call json%get("save_restartFile_step" ,this%save_restartFile_step,found,1000); call this%checkFound(found,found_aux)

      call json%get("loadRestartFile" ,this%loadRestartFile, found,.false.); call this%checkFound(found,found_aux)
      call json%get("restartFile_to_load" ,this%restartFile_to_load, found,1); call this%checkFound(found,found_aux)
      call json%get("continue_oldLogs" ,this%continue_oldLogs, found,.false.); call this%checkFound(found,found_aux)
      call json%get("saveAvgFile" ,this%saveAvgFile, found,.false.); call this%checkFound(found,found_aux)
      call json%get("loadAvgFile" ,this%loadAvgFile, found,.false.); call this%checkFound(found,found_aux)

      call json%get("saveSurfaceResults",this%saveSurfaceResults, found,.false.); call this%checkFound(found,found_aux)

      call json%get("saveInitialField",this%saveInitialField, found,.true.); call this%checkFound(found,found_aux)

      call json%get("doGlobalAnalysis",this%doGlobalAnalysis, found,.true.); call this%checkFound(found,found_aux)
      call json%get("doTimerAnalysis",this%doTimerAnalysis, found,.false.)

      call json%get("final_istep",this%final_istep, found,500001); call this%checkFound(found,found_aux)
      call json%get("maxPhysTime",this%maxPhysTime, found,20.0_rp); call this%checkFound(found,found_aux)

      call json%get("flag_fsp_jacobian",flag_fsp_jacobian, found,.true.); call this%checkFound(found,found_aux)

      call json%get("cfl_conv",this%cfl_conv, found,0.95_rp); call this%checkFound(found,found_aux)
      call json%get("cfl_diff",this%cfl_diff, found,0.95_rp); call this%checkFound(found,found_aux)

      call json%get("flag_implicit",flag_implicit, found,0); call this%checkFound(found,found_aux)
      call json%get("flag_imex_stages",flag_imex_stages, found,4); call this%checkFound(found,found_aux)

      call json%get("maxIter",maxIter, found,200); call this%checkFound(found,found_aux)
      call json%get("tol",tol, found, 0.001d0); call this%checkFound(found,found_aux)

      call json%get("M",this%Ma, found,1.25_rp); call this%checkFound(found,found_aux)
      call json%get("L",this%L, found,1.0_rp); call this%checkFound(found,found_aux)
      call json%get("v0",this%V0, found,1.0_rp); call this%checkFound(found,found_aux)
      call json%get("Prt",this%Prt, found,0.71_rp); call this%checkFound(found,found_aux)
      call json%get("T0",this%T0, found,1.0_rp); call this%checkFound(found,found_aux)
      call json%get("mu",this%mu, found,0.0_rp); call this%checkFound(found,found_aux)
      call json%get("gamma_gas",this%gamma_gas, found,1.4_rp); call this%checkFound(found,found_aux)

      call json%get("flag_rk_ls",flag_rk_ls, found,.true.); 
      call json%get("flag_rk_ls_stages",flag_rk_ls_stages, found,5); 

      call json%get("flag_lps_stab",flag_lps_stab, found,.true.); call this%checkFound(found,found_aux)
      
      call json%get("flag_use_ducros",flag_use_ducros, found,.false.); call this%checkFound(found,found_aux)
      call json%get("ducros_min_val",ducros_min_val, found,0.1_rp); call this%checkFound(found,found_aux)

      call json%get("transform_mesh",this%transform_mesh, found,.false.); 
      
      ! If the mesh is going to be transformed, we save it with a new name (default is overwriting):
      call json%get("mesh_h5_file_newpath",value, found,trim(this%mesh_h5_file_path)); call this%checkFound(found,found_aux)
      write(this%mesh_h5_file_newpath,*) value
      call json%get("mesh_h5_file_newname",value, found,trim(this%mesh_h5_file_name)); call this%checkFound(found,found_aux)
      write(this%mesh_h5_file_newname,*) value


      !Witness points parameters
      call json%get("have_witness",this%have_witness, found,.false.)
      if(this%have_witness .eqv. .true.) then
         call json%get("witness_inp_file_name",value, found,"witness.txt"); call this%checkFound(found,found_aux)
         write(this%witness_inp_file_name,*) value
         call json%get("witness_h5_file_name",value, found,"resultwit.h5"); call this%checkFound(found,found_aux)
         write(this%witness_h5_file_name,*) value

         call json%get("leapwit",this%leapwit, found,1); call this%checkFound(found,found_aux)
         call json%get("nwit",this%nwit, found,17986); call this%checkFound(found,found_aux)
         call json%get("wit_save_u_i",this%wit_save_u_i, found,.true.); call this%checkFound(found,found_aux)
         call json%get("wit_save_pr",this%wit_save_pr, found,.true.); call this%checkFound(found,found_aux)
         call json%get("wit_save_rho",this%wit_save_rho, found,.true.); call this%checkFound(found,found_aux)
         call json%get("continue_witness",this%continue_witness, found,.false.); call this%checkFound(found,found_aux)
      end if  

      flag_high_mach = .true.
      flag_real_diff = 0
      ce_comp = 0.0_rp

      ! fixed by the type of base class parameters
      this%Rgas = this%V0*this%V0/(this%gamma_gas*this%T0*this%Ma*this%Ma)
      this%Cp = this%gamma_gas*this%Rgas/(this%gamma_gas-1.0_rp)
      this%rho0 = (1.0_rp/(this%gamma_gas*this%Ma*this%Ma))/(this%Rgas*this%T0)

      mul    = this%mu !(this%rho0*this%V0*this%L)/this%Re
      this%P0 = 1.0_rp/(this%Ma*this%Ma*this%gamma_gas)
      mur = 0.000001458_rp*(this%T0**1.50_rp)/(this%T0+110.40_rp)
      flag_mu_factor = 0.0_rp*mul/mur

      nscbc_p_inf = this%P0
      nscbc_rho_inf = this%rho0
      nscbc_Rgas_inf = this%Rgas
      nscbc_gamma_inf = this%gamma_gas

      call this%readJSONEntropyTypes()


      call json%destroy()

      if(found_aux .and.mpi_rank .eq. 0) write(111,*) 'WARNING! JSON file missing a parameter, overwrtting with the default value'

   end subroutine FreeStreamPreservationSolver_initializeParameters

   subroutine FreeStreamPreservationSolver_evalInitialConditions(this)
      class(FreeStreamPreservationSolver), intent(inout) :: this
      real(4) :: x,y,z
      integer(4) :: iNodeL

      if(mpi_rank.eq.0) write(*,*) "--| FSP - Setting Initial Conditions..."

      call nvtxStartRange("FreeStreamPreservation Init")
      !$acc parallel loop
      do iNodeL=1,numNodesRankPar
         x = coordPar(iNodeL,1)
         y = coordPar(iNodeL,2)
         z = coordPar(iNodeL,3)

         u(iNodeL,1,2) = 1.0 * this%V0
         u(iNodeL,2,2) = 1.2 * this%V0
         u(iNodeL,3,2) = 0.7 * this%V0

         pr(iNodeL,2)  = this%P0
         rho(iNodeL,2) = pr(iNodeL,2)/this%Rgas/this%T0
      end do
      !$acc end parallel loop

      !$acc parallel loop
      do iNodeL = 1,numNodesRankPar
         e_int(iNodeL,2) = pr(iNodeL,2)/(rho(iNodeL,2)*(this%gamma_gas-1.0_rp))
         Tem(iNodeL,2) = pr(iNodeL,2)/(rho(iNodeL,2)*this%Rgas)
         E(iNodeL,2) = rho(iNodeL,2)*(0.5_rp*dot_product(u(iNodeL,:,2),u(iNodeL,:,2))+e_int(iNodeL,2))
         q(iNodeL,1:ndime,2) = rho(iNodeL,2)*u(iNodeL,1:ndime,2)
         csound(iNodeL) = sqrt(this%gamma_gas*pr(iNodeL,2)/rho(iNodeL,2))
         machno(iNodeL) = dot_product(u(iNodeL,:,2),u(iNodeL,:,2))/csound(iNodeL)
         eta(iNodeL,2) = (rho(iNodeL,2)/(this%gamma_gas-1.0_rp))*log(pr(iNodeL,2)/(rho(iNodeL,2)**this%gamma_gas))
         !eta(iNodeL,2) =   dot_product(u(iNodeL,:,2),u(iNodeL,:,2))/(csound(iNodeL)**2)
         !eta(iNodeL,2) = machno(iNodeL)

         q(iNodeL,1:ndime,3) = q(iNodeL,1:ndime,2)
         rho(iNodeL,3) = rho(iNodeL,2)
         E(iNodeL,3) =  E(iNodeL,2)
         eta(iNodeL,3) =  eta(iNodeL,2)
      end do
      !$acc end parallel loop


      !$acc kernels
      mu_e(:,:) = 0.0_rp ! Element syabilization viscosity
      mu_sgs(:,:) = 0.0_rp
      kres(:) = 0.0_rp
      etot(:) = 0.0_rp
      ax1(:) = 0.0_rp
      ax2(:) = 0.0_rp
      ax3(:) = 0.0_rp
      au(:,:) = 0.0_rp
      !$acc end kernels
      call nvtxEndRange

      !$acc parallel loop
      do iNodeL = 1,numNodesRankPar
         mu_factor(iNodeL) = flag_mu_factor
      end do
      !$acc end parallel loop
   end subroutine FreeStreamPreservationSolver_evalInitialConditions

   subroutine FreeStreamPreservation_openMesh(this)
      class(FreeStreamPreservationSolver), intent(inout) :: this
      integer(4)::ipoin
      real(rp)  ::xi,eta,zeta
      integer(hid_t) :: file_id

      if(mpi_rank.eq.0) write(*,*) "--| FSP - Opening Mesh normally..."
      ! First construct the mesh normally
      call this%CFDSolverPeriodic%openMesh()

      if(this%transform_mesh .eqv. .true.) then

         ! Now deform the mesh to make it curvilinear!
         ! (apply coordinate transformation to the node coordinates coordPar)
         
         if(mpi_rank.eq.0) write(*,*) "--| FSP - Evaluating new mesh..."
         
         !$acc parallel loop
         do ipoin=1, numNodesRankPar
                  ! Transform the TGV mesh [0, 2pi]^3 into a heavily warped mesh in [0,3]^3
                  ! See https://arxiv.org/abs/2012.12040
                  !  ipoin = ipoin+1
                  xi = coordPar(ipoin,1) * 1.5_rp / v_pi
                  eta = coordPar(ipoin,2) * 1.5_rp / v_pi
                  zeta = coordPar(ipoin,3) * 1.5_rp / v_pi

                  coordPar(ipoin,2) = eta + &
                                       (3.0_rp / 8.0_rp) * (cos(1.5_rp * v_pi * (2.0_rp * xi - 3.0_rp) / 3.0_rp) * &
                                       cos(0.5_rp * v_pi * (2.0_rp * eta - 3.0_rp) / 3.0_rp) * &
                                       cos(0.5_rp * v_pi * (2.0_rp * zeta - 3.0_rp) / 3.0_rp))

                  coordPar(ipoin,1) = xi + &
                                       (3.0_rp / 8.0_rp) * (cos(0.5_rp * v_pi * (2.0_rp * xi - 3.0_rp) / 3.0_rp) * &
                                       cos(2.0_rp * v_pi * (2.0_rp * coordPar(ipoin,2) - 3.0_rp) / 3.0_rp) * &
                                       cos(0.5_rp * v_pi * (2.0_rp * zeta - 3.0_rp) / 3.0_rp))

                  coordPar(ipoin,3) = zeta + &
                                       (3.0_rp / 8.0_rp) * (cos(0.5_rp * v_pi * (2.0_rp * coordPar(ipoin,1) - 3.0_rp) / 3.0_rp) * &
                                       cos(v_pi * (2.0_rp * coordPar(ipoin,2) - 3.0_rp) / 3.0_rp) * &
                                       cos(0.5_rp * v_pi * (2.0_rp * zeta - 3.0_rp) / 3.0_rp))
         end do
         !$acc end parallel loop
         
         ! After modifying the mesh, save it with the new name and update meshFile_h5_full_name
         if(mpi_rank.eq.0) write(*,*) "--| FSP - Saving Mesh ..."

         ! Get new full file name
         call set_hdf5_meshFile_name(this%mesh_h5_file_newpath,this%mesh_h5_file_newname,mpi_size,this%meshFile_h5_full_newname)
         ! Copy existing mesh file to a file with new name
         if (mpi_rank .eq. 0) then
            call system("cp "//trim(this%meshFile_h5_full_name)//" "//trim(this%meshFile_h5_full_newname))
         end if

         call save_coordinates_hdf5(this%meshFile_h5_full_newname,.false.)
         this%meshFile_h5_full_name = this%meshFile_h5_full_newname

      end if
   end subroutine FreeStreamPreservation_openMesh

end module FreeStreamPreservationSolver_mod
