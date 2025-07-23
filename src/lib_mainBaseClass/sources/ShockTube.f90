module ShockTube_mod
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
   use CFDSolverPeriodicWithBoundaries_mod
   implicit none
   private

   type, public, extends(CFDSolverPeriodicWithBoundaries) :: ShockTube

      real(rp) , public  ::  rho1,rho2,p1,p2

   contains
      procedure, public :: initializeParameters  => ShockTube_initializeParameters
      procedure, public :: evalInitialConditions => ShockTube_evalInitialConditions
      procedure, public :: initialBuffer => ShockTube_initialBuffer
      procedure, public :: fillBCTypes   =>ShockTube_fill_BC_Types
   end type ShockTube
contains

   subroutine ShockTube_initialBuffer(this)
      class(ShockTube), intent(inout) :: this
      integer(4) :: iNodeL, bcode
      real(rp) :: x,y,z

      !$acc parallel loop
      do iNodeL = 1,numNodesRankPar
         u_buffer(iNodeL,1) = 0.0_rp
         u_buffer(iNodeL,2) = 0.0_rp
         u_buffer(iNodeL,3) = 0.0_rp

         x = coordPar(iNodeL,1)
         y = coordPar(iNodeL,2)
         z = coordPar(iNodeL,3)

         if(x .lt. 0.5_rp) then         
            E_buffer(iNodeL)  = this%p1/(nscbc_gamma_inf-1.0_rp)
            rho_buffer(iNodeL) = this%rho1
         else
            E_buffer(iNodeL)  = this%p2/(nscbc_gamma_inf-1.0_rp)
            rho_buffer(iNodeL) = this%rho2
         end if
      end do
      !$acc end parallel loop

   end subroutine ShockTube_initialBuffer

   
   subroutine ShockTube_fill_BC_Types(this)
      class(ShockTube), intent(inout) :: this

      call this%readJSONBCTypes()

   end subroutine ShockTube_fill_BC_Types

   subroutine ShockTube_initializeParameters(this)
      use json_module
      implicit none
      class(ShockTube), intent(inout) :: this
      real(rp) :: mul, mur
      logical :: found, found_aux = .false.
      type(json_file) :: json
      character(len=:) , allocatable :: value
      integer:: shock_type=1 ! 1: standard shock, 2: strong shock, 3: 123 problem, 4: blast waves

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

      call json%get("cfl_conv",this%cfl_conv, found,0.95_rp); call this%checkFound(found,found_aux)
      call json%get("cfl_diff",this%cfl_diff, found,0.95_rp); call this%checkFound(found,found_aux)

      call json%get("flag_fsp_jacobian",flag_fsp_jacobian, found,.true.); call this%checkFound(found,found_aux)

      call json%get("flag_implicit",flag_implicit, found,0); call this%checkFound(found,found_aux)
      call json%get("flag_imex_stages",flag_imex_stages, found,4); call this%checkFound(found,found_aux)

      call json%get("maxIter",maxIter, found,200); call this%checkFound(found,found_aux)
      call json%get("tol",tol, found, 0.001d0); call this%checkFound(found,found_aux)

      if (shock_type == 1) then         
        call json%get("p1",this%p1, found,1.0_rp); call this%checkFound(found,found_aux)
        call json%get("p2",this%p2, found,0.1_rp); call this%checkFound(found,found_aux)
        call json%get("rho1",this%rho1, found,1.0_rp); call this%checkFound(found,found_aux)
        call json%get("rho2",this%rho2, found,0.125_rp); call this%checkFound(found,found_aux)
      else  if (shock_type == 2) then ! strong shock 
        call json%get("p1",this%p1, found,1000.0_rp); call this%checkFound(found,found_aux)
        call json%get("p2",this%p2, found,0.01_rp); call this%checkFound(found,found_aux)
        call json%get("rho1",this%rho1, found,1.0_rp); call this%checkFound(found,found_aux)
        call json%get("rho2",this%rho2, found,1.0_rp); call this%checkFound(found,found_aux)
      else  if (shock_type == 3) then ! 123 problem  shock I NEED HERE VELOCITIES u1 = -2, u2 = 2
        call json%get("p1",this%p1, found,0.4_rp); call this%checkFound(found,found_aux)
        call json%get("p2",this%p2, found,0.4_rp); call this%checkFound(found,found_aux)
        call json%get("rho1",this%rho1, found,1.0_rp); call this%checkFound(found,found_aux)
        call json%get("rho2",this%rho2, found,1.0_rp); call this%checkFound(found,found_aux)
      else  if (shock_type == 4) then ! severe shocknitial conditions at 0.8 , not 0.5  I NEED VELOCITIES u1=19.5975, u2 = −6.19633 
        call json%get("p1",this%p1, found,460.894_rp); call this%checkFound(found,found_aux)
        call json%get("p2",this%p2, found,46.0950_rp); call this%checkFound(found,found_aux)
        call json%get("rho1",this%rho1, found,5.99924_rp); call this%checkFound(found,found_aux)
        call json%get("rho2",this%rho2, found,5.992420_rp); call this%checkFound(found,found_aux)


      endif        

      call json%get("flag_rk_ls",flag_rk_ls, found,.true.); 
      call json%get("flag_rk_ls_stages",flag_rk_ls_stages, found,5); 
      call json%get("flag_rk_ls_n",flag_rk_ls_n, found, 1);

      call json%get("flag_lps_stab",flag_lps_stab, found,.true.); call this%checkFound(found,found_aux)
      call json%get("entropy_damping_factor",entropy_damping_factor, found,0.2_rp); call this%checkFound(found,found_aux)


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
      this%gamma_gas = 1.4_rp
      this%Rgas =   287.0_rp
      this%Cp = 1004.0_rp
      this%Prt = 0.71_rp

      flag_mu_factor = 0.0_rp

      nscbc_p_inf = this%p2
      nscbc_rho_inf = this%rho2
      nscbc_Rgas_inf = this%Rgas
      nscbc_gamma_inf = this%gamma_gas

      call this%readJSONEntropyTypes()
      call this%readJSONBuffer()


      call json%destroy()

      if(found_aux .and.mpi_rank .eq. 0) write(111,*) 'WARNING! JSON file missing a parameter, overwrtting with the default value'

   end subroutine ShockTube_initializeParameters

   subroutine ShockTube_evalInitialConditions(this)
      class(ShockTube), intent(inout) :: this
      real(4) :: x,y,z
      integer(4) :: iNodeL
      
      if(mpi_rank.eq.0) write(*,*) "--| shock tube - Setting Initial Conditions..."

      call nvtxStartRange("shock tube Init")
      !$acc parallel loop
      do iNodeL=1,numNodesRankPar
         x = coordPar(iNodeL,1)
         y = coordPar(iNodeL,2)
         z = coordPar(iNodeL,3)

         u(iNodeL,1,2) = 0.0_rp
         u(iNodeL,2,2) = 0.0_rp
         u(iNodeL,3,2) = 0.0_rp

         if(x .lt. 0.5_rp) then         
            pr(iNodeL,2)  = this%p1
            rho(iNodeL,2) = this%rho1
         else
            pr(iNodeL,2)  = this%p2
            rho(iNodeL,2) = this%rho2
         end if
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
   end subroutine ShockTube_evalInitialConditions

end module ShockTube_mod
