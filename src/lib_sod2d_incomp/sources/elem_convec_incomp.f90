module elem_convec_incomp

   use mod_nvtx
   use mod_numerical_params
   
   use mod_maths
   use mod_mpi
   use mod_mpi_mesh
   use mod_hdf5
   use mod_comms

      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      ! Computes convective term for Euler/NS equation system, as well             !
      ! as for any generic scalar transport that might occur. Based                !
      ! on Ljunkvist matrix-free implementation (assembles only rhs vector).       !
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      contains
         subroutine full_convec_ijk_incomp_old(nelem,npoin,connec,Ngp,He,gpvol,dlxigp_ip,invAtoIJK,gmshAtoI,gmshAtoJ,gmshAtoK,u,q,rho,Rmom)

            implicit none

            integer(4), intent(in)  :: nelem, npoin
            integer(4), intent(in)  :: connec(nelem,nnode)
            real(rp),    intent(in)  :: Ngp(ngaus,nnode)
            real(rp),    intent(in)  :: He(ndime,ndime,ngaus,nelem),dlxigp_ip(ngaus,ndime,porder+1)
            real(rp),    intent(in)  :: gpvol(1,ngaus,nelem)
            integer(4), intent(in)   :: invAtoIJK(porder+1,porder+1,porder+1),gmshAtoI(nnode), gmshAtoJ(nnode), gmshAtoK(nnode)
            real(rp),    intent(in)  :: q(npoin,ndime), u(npoin,ndime), rho(npoin)
            real(rp),    intent(inout) :: Rmom(npoin,ndime)
            integer(4)              :: ielem, igaus, idime, jdime, inode, isoI, isoJ, isoK,kdime,ii
            integer(4)              :: ipoin(nnode)
            real(rp)                 :: Re_mom(nnode,ndime)
            real(rp)                 :: gradIsoRho(ndime), gradIsoF(ndime,ndime,ndime), gradIsoQ(ndime,ndime)
            real(rp)                 :: gradRho(ndime),gradQ(ndime,ndime),divF(ndime),divU
            real(rp)                 :: ul(nnode,ndime), ql(nnode,ndime), rhol(nnode)
            real(rp), dimension(porder+1) :: dlxi_ip, dleta_ip, dlzeta_ip

            call nvtxStartRange("Full convection")
            !$acc kernels
            Rmom(:,:) = 0.0_rp
            !$acc end kernels

            !$acc parallel loop gang private(ipoin,Re_mom,ul,ql,rhol)
            do ielem = 1,nelem
               !$acc loop vector
               do inode = 1,nnode
                  ipoin(inode) = connec(ielem,inode)
                  !$acc loop seq
                  do idime = 1,ndime
                     ul(inode,idime)      = u(ipoin(inode),idime)
                     ql(inode,idime)      = q(ipoin(inode),idime)
                  end do
               end do
               !$acc loop vector private(dlxi_ip,dleta_ip,dlzeta_ip, gradIsoRho, gradIsoF, gradIsoQ,gradRho,gradQ,divF,divU)
               do igaus = 1,ngaus
                  !$acc loop seq
                  do ii=1,porder+1
                     dlxi_ip(ii) = dlxigp_ip(igaus,1,ii)
                     dleta_ip(ii) = dlxigp_ip(igaus,2,ii)
                     dlzeta_ip(ii) = dlxigp_ip(igaus,3,ii)
                  end do
                  isoI = gmshAtoI(igaus) 
                  isoJ = gmshAtoJ(igaus) 
                  isoK = gmshAtoK(igaus) 

                  gradIsoF(:,:,:) = 0.0_rp
                  gradIsoQ(:,:) = 0.0_rp
                  !$acc loop seq
                  do ii=1,porder+1
                     
                     !$acc loop seq
                     do idime=1,ndime
                        gradIsoQ(idime,1) = gradIsoQ(idime,1) + dlxi_ip(ii)*ql(invAtoIJK(ii,isoJ,isoK),idime)
                        gradIsoQ(idime,2) = gradIsoQ(idime,2) + dleta_ip(ii)*ql(invAtoIJK(isoI,ii,isoK),idime)
                        gradIsoQ(idime,3) = gradIsoQ(idime,3) + dlzeta_ip(ii)*ql(invAtoIJK(isoI,isoJ,ii),idime)
                        !$acc loop seq
                        do jdime=1, ndime
                            gradIsoF(idime,jdime,1) = gradIsoF(idime,jdime,1) + dlxi_ip(ii)*ql(invAtoIJK(ii,isoJ,isoK),idime)*ul(invAtoIJK(ii,isoJ,isoK),jdime)
                            gradIsoF(idime,jdime,2) = gradIsoF(idime,jdime,2) + dleta_ip(ii)*ql(invAtoIJK(isoI,ii,isoK),idime)*ul(invAtoIJK(isoI,ii,isoK),jdime)
                            gradIsoF(idime,jdime,3) = gradIsoF(idime,jdime,3) + dlzeta_ip(ii)*ql(invAtoIJK(isoI,isoJ,ii),idime)*ul(invAtoIJK(isoI,isoJ,ii),jdime)
                        end do
                     end do
                  end do

                  gradQ(:,:) = 0.0_rp
                  divF(:) = 0.0_rp
                  !$acc loop seq
                  do idime=1, ndime
                     !$acc loop seq
                     do jdime=1, ndime
                         !$acc loop seq
                         do kdime=1,ndime
                            gradQ(idime,jdime) = gradQ(idime,jdime) + He(jdime,kdime,igaus,ielem) * gradIsoQ(idime,kdime)
                            divF(idime) = divF(idime) + He(jdime,kdime,igaus,ielem)*gradIsoF(idime,jdime,kdime)
                         end do
                     end do
                  end do
                  divU = gradQ(1,1) + gradQ(2,2) + gradQ(3,3)
                  !$acc loop seq
                  do idime=1, ndime
                     Re_mom(igaus,idime) = 0.5_rp*(divF(idime)+ul(igaus,idime)*divU)                     
                     !$acc loop seq
                     do jdime=1, ndime
                        Re_mom(igaus,idime) = Re_mom(igaus,idime) + 0.5_rp*(ul(igaus,jdime)*gradQ(idime,jdime))
                     end do
                     Re_mom(igaus,idime) = gpvol(1,igaus,ielem)*Re_mom(igaus,idime)
                  end do
               end do
               !
               ! Final assembly
               !
               !$acc loop vector collapse(2)
               do idime = 1,ndime
                  do inode = 1,nnode
                     !$acc atomic update
                     Rmom(ipoin(inode),idime) = Rmom(ipoin(inode),idime)+Re_mom(inode,idime)
                     !$acc end atomic
                  end do
               end do
            end do
            !$acc end parallel loop
            call nvtxEndRange

         end subroutine full_convec_ijk_incomp_old     

         subroutine full_convec_ijk_incomp(nelem,npoin,connec,Ngp,He,HeJ,gpvol,dlxigp_ip,wgp,invAtoIJK,gmshAtoI,gmshAtoJ,gmshAtoK,u,q,rho,Rmom)

            implicit none

            integer(4), intent(in)  :: nelem, npoin
            integer(4), intent(in)  :: connec(nelem,nnode)
            real(rp),    intent(in)  :: Ngp(ngaus,nnode)
            real(rp),    intent(in)  :: He(ndime,ndime,ngaus,nelem),HeJ(ndime,ndime,ngaus,nelem),dlxigp_ip(ngaus,ndime,porder+1)
            real(rp),    intent(in)  :: gpvol(1,ngaus,nelem)
            real(rp),    intent(in)  :: wgp(ngaus)! Quadrature weight
            integer(4), intent(in)   :: invAtoIJK(porder+1,porder+1,porder+1),gmshAtoI(nnode), gmshAtoJ(nnode), gmshAtoK(nnode)
            real(rp),    intent(in)  :: q(npoin,ndime), u(npoin,ndime), rho(npoin)
            real(rp),    intent(inout) :: Rmom(npoin,ndime)
            integer(4)              :: ielem, igaus, idime, jdime, inode, isoI, isoJ, isoK,kdime,ii
            integer(4)              :: ipoin(nnode),vecLen
            real(rp)                 :: Re_mom(nnode,ndime)
            real(rp)                 :: gradIsoRho(ndime), gradIsoF(ndime,ndime,ndime), gradIsoQ(ndime,ndime)
            real(rp)                 :: gradRho(ndime),gradQ(ndime,ndime),divF(ndime),divU
            real(rp)                 :: ul(nnode,ndime), ql(nnode,ndime), rhol(nnode)
            real(rp), dimension(porder+1) :: dlxi_ip, dleta_ip, dlzeta_ip
            real(rp) :: volume_flux_ii(3),volume_flux_jj(3),volume_flux_kk(3)
            integer(4) :: iigaus,jjgaus,kkgaus
            real(rp) :: metrics(3)

            call nvtxStartRange("Full convection")
            !$acc kernels
            Rmom(:,:) = 0.0_rp
            !$acc end kernels

            vecLen = 32
            do while( vecLen < nnode )
                vecLen = vecLen * 2
                if ( vecLen == 512) then
                  exit
               end if
            end do

            !$acc parallel loop gang private(ipoin,Re_mom,ul,rhol) vector_length(vecLen)
            do ielem = 1,nelem
               !$acc loop vector
               do inode = 1,nnode
                  ipoin(inode) = connec(ielem,inode)
                  rhol(inode) = rho(ipoin(inode))
                  !$acc loop seq
                  do idime = 1,ndime
                     ul(inode,idime) = u(ipoin(inode),idime)
                     Re_mom(inode,idime) = 0.0_rp
                  end do
               end do
               !$acc loop vector private(dlxi_ip,dleta_ip,dlzeta_ip,volume_flux_ii,volume_flux_jj,volume_flux_kk,metrics)
               do igaus = 1,ngaus
                  !$acc loop seq
                  do ii=1,porder+1
                     dlxi_ip(ii) = dlxigp_ip(igaus,1,ii)
                     dleta_ip(ii) = dlxigp_ip(igaus,2,ii)
                     dlzeta_ip(ii) = dlxigp_ip(igaus,3,ii)
                  end do
                  isoI = gmshAtoI(igaus) 
                  isoJ = gmshAtoJ(igaus) 
                  isoK = gmshAtoK(igaus) 

                  !$acc loop seq
                  do ii= 1, porder + 1
                     iigaus = invAtoIJK(ii, isoJ, isoK)
                     jjgaus = invAtoIJK(isoI, ii, isoK)
                     kkgaus = invAtoIJK(isoI, isoJ, ii)
                     ! Call two-point flux function
                     ! (flux_conv_numerical is defined at compilation -Set in CMAKE as definition)
                     call flux_conv_numerical_incomp(volume_flux_ii, &
                                              rhol(igaus), ul(igaus,:), & ! "Left" state
                                              rhol(iigaus), ul(iigaus, :), & ! "Right" state
                                              HeJ(:, 1, igaus, ielem), HeJ(:, 1, iigaus, ielem) ,metrics) ! Metric terms left and right
                     
                     call flux_conv_numerical_incomp(volume_flux_jj, &
                                              rhol(igaus), ul(igaus, :), & ! "Left" state
                                              rhol(jjgaus), ul(jjgaus, :), & ! "Right" state
                                              HeJ(:, 2, igaus, ielem), HeJ(:, 2, jjgaus, ielem) ,metrics) ! Metric terms left and right
                     
                     call flux_conv_numerical_incomp(volume_flux_kk, &
                                              rhol(igaus), ul(igaus, :), & ! "Left" state
                                              rhol(kkgaus), ul(kkgaus, :), & ! "Right" state
                                              HeJ(:, 3, igaus, ielem), HeJ(:, 3, kkgaus, ielem) ,metrics) ! Metric terms left and right

                     ! Add contribution to igaus
                     !$acc loop seq
                     do idime=1, ndime
                        Re_mom(igaus,idime) = Re_mom(igaus,idime) + 2.0_rp*(dlxi_ip(ii)*volume_flux_ii(idime)+dleta_ip(ii)*volume_flux_jj(idime)+dlzeta_ip(ii)*volume_flux_kk(idime))
                     end do
                  end do ! ii= isoI + 1, porder + 1
               end do

               !
               ! Final assembly
               !
               !$acc loop vector collapse(2)
               do idime = 1,ndime
                  do inode = 1,nnode
                     !$acc atomic update
                     Rmom(ipoin(inode),idime) = Rmom(ipoin(inode),idime)+wgp(inode)*Re_mom(inode,idime)
                     !$acc end atomic
                  end do
               end do
            end do
            !$acc end parallel loop
            call nvtxEndRange

         end subroutine full_convec_ijk_incomp     

         !Verstappen skw symetric
         pure subroutine flux_conv_numerical_incomp(f, rho_ll, u_ll, rho_rr, u_rr, metrics_ll, metrics_rr,metrics)
         !$acc routine seq
            implicit none
            !-arguments-------------
            real(rp), intent(out) :: f(3)
            real(rp), intent(in)  :: rho_ll ! Density on the "left"
            real(rp), intent(in)  :: u_ll(3) ! Velocities on the "left"
            real(rp), intent(in)  :: rho_rr ! Density on the "right"
            real(rp), intent(in)  :: u_rr(3) ! Velocities on the "right"
            real(rp), intent(in)  :: metrics_ll(3), metrics_rr(3) ! Metric terms left and right
            real(rp), intent(inout)  :: metrics(3) ! Metric terms
            !--- local variables ---
            real(rp) :: rho_avg, v1_avg, v2_avg, v3_avg, v_dot_n_avg, f_adv
            !-----------------------
            
            ! Compute "normal direction" with "metrics dealiasing"
            ! Note that metrics dealiasing is standard in DG and it improves robustness. It is equivalent to the split form
            ! in Cartesian meshes (He(:, j, igaus, ielem) === He(:, j, iigaus, ielem) aling lines in j direction!) but might differ in curvilinear meshes
            metrics = 0.5_rp * (metrics_ll + metrics_rr)

            ! Average each factor of products in flux
            rho_avg = 0.5_rp * (rho_ll + rho_rr)
            v1_avg = 0.5_rp * (u_ll(1) + u_rr(1))
            v2_avg = 0.5_rp * (u_ll(2) + u_rr(2))
            v3_avg = 0.5_rp * (u_ll(3) + u_rr(3))
            v_dot_n_avg = v1_avg * metrics(1) + v2_avg * metrics(2) + &
                          v3_avg * metrics(3)
           
            ! Calculate fluxes depending on metrics
            f_adv = rho_avg * v_dot_n_avg
            f(1) = f_adv * v1_avg 
            f(2) = f_adv * v2_avg 
            f(3) = f_adv * v3_avg 
         end subroutine flux_conv_numerical_incomp

end module elem_convec_incomp
