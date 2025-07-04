module elem_convec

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

        subroutine full_convec_ijk_H(nelem,npoin,connec,Ngp,dNgp,He,gpvol,dlxigp_ip,xgp,invAtoIJK,gmshAtoI,gmshAtoJ,gmshAtoK,u,q,rho,pr,E,Rmass,Rmom,Rener,initialze,fact)

            implicit none

            integer(4), intent(in)  :: nelem, npoin
            integer(4), intent(in)  :: connec(nelem,nnode)
            real(rp),    intent(in)  :: Ngp(ngaus,nnode), dNgp(ndime,nnode,ngaus)
            real(rp),    intent(in)  :: He(ndime,ndime,ngaus,nelem),xgp(ngaus,ndime),dlxigp_ip(ngaus,ndime,porder+1)
            real(rp),    intent(in)  :: gpvol(1,ngaus,nelem)
            integer(4), intent(in)  :: invAtoIJK(porder+1,porder+1,porder+1),gmshAtoI(nnode), gmshAtoJ(nnode), gmshAtoK(nnode)
            real(rp),    intent(in)  :: q(npoin,ndime), u(npoin,ndime), rho(npoin),pr(npoin), E(npoin)
            real(rp),    intent(inout) :: Rmass(npoin)
            real(rp),    intent(inout) :: Rmom(npoin,ndime)
            real(rp),    intent(inout) :: Rener(npoin)
            logical, optional, intent(in)    :: initialze
            real(rp), optional, intent(in)  :: fact
            integer(4)              :: ielem, igaus, idime, jdime, inode, isoI, isoJ, isoK,kdime,ii
            integer(4)              :: ipoin(nnode)
            real(rp)                 :: Re_mom(nnode,ndime)
            real(rp)                 :: Re_mass(nnode), Re_ener(nnode)
            real(rp)                 :: gradIsoRho(ndime),gradIsoP(ndime), gradIsoE(ndime),gradIsoU(ndime,ndime), gradIsoF(ndime,ndime,ndime), gradIsoQ(ndime,ndime), gradIsoFe(ndime,ndime)
            real(rp)                 :: gradRho(ndime),gradP(ndime),gradE(ndime),gradU(ndime,ndime),divF(ndime),divU,divFe,divQ,gradQ(ndime,ndime),gradIsoFuu(ndime,ndime,ndime)
            real(rp)                 :: ul(nnode,ndime), ql(nnode,ndime), rhol(nnode), prl(nnode),El(nnode),fel(nnode,ndime),fl(nnode,ndime,ndime),fuul(nnode,ndime,ndime),divFuu(ndime)
            real(rp), dimension(porder+1) :: dlxi_ip, dleta_ip, dlzeta_ip
            real(rp)  :: aux_fact = 1.0_rp

            call nvtxStartRange("Full convection")
            if(present(initialze)) then
               if (initialze .eqv. .true.) then
               !$acc kernels
                  Rmom(:,:) = 0.0_rp
                  Rmass(:) = 0.0_rp
                  Rener(:) = 0.0_rp
                  !$acc end kernels
               end if
            else
               !$acc kernels
               Rmom(:,:) = 0.0_rp
               Rmass(:) = 0.0_rp
               Rener(:) = 0.0_rp
               !$acc end kernels
            end if
            if(present(fact)) then
               aux_fact = fact
            end if

            !$acc parallel loop gang private(ipoin,Re_ener,Re_mass,Re_mom,ul,ql,rhol,prl,El,fl,fel,fuul) !!vector_length(vecLength)
            do ielem = 1,nelem
               !$acc loop vector
               do inode = 1,nnode
                  ipoin(inode) = connec(ielem,inode)
               end do
               !$acc loop vector collapse(2)
               do idime = 1,ndime
                  do inode = 1,nnode
                     ul(inode,idime) = u(ipoin(inode),idime)
                     ql(inode,idime) = q(ipoin(inode),idime)
                     fel(inode,idime) = (E(ipoin(inode))+pr(ipoin(inode)))*u(ipoin(inode),idime)
                  end do
               end do
               !$acc loop vector collapse(3)
               do idime = 1,ndime
                  do jdime = 1,ndime
                     do inode = 1,nnode
                        fl(inode,idime,jdime)  = q(ipoin(inode),idime)*u(ipoin(inode),jdime)
                        fuul(inode,idime,jdime)  = u(ipoin(inode),idime)*u(ipoin(inode),jdime)
                     end do
                  end do
               end do
               !$acc loop vector
               do inode = 1,nnode
                  rhol(inode) = rho(ipoin(inode))
                  El(inode) = E(ipoin(inode))
                  prl(inode) = pr(ipoin(inode))
               end do
               !$acc loop vector private(dlxi_ip,dleta_ip,dlzeta_ip, gradIsoRho,gradIsoP, gradIsoE,gradIsoU, gradIsoF, gradIsoFuu, gradIsoQ, gradIsoFe,gradRho,gradP,gradE,gradU,divF,divU,divQ,divFe,gradQ,divFuu)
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

                  gradIsoRho(:) = 0.0_rp
                  gradIsoP(:) = 0.0_rp
                  gradIsoE(:) = 0.0_rp
                  gradIsoU(:,:) = 0.0_rp
                  gradIsoF(:,:,:) = 0.0_rp
                  gradIsoFuu(:,:,:) = 0.0_rp
                  gradIsoQ(:,:) = 0._rp
                  gradIsoFe(:,:) = 0._rp
                  !$acc loop seq
                  do ii=1,porder+1
                     gradIsoRho(1) = gradIsoRho(1) + dlxi_ip(ii)*rhol(invAtoIJK(ii,isoJ,isoK))
                     gradIsoRho(2) = gradIsoRho(2) + dleta_ip(ii)*rhol(invAtoIJK(isoI,ii,isoK))
                     gradIsoRho(3) = gradIsoRho(3) + dlzeta_ip(ii)*rhol(invAtoIJK(isoI,isoJ,ii))

                     gradIsoP(1) = gradIsoP(1) + dlxi_ip(ii)*prl(invAtoIJK(ii,isoJ,isoK))
                     gradIsoP(2) = gradIsoP(2) + dleta_ip(ii)*prl(invAtoIJK(isoI,ii,isoK))
                     gradIsoP(3) = gradIsoP(3) + dlzeta_ip(ii)*prl(invAtoIJK(isoI,isoJ,ii))

                     gradIsoE(1) = gradIsoE(1) + dlxi_ip(ii)*(prl(invAtoIJK(ii,isoJ,isoK))  + El(invAtoIJK(ii,isoJ,isoK)))
                     gradIsoE(2) = gradIsoE(2) + dleta_ip(ii)*(prl(invAtoIJK(isoI,ii,isoK)) + El(invAtoIJK(isoI,ii,isoK)))
                     gradIsoE(3) = gradIsoE(3) + dlzeta_ip(ii)*(prl(invAtoIJK(isoI,isoJ,ii))+ El(invAtoIJK(isoI,isoJ,ii)))
                     
                     !$acc loop seq
                     do idime=1,ndime
                        gradIsoU(idime,1) = gradIsoU(idime,1) + dlxi_ip(ii)*ul(invAtoIJK(ii,isoJ,isoK),idime)
                        gradIsoU(idime,2) = gradIsoU(idime,2) + dleta_ip(ii)*ul(invAtoIJK(isoI,ii,isoK),idime)
                        gradIsoU(idime,3) = gradIsoU(idime,3) + dlzeta_ip(ii)*ul(invAtoIJK(isoI,isoJ,ii),idime)

                        gradIsoQ(idime,1) = gradIsoQ(idime,1) + dlxi_ip(ii)*ql(invAtoIJK(ii,isoJ,isoK),idime)
                        gradIsoQ(idime,2) = gradIsoQ(idime,2) + dleta_ip(ii)*ql(invAtoIJK(isoI,ii,isoK),idime)
                        gradIsoQ(idime,3) = gradIsoQ(idime,3) + dlzeta_ip(ii)*ql(invAtoIJK(isoI,isoJ,ii),idime)

                        gradIsoFe(idime,1) = gradIsoFe(idime,1) + dlxi_ip(ii)*fel(invAtoIJK(ii,isoJ,isoK),idime)
                        gradIsoFe(idime,2) = gradIsoFe(idime,2) + dleta_ip(ii)*fel(invAtoIJK(isoI,ii,isoK),idime)
                        gradIsoFe(idime,3) = gradIsoFe(idime,3) + dlzeta_ip(ii)*fel(invAtoIJK(isoI,isoJ,ii),idime)
                        
                        !$acc loop seq
                        do jdime=1, ndime
                            gradIsoF(idime,jdime,1) = gradIsoF(idime,jdime,1) + dlxi_ip(ii)*fl(invAtoIJK(ii,isoJ,isoK),idime,jdime)
                            gradIsoF(idime,jdime,2) = gradIsoF(idime,jdime,2) + dleta_ip(ii)*fl(invAtoIJK(isoI,ii,isoK),idime,jdime)
                            gradIsoF(idime,jdime,3) = gradIsoF(idime,jdime,3) + dlzeta_ip(ii)*fl(invAtoIJK(isoI,isoJ,ii),idime,jdime)
                            gradIsoFuu(idime,jdime,1) = gradIsoFuu(idime,jdime,1) + dlxi_ip(ii)*fuul(invAtoIJK(ii,isoJ,isoK),idime,jdime)
                            gradIsoFuu(idime,jdime,2) = gradIsoFuu(idime,jdime,2) + dleta_ip(ii)*fuul(invAtoIJK(isoI,ii,isoK),idime,jdime)
                            gradIsoFuu(idime,jdime,3) = gradIsoFuu(idime,jdime,3) + dlzeta_ip(ii)*fuul(invAtoIJK(isoI,isoJ,ii),idime,jdime)
                        end do
                     end do
                  end do

                  gradRho(:) = 0.0_rp
                  gradP(:) = 0.0_rp
                  gradE(:) = 0.0_rp
                  gradU(:,:) = 0.0_rp
                  gradQ(:,:) = 0.0_rp
                  divF(:) = 0.0_rp
                  divFuu(:) = 0.0_rp
                  divQ = 0.0_rp
                  divFe = 0.0_rp
                  !$acc loop seq
                  do idime=1, ndime
                     !$acc loop seq
                     do jdime=1, ndime
                         gradRho(idime) = gradRho(idime) + He(idime,jdime,igaus,ielem) * gradIsoRho(jdime)
                         gradP(idime)   = gradP(idime) + He(idime,jdime,igaus,ielem) * gradIsoP(jdime)
                         gradE(idime)   = gradE(idime) + He(idime,jdime,igaus,ielem) * gradIsoE(jdime)
                         divFe = divFe + He(idime,jdime,igaus,ielem) * gradIsoFe(idime,jdime)
                         !$acc loop seq
                         do kdime=1,ndime
                            gradU(idime,jdime) = gradU(idime,jdime) + He(jdime,kdime,igaus,ielem) * gradIsoU(idime,kdime)
                            gradQ(idime,jdime) = gradQ(idime,jdime) + He(jdime,kdime,igaus,ielem) * gradIsoQ(idime,kdime)
                            divF(idime) = divF(idime) + He(jdime,kdime,igaus,ielem)*gradIsoF(idime,jdime,kdime)
                            divFuu(idime) = divFuu(idime) + He(jdime,kdime,igaus,ielem)*gradIsoFuu(idime,jdime,kdime)
                         end do
                     end do
                  end do
                  divU  = gradU(1,1)  + gradU(2,2)  + gradU(3,3)
                  divQ  = gradQ(1,1)  + gradQ(2,2)  + gradQ(3,3) 
                  Re_mass(igaus) = 0.5_rp*(divQ+rhol(igaus)*divU) 
                  Re_ener(igaus) = 0.5_rp*(divFe+(El(igaus)+prl(igaus))*divU)
                  !$acc loop seq
                  do idime=1, ndime
                     Re_mom(igaus,idime) = 0.25_rp*(divF(idime)+ul(igaus,idime)*divQ+ql(igaus,idime)*divU+rhol(igaus)*divFuu(idime)) + gradP(idime)
                     Re_mass(igaus) = Re_mass(igaus) + 0.5_rp*(ul(igaus,idime)*gradRho(idime))
                     Re_ener(igaus) = Re_ener(igaus) + 0.5_rp*(ul(igaus,idime)*gradE(idime))
                     !$acc loop seq
                     do jdime=1, ndime
                        Re_mom(igaus,idime) = Re_mom(igaus,idime) + 0.25_rp*(fuul(igaus,idime,jdime)*gradRho(jdime)  &
                                                                  + ql(igaus,jdime)*gradU(idime,jdime)+ul(igaus,jdime)*gradQ(idime,jdime))
                     end do
                     Re_mom(igaus,idime) = gpvol(1,igaus,ielem)*Re_mom(igaus,idime)
                  end do
                  Re_mass(igaus) = gpvol(1,igaus,ielem)*Re_mass(igaus)
                  Re_ener(igaus) = gpvol(1,igaus,ielem)*Re_ener(igaus)
               end do
               !
               ! Final assembly
               !
               !$acc loop vector collapse(2)
               do idime = 1,ndime
                  do inode = 1,nnode
                     !$acc atomic update
                     Rmom(ipoin(inode),idime) = Rmom(ipoin(inode),idime)+aux_fact*Re_mom(inode,idime)
                     !$acc end atomic
                  end do
               end do
               !$acc loop vector
               do inode = 1,nnode
                  !$acc atomic update
                  Rmass(ipoin(inode)) = Rmass(ipoin(inode))+aux_fact*Re_mass(inode)
                  !$acc end atomic
                  !$acc atomic update
                  Rener(ipoin(inode)) = Rener(ipoin(inode))+aux_fact*Re_ener(inode)
                  !$acc end atomic
               end do
            end do
            !$acc end parallel loop
            call nvtxEndRange

         end subroutine full_convec_ijk_H

         !
         !  Compute the split-form convective term using two-point fluxes
         !
         subroutine full_convec_ijk(nelem,npoin,connec,Ngp,dNgp,He,HeJ,gpvol,dlxigp_ip,wgp,invAtoIJK,gmshAtoI,gmshAtoJ,gmshAtoK,u,q,rho,pr,E,Rmass,Rmom,Rener,initialze,fact)
          !_two_point
            implicit none

            integer(4), intent(in)  :: nelem ! Number of elements
            integer(4), intent(in)  :: npoin ! Number of points in the domain
            integer(4), intent(in)  :: connec(nelem,nnode) ! Connectivity matrix that returns the global index of a point in an element
            real(rp),    intent(in)  :: Ngp(ngaus,nnode), dNgp(ndime,nnode,ngaus) ! Not used here...
            real(rp),    intent(in)  :: He(ndime,ndime,ngaus,nelem),HeJ(ndime,ndime,ngaus,nelem) ! Inverse of the mapping Jacobian He = J^{-1} (contains the contravariant basis vectors)
            real(rp),    intent(in)  :: wgp(ngaus)! Quadrature weight
            real(rp),    intent(in)  :: dlxigp_ip(ngaus,ndime,porder+1) ! Derivative of Lagrange interpolating polynomials
            real(rp),    intent(in)  :: gpvol(1,ngaus,nelem) ! Mass matrix entry (quadrature weight multiplied by determinant of mapping Jacobian)
            integer(4), intent(in)  :: invAtoIJK(porder+1,porder+1,porder+1),gmshAtoI(nnode), gmshAtoJ(nnode), gmshAtoK(nnode) ! Connectivity functions
            real(rp),    intent(in)  :: q(npoin,ndime), u(npoin,ndime), rho(npoin),pr(npoin), E(npoin)
            real(rp),    intent(inout) :: Rmass(npoin)
            real(rp),    intent(inout) :: Rmom(npoin,ndime)
            real(rp),    intent(inout) :: Rener(npoin)
            logical, optional, intent(in)    :: initialze
            real(rp), optional, intent(in)  :: fact
            integer(4)              :: ielem, igaus, idime, jdime, inode, isoI, isoJ, isoK,kdime,ii
            integer(4)              :: ipoin(nnode),vecLen
            real(rp)                 :: Re_mom(nnode,ndime)
            real(rp)                 :: Re_mass(nnode), Re_ener(nnode),aux
            real(rp)                 :: ul(nnode,ndime), rhol(nnode), prl(nnode),El(nnode),kl(nnode)
            real(rp), dimension(porder+1) :: dlxi_ip, dleta_ip, dlzeta_ip
            real(rp)  :: aux_fact = 1.0_rp
            real(rp) :: volume_flux_ii(5),volume_flux_jj(5),volume_flux_kk(5)
            integer(4) :: iigaus,jjgaus,kkgaus
            real(rp) :: metrics(3)

            call nvtxStartRange("Full convection")
            ! Initialize the RHS vectors to zero
            if(present(initialze)) then
               if (initialze .eqv. .true.) then
               !$acc kernels
                  Rmom(:,:) = 0.0_rp
                  Rmass(:) = 0.0_rp
                  Rener(:) = 0.0_rp
                  !$acc end kernels
               end if
            else
               !$acc kernels
               Rmom(:,:) = 0.0_rp
               Rmass(:) = 0.0_rp
               Rener(:) = 0.0_rp
               !$acc end kernels
            end if
            if(present(fact)) then
               aux_fact = fact
            end if

            vecLen = 32
            do while( vecLen < nnode )
                vecLen = vecLen * 2
                if ( vecLen == 512) then
                  exit
               end if
            end do


            !$acc parallel loop gang private(ipoin,Re_ener,Re_mass,Re_mom,ul,rhol,prl,El,kl) vector_length(vecLen)
            do ielem = 1,nelem
               !$acc loop vector
               do inode = 1,nnode
                  ipoin(inode) = connec(ielem,inode)
                  kl(inode) = 0.0_rp
                  Re_mass(inode) = 0.0_rp
                  Re_ener(inode) = 0.0_rp
                  !$acc loop seq
                  do idime = 1,ndime
                     kl(inode) = kl(inode) + u(ipoin(inode),idime)*u(ipoin(inode),idime)*0.5_rp
                  end do
                  rhol(inode) = rho(ipoin(inode))
                  El(inode) = E(ipoin(inode))
                  prl(inode) = pr(ipoin(inode))
                  !$acc loop seq
                  do idime = 1,ndime
                     ul(inode,idime) = u(ipoin(inode),idime)
                     Re_mom(inode,idime) = 0.0_rp
                  end do
               end do

               ! Compute local RHS operato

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
#ifdef __USE_GPU__
                  ! Slower on CPU but GPU friendly
                  ! Compute the local CG operator using two-point fluxes 

                  ! xi/eta/zeta Contribution
                  !$acc loop seq
                  do ii= 1, porder + 1
                     iigaus = invAtoIJK(ii, isoJ, isoK)
                     jjgaus = invAtoIJK(isoI, ii, isoK)
                     kkgaus = invAtoIJK(isoI, isoJ, ii)
                     ! Call two-point flux function
                     ! (flux_conv_numerical is defined at compilation -Set in CMAKE as definition)
                     call flux_conv_numerical(volume_flux_ii, &
                                              rhol(igaus), ul(igaus, :), prl(igaus), El(igaus), kl(igaus), & ! "Left" state
                                              rhol(iigaus), ul(iigaus, :), prl(iigaus), El(iigaus), kl(iigaus), & ! "Right" state
                                              HeJ(:, 1, igaus, ielem), HeJ(:, 1, iigaus, ielem) ,metrics, nscbc_gamma_inf) ! Metric terms left and right
                     
                     call flux_conv_numerical(volume_flux_jj, &
                                              rhol(igaus), ul(igaus, :), prl(igaus), El(igaus), kl(igaus), & ! "Left" state
                                              rhol(jjgaus), ul(jjgaus, :), prl(jjgaus), El(jjgaus), kl(jjgaus), & ! "Right" state
                                              HeJ(:, 2, igaus, ielem), HeJ(:, 2, jjgaus, ielem) ,metrics, nscbc_gamma_inf) ! Metric terms left and right
                     
                     call flux_conv_numerical(volume_flux_kk, &
                                              rhol(igaus), ul(igaus, :), prl(igaus), El(igaus), kl(igaus), & ! "Left" state
                                              rhol(kkgaus), ul(kkgaus, :), prl(kkgaus), El(kkgaus), kl(kkgaus), & ! "Right" state
                                              HeJ(:, 3, igaus, ielem), HeJ(:, 3, kkgaus, ielem) ,metrics, nscbc_gamma_inf) ! Metric terms left and right

                     ! Add contribution to igaus
                     Re_mass(igaus) = Re_mass(igaus) + 2.0_rp*(dlxi_ip(ii)*volume_flux_ii(1)+dleta_ip(ii)*volume_flux_jj(1)+dlzeta_ip(ii)*volume_flux_kk(1))
                     Re_ener(igaus) = Re_ener(igaus) + 2.0_rp*(dlxi_ip(ii)*volume_flux_ii(5)+dleta_ip(ii)*volume_flux_jj(5)+dlzeta_ip(ii)*volume_flux_kk(5))
                     !$acc loop seq
                     do idime=1, ndime
                        Re_mom(igaus,idime) = Re_mom(igaus,idime) + 2.0_rp*(dlxi_ip(ii)*volume_flux_ii(idime+1)+dleta_ip(ii)*volume_flux_jj(idime+1)+dlzeta_ip(ii)*volume_flux_kk(idime+1))
                     end do
                  end do ! ii= isoI + 1, porder + 1
#else
                  ! CPU-kernel
                  ! Compute the local CG operator using two-point fluxes and taking advantage of their symmetry

                  ! xi Contribution (the loop starts from isoI + 1 because the volume fluxes are symmetric!)
                  !$acc loop seq
                  do ii= isoI + 1, porder + 1
                     iigaus = invAtoIJK(ii, isoJ, isoK)

                     ! Call two-point flux function
                     ! (flux_conv_numerical is defined at compilation -Set in CMAKE as definition)
                     call flux_conv_numerical(volume_flux_ii, &
                                              rhol(igaus), ul(igaus, :), prl(igaus), El(igaus), kl(igaus), & ! "Left" state
                                              rhol(iigaus), ul(iigaus, :), prl(iigaus), El(iigaus), kl(iigaus), & ! "Right" state
                                              HeJ(:, 1, igaus, ielem), HeJ(:, 1, iigaus, ielem), metrics, nscbc_gamma_inf) ! Metric terms left and right

                     ! Add contribution to igaus
                     !$acc atomic update
                     Re_mass(igaus) = Re_mass(igaus) + 2.0_rp * dlxi_ip(ii) * volume_flux_ii(1)
                     !$acc end atomic
                     !$acc atomic update
                     Re_ener(igaus) = Re_ener(igaus) + 2.0_rp * dlxi_ip(ii) * volume_flux_ii(5)
                     !$acc end atomic
                     !$acc loop seq
                     do idime=1, ndime
                        !$acc atomic update
                        Re_mom(igaus,idime) = Re_mom(igaus,idime) + 2.0_rp * dlxi_ip(ii) * volume_flux_ii(idime + 1)
                        !$acc end atomic
                     end do

                     ! Add contribution to iigaus
                     ! TODO: Maybe it's better to simply use the derivative matrix
                     !$acc atomic update
                     Re_mass(iigaus) = Re_mass(iigaus) + 2.0_rp * dlxigp_ip(iigaus, 1, IsoI) * volume_flux_ii(1)
                     !$acc end atomic
                     !$acc atomic update
                     Re_ener(iigaus) = Re_ener(iigaus) + 2.0_rp * dlxigp_ip(iigaus, 1, IsoI) * volume_flux_ii(5)
                     !$acc end atomic
                     !$acc loop seq
                     do idime=1, ndime
                        !$acc atomic update
                        Re_mom(iigaus,idime) = Re_mom(iigaus,idime) + 2.0_rp * dlxigp_ip(iigaus, 1, IsoI) * volume_flux_ii(idime + 1)
                        !$acc end atomic
                     end do
                  end do ! ii= isoI + 1, porder + 1

                  ! eta Contribution (the loop starts from isoJ + 1 because the volume fluxes are symmetric!)
                  !$acc loop seq
                  do ii= isoJ + 1, porder + 1
                     iigaus = invAtoIJK(isoI, ii, isoK)
                     
                     ! Call two-point flux function
                     ! (flux_conv_numerical is defined at compilation -Set in CMAKE as definition)
                     call flux_conv_numerical(volume_flux_jj, &
                                              rhol(igaus), ul(igaus, :), prl(igaus), El(igaus), kl(igaus), & ! "Left" state
                                              rhol(iigaus), ul(iigaus, :), prl(iigaus), El(iigaus), kl(iigaus), & ! "Right" state
                                              HeJ(:, 2, igaus, ielem), HeJ(:, 2, iigaus, ielem), metrics, nscbc_gamma_inf) ! Metric terms left and right

                     ! Add contribution to igaus
                     !$acc atomic update
                     Re_mass(igaus) = Re_mass(igaus) + 2.0_rp * dleta_ip(ii) * volume_flux_jj(1)
                     !$acc end atomic
                     !$acc atomic update
                     Re_ener(igaus) = Re_ener(igaus) + 2.0_rp * dleta_ip(ii) * volume_flux_jj(5)
                     !$acc end atomic
                     !$acc loop seq
                     do idime=1, ndime
                        !$acc atomic update
                        Re_mom(igaus,idime) = Re_mom(igaus,idime) + 2.0_rp * dleta_ip(ii) * volume_flux_jj(idime + 1)
                        !$acc end atomic
                     end do

                     ! Add contribution to iigaus
                     ! TODO: Maybe it's better to simply use the derivative matrix
                     !$acc atomic update
                     Re_mass(iigaus) = Re_mass(iigaus) + 2.0_rp * dlxigp_ip(iigaus, 2, IsoJ) * volume_flux_jj(1)
                     !$acc end atomic
                     !$acc atomic update
                     Re_ener(iigaus) = Re_ener(iigaus) + 2.0_rp * dlxigp_ip(iigaus, 2, IsoJ) * volume_flux_jj(5)
                     !$acc end atomic
                     !$acc loop seq
                     do idime=1, ndime
                        !$acc atomic update
                        Re_mom(iigaus,idime) = Re_mom(iigaus,idime) + 2.0_rp * dlxigp_ip(iigaus, 2, IsoJ) * volume_flux_jj(idime + 1)
                        !$acc end atomic
                     end do ! ii= isoJ + 1, porder + 1
                  end do

                  ! zeta Contribution (the loop starts from isoK + 1 because the volume fluxes are symmetric!)
                  !$acc loop seq
                  do ii= isoK + 1, porder + 1
                     iigaus = invAtoIJK(isoI, isoJ, ii)
                     
                     ! Call two-point flux function
                     ! (flux_conv_numerical is defined at compilation -Set in CMAKE as definition)
                     call flux_conv_numerical(volume_flux_kk, &
                                              rhol(igaus), ul(igaus, :), prl(igaus), El(igaus), kl(igaus), & ! "Left" state
                                              rhol(iigaus), ul(iigaus, :), prl(iigaus), El(iigaus), kl(iigaus), & ! "Right" state
                                              HeJ(:, 3, igaus, ielem), HeJ(:, 3, iigaus, ielem), metrics, nscbc_gamma_inf) ! Metric terms left and right

                     ! Add contribution to igaus
                     !$acc atomic update
                     Re_mass(igaus) = Re_mass(igaus) + 2.0_rp * dlzeta_ip(ii) * volume_flux_kk(1)
                     !$acc end atomic
                     !$acc atomic update
                     Re_ener(igaus) = Re_ener(igaus) + 2.0_rp * dlzeta_ip(ii) * volume_flux_kk(5)
                     !$acc end atomic
                     !$acc loop seq
                     do idime=1, ndime
                        !$acc atomic update
                        Re_mom(igaus,idime) = Re_mom(igaus,idime) + 2.0_rp * dlzeta_ip(ii) * volume_flux_kk(idime + 1)
                        !$acc end atomic
                     end do

                     ! Add contribution to iigaus
                     ! TODO: Maybe it's better to simply use the derivative matrix
                     !$acc atomic update
                     Re_mass(iigaus) = Re_mass(iigaus) + 2.0_rp * dlxigp_ip(iigaus, 3, IsoK) * volume_flux_kk(1)
                     !$acc end atomic
                     !$acc atomic update
                     Re_ener(iigaus) = Re_ener(iigaus) + 2.0_rp * dlxigp_ip(iigaus, 3, IsoK) * volume_flux_kk(5)
                     !$acc end atomic
                     !$acc loop seq
                     do idime=1, ndime
                        !$acc atomic update
                        Re_mom(iigaus,idime) = Re_mom(iigaus,idime) + 2.0_rp * dlxigp_ip(iigaus, 3, IsoK) * volume_flux_kk(idime + 1)
                        !$acc end atomic
                     end do
                  end do ! ii= isoK + 1, porder + 1
#endif                  
               end do ! igaus = 1,ngaus
               !
               ! Final assembly
               !
               !$acc loop vector
               do inode = 1,nnode
                  !$acc atomic update
                  Rmass(ipoin(inode)) = Rmass(ipoin(inode))+aux_fact*wgp(inode)*Re_mass(inode)
                  !$acc end atomic
                  !$acc atomic update
                  Rener(ipoin(inode)) = Rener(ipoin(inode))+aux_fact*wgp(inode)*Re_ener(inode)
                  !$acc end atomic
                  !$acc loop seq
                  do idime = 1,ndime
                     !$acc atomic update
                     Rmom(ipoin(inode),idime) = Rmom(ipoin(inode),idime)+aux_fact*wgp(inode)*Re_mom(inode,idime)
                     !$acc end atomic
                  end do
               end do
            end do
            !$acc end parallel loop
            call nvtxEndRange

         end subroutine full_convec_ijk

         subroutine full_convec_reimann_ijk(nelem,npoin,connec,Ngp,dNgp,He,HeJ,gpvol,dlxigp_ip,wgp,invAtoIJK,gmshAtoI,gmshAtoJ,gmshAtoK,u,q,rho,pr,E,csound,Rmass,Rmom,Rener,blend,initialze,fact)
          !_two_point
            implicit none

            integer(4), intent(in)  :: nelem ! Number of elements
            integer(4), intent(in)  :: npoin ! Number of points in the domain
            integer(4), intent(in)  :: connec(nelem,nnode) ! Connectivity matrix that returns the global index of a point in an element
            real(rp),    intent(in)  :: Ngp(ngaus,nnode), dNgp(ndime,nnode,ngaus) ! Not used here...
            real(rp),    intent(in)  :: He(ndime,ndime,ngaus,nelem),HeJ(ndime,ndime,ngaus,nelem) ! Inverse of the mapping Jacobian He = J^{-1} (contains the contravariant basis vectors)
            real(rp),    intent(in)  :: wgp(ngaus)! Quadrature weight
            real(rp),    intent(in)  :: dlxigp_ip(ngaus,ndime,porder+1) ! Derivative of Lagrange interpolating polynomials
            real(rp),    intent(in)  :: gpvol(1,ngaus,nelem) ! Mass matrix entry (quadrature weight multiplied by determinant of mapping Jacobian)
            integer(4), intent(in)  :: invAtoIJK(porder+1,porder+1,porder+1),gmshAtoI(nnode), gmshAtoJ(nnode), gmshAtoK(nnode) ! Connectivity functions
            real(rp),    intent(in)  :: q(npoin,ndime), u(npoin,ndime), rho(npoin),pr(npoin), E(npoin),csound(npoin),blend(nelem)
            real(rp),    intent(inout) :: Rmass(npoin)
            real(rp),    intent(inout) :: Rmom(npoin,ndime)
            real(rp),    intent(inout) :: Rener(npoin)
            logical, optional, intent(in)    :: initialze
            real(rp), optional, intent(in)  :: fact
            integer(4)              :: ielem, igaus, idime, jdime, inode, isoI, isoJ, isoK,kdime,ii
            integer(4)              :: ipoin(nnode),vecLen
            real(rp)                 :: Re_mom(nnode,ndime)
            real(rp)                 :: Re_mass(nnode), Re_ener(nnode),aux
            real(rp)                 :: ul(nnode,ndime), rhol(nnode), prl(nnode),El(nnode),kl(nnode),csoundl(nnode),sensorl(nnode)
            real(rp), dimension(porder+1) :: dlxi_ip, dleta_ip, dlzeta_ip
            real(rp)  :: aux_fact = 1.0_rp
            real(rp) :: volume_flux_ii(5),volume_flux_jj(5),volume_flux_kk(5), signl
            integer(4) :: iigaus,jjgaus,kkgaus
            real(rp) :: metrics(3)

            call nvtxStartRange("Full convection")
            ! Initialize the RHS vectors to zero
            if(present(initialze)) then
               if (initialze .eqv. .true.) then
               !$acc kernels
                  Rmom(:,:) = 0.0_rp
                  Rmass(:) = 0.0_rp
                  Rener(:) = 0.0_rp
                  !$acc end kernels
               end if
            else
               !$acc kernels
               Rmom(:,:) = 0.0_rp
               Rmass(:) = 0.0_rp
               Rener(:) = 0.0_rp
               !$acc end kernels
            end if
            if(present(fact)) then
               aux_fact = fact
            end if

            vecLen = 32
            do while( vecLen < nnode )
                vecLen = vecLen * 2
                if ( vecLen == 512) then
                  exit
               end if
            end do


            !$acc parallel loop gang private(ipoin,Re_ener,Re_mass,Re_mom,ul,rhol,prl,El,kl,csoundl) vector_length(vecLen)
            do ielem = 1,nelem
               !$acc loop vector
               do inode = 1,nnode
                  ipoin(inode) = connec(ielem,inode)
                  kl(inode) = 0.0_rp
                  Re_mass(inode) = 0.0_rp
                  Re_ener(inode) = 0.0_rp
                  !$acc loop seq
                  do idime = 1,ndime
                     kl(inode) = kl(inode) + u(ipoin(inode),idime)*u(ipoin(inode),idime)*0.5_rp
                  end do
                  rhol(inode) = rho(ipoin(inode))
                  El(inode) = E(ipoin(inode))
                  prl(inode) = pr(ipoin(inode))
                  csoundl(inode) = csound(ipoin(inode))
                  !$acc loop seq
                  do idime = 1,ndime
                     ul(inode,idime) = u(ipoin(inode),idime)
                     Re_mom(inode,idime) = 0.0_rp
                  end do
               end do

               ! Compute local RHS operato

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

                  ! Slower on CPU but GPU friendly
                  ! Compute the local CG operator using two-point fluxes 

                  ! xi/eta/zeta Contribution
                  !$acc loop seq
                  do ii= 1, porder + 1
                     iigaus = invAtoIJK(ii, isoJ, isoK)
                     jjgaus = invAtoIJK(isoI, ii, isoK)
                     kkgaus = invAtoIJK(isoI, isoJ, ii)

                     signl = merge(+1.0_rp, -1.0_rp, dlxi_ip(ii) >= 0.0_rp)
                     call flux_sensor_es_flux_conv_numerical(volume_flux_ii, &
                                    rhol(igaus), ul(igaus, :), prl(igaus), El(igaus), kl(igaus), csoundl(igaus), & ! "Left" state
                                    rhol(iigaus), ul(iigaus, :), prl(iigaus), El(iigaus), kl(iigaus), csoundl(iigaus),& ! "Right" state
                                    HeJ(:, 1, igaus, ielem), HeJ(:, 1, iigaus, ielem) ,metrics,nscbc_gamma_inf,blend(ielem),signl) ! Metric terms left and right
                     
                     signl = merge(+1.0_rp, -1.0_rp, dleta_ip(ii) >= 0.0_rp)
                     call flux_sensor_es_flux_conv_numerical(volume_flux_jj, &
                                    rhol(igaus), ul(igaus, :), prl(igaus), El(igaus), kl(igaus), csoundl(igaus),& ! "Left" state
                                    rhol(jjgaus), ul(jjgaus, :), prl(jjgaus), El(jjgaus), kl(jjgaus), csoundl(jjgaus),& ! "Right" state
                                    HeJ(:, 2, igaus, ielem), HeJ(:, 2, jjgaus, ielem) ,metrics,nscbc_gamma_inf,blend(ielem),signl) ! Metric terms left and right
                      
                     signl = merge(+1.0_rp, -1.0_rp, dlzeta_ip(ii) >= 0.0_rp)                    
                     call flux_sensor_es_flux_conv_numerical(volume_flux_kk, &
                                    rhol(igaus), ul(igaus, :), prl(igaus), El(igaus), kl(igaus), csoundl(igaus),& ! "Left" state
                                    rhol(kkgaus), ul(kkgaus, :), prl(kkgaus), El(kkgaus), kl(kkgaus), csoundl(kkgaus),& ! "Right" state
                                    HeJ(:, 3, igaus, ielem), HeJ(:, 3, kkgaus, ielem) ,metrics,nscbc_gamma_inf,blend(ielem),signl) ! Metric terms left and right

                     ! Add contribution to igaus
                     Re_mass(igaus) = Re_mass(igaus) + 2.0_rp*(dlxi_ip(ii)*volume_flux_ii(1)+dleta_ip(ii)*volume_flux_jj(1)+dlzeta_ip(ii)*volume_flux_kk(1))
                     Re_ener(igaus) = Re_ener(igaus) + 2.0_rp*(dlxi_ip(ii)*volume_flux_ii(5)+dleta_ip(ii)*volume_flux_jj(5)+dlzeta_ip(ii)*volume_flux_kk(5))
                     !$acc loop seq
                     do idime=1, ndime
                        Re_mom(igaus,idime) = Re_mom(igaus,idime) + 2.0_rp*(dlxi_ip(ii)*volume_flux_ii(idime+1)+dleta_ip(ii)*volume_flux_jj(idime+1)+dlzeta_ip(ii)*volume_flux_kk(idime+1))
                     end do
                  end do ! ii= isoI + 1, porder + 1
               end do ! igaus = 1,ngaus
               !
               ! Final assembly
               !
               !$acc loop vector
               do inode = 1,nnode
                  !$acc atomic update
                  Rmass(ipoin(inode)) = Rmass(ipoin(inode))+aux_fact*wgp(inode)*Re_mass(inode)
                  !$acc end atomic
                  !$acc atomic update
                  Rener(ipoin(inode)) = Rener(ipoin(inode))+aux_fact*wgp(inode)*Re_ener(inode)
                  !$acc end atomic
                  !$acc loop seq
                  do idime = 1,ndime
                     !$acc atomic update
                     Rmom(ipoin(inode),idime) = Rmom(ipoin(inode),idime)+aux_fact*wgp(inode)*Re_mom(inode,idime)
                     !$acc end atomic
                  end do
               end do
            end do
            !$acc end parallel loop
            call nvtxEndRange

         end subroutine full_convec_reimann_ijk


         !
         ! Kinetic enery preserving two-point flux corresponding to Kennedy-Gruber's split form with metrics dealiasing
         ! See:
         ! * Kennedy, C. A., & Gruber, A. (2008). Reduced aliasing formulations of the convective terms within the Navier–Stokes equations 
         !   for a compressible fluid. Journal of Computational Physics, 227(3), 1676-1700. https://doi.org/10.1016/j.jcp.2007.09.020.
         ! * Gassner, G. J., Winters, A. R., & Kopriva, D. A. (2016). Split form nodal discontinuous Galerkin schemes with summation-by-parts 
         !   property for the compressible Euler equations. Journal of Computational Physics, 327, 39-66. https://doi.org/10.1016/j.jcp.2016.09.013
         ! TODO: This can be made more efficient if the total energy is at hand!
         !
         pure subroutine flux_kennedy_gruber(f, rho_ll, u_ll, p_ll, e_ll, k_ll, rho_rr, u_rr, p_rr, e_rr, k_rr, metrics_ll, metrics_rr,metrics,gamma_inf)
         !$acc routine seq
            implicit none
            !-arguments-------------
            real(rp), intent(out) :: f(5)
            real(rp), intent(in)  :: rho_ll ! Density on the "left"
            real(rp), intent(in)  :: u_ll(3) ! Velocities on the "left"
            real(rp), intent(in)  :: p_ll ! Pressure on the "left"
            real(rp), intent(in)  :: e_ll ! Specific internal energy on the "left"
            real(rp), intent(in)  :: k_ll ! Specific kinetic energy on the "left"
            real(rp), intent(in)  :: rho_rr ! Density on the "right"
            real(rp), intent(in)  :: u_rr(3) ! Velocities on the "right"
            real(rp), intent(in)  :: p_rr ! Pressure on the "right"
            real(rp), intent(in)  :: e_rr ! Specific internal energy on the "right"
            real(rp), intent(in)  :: k_rr ! Specific kinetic energy on the "right"
            real(rp), intent(in)  :: metrics_ll(3), metrics_rr(3) ! Metric terms left and right
            real(rp), intent(inout)  :: metrics(3) ! Metric terms
            real(rp), intent(in)  :: gamma_inf
            !--- local variables ---
            real(rp) :: rho_avg, v1_avg, v2_avg, v3_avg, v_dot_n_avg, p_avg, e_avg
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
            p_avg = 0.5_rp * (p_ll + p_rr)
            e_avg = 0.5_rp * ((e_ll + k_ll) + (e_rr + k_rr))

            ! Calculate fluxes depending on metrics
            f(1) = rho_avg * v_dot_n_avg
            f(2) = f(1) * v1_avg + p_avg * metrics(1)
            f(3) = f(1) * v2_avg + p_avg * metrics(2)
            f(4) = f(1) * v3_avg + p_avg * metrics(3)
            f(5) = f(1) * e_avg + p_avg * v_dot_n_avg
         end subroutine flux_kennedy_gruber

         !
         ! Kinetic enery preserving and pressure equilibrium preserving two-point flux corresponding to Shima's split form with metrics dealiasing
         ! See:
         ! * Shima, N., Kuya, Y., Tamaki, Y., & Kawai, S. (2021). Preventing spurious pressure oscillations in split convective form discretization 
         !   for compressible flows. Journal of Computational Physics, 427, 110060. https://doi.org/10.1016/j.jcp.2020.110060.
         !
         pure subroutine flux_shima_etal(f, rho_ll, u_ll, p_ll, e_ll, k_ll, rho_rr, u_rr, p_rr, e_rr, k_rr, metrics_ll, metrics_rr,metrics,gamma_inf)
         !$acc routine seq
            implicit none
            !-arguments-------------
            real(rp), intent(out) :: f(5)
            real(rp), intent(in)  :: rho_ll ! Density on the "left"
            real(rp), intent(in)  :: u_ll(3) ! Velocities on the "left"
            real(rp), intent(in)  :: p_ll ! Pressure on the "left"
            real(rp), intent(in)  :: e_ll ! Specific internal energy on the "left"
            real(rp), intent(in)  :: k_ll ! Specific kinetic energy on the "left"
            real(rp), intent(in)  :: rho_rr ! Density on the "right"
            real(rp), intent(in)  :: u_rr(3) ! Velocities on the "right"
            real(rp), intent(in)  :: p_rr ! Pressure on the "right"
            real(rp), intent(in)  :: e_rr ! Specific internal energy on the "right"
            real(rp), intent(in)  :: k_rr ! Specific kinetic energy on the "right"
            real(rp), intent(in)  :: metrics_ll(3), metrics_rr(3) ! Metric terms left and right
            real(rp), intent(inout)  :: metrics(3) ! Metric terms
            real(rp), intent(in)  :: gamma_inf
            !--- local variables ---
            real(rp) :: rho_avg, v1_avg, v2_avg, v3_avg, v_dot_n_avg, p_avg, v_dot_n_ll, v_dot_n_rr, velocity_square_avg
            !-----------------------
            
            ! Compute "normal direction" with "metrics dealiasing"
            ! Note that metrics dealiasing is standard in DG and it improves robustness. It is equivalent to the split form
            ! in Cartesian meshes (He(:, j, igaus, ielem) === He(:, j, iigaus, ielem) aling lines in j direction!) but might differ in curvilinear meshes
            metrics = 0.5_rp * (metrics_ll + metrics_rr)

            v_dot_n_ll = u_ll(1) * metrics(1) + u_ll(2) * metrics(2) + u_ll(3) * metrics(3)
            v_dot_n_rr = u_rr(1) * metrics(1) + u_rr(2) * metrics(2) + u_rr(3) * metrics(3)

            ! Average each factor of products in flux
            rho_avg = 0.5_rp * (rho_ll + rho_rr)
            v1_avg = 0.5_rp * (u_ll(1) + u_rr(1))
            v2_avg = 0.5_rp * (u_ll(2) + u_rr(2))
            v3_avg = 0.5_rp * (u_ll(3) + u_rr(3))
            v_dot_n_avg = v1_avg * metrics(1) + v2_avg * metrics(2) + &
                          v3_avg * metrics(3)
            p_avg = 0.5_rp * (p_ll + p_rr)
            velocity_square_avg = 0.5_rp * (u_ll(1) * u_rr(1) + u_ll(2) * u_rr(2) + u_ll(3) * u_rr(3))

            ! Calculate fluxes depending on metrics
            f(1) = rho_avg * v_dot_n_avg
            f(2) = f(1) * v1_avg + p_avg * metrics(1)
            f(3) = f(1) * v2_avg + p_avg * metrics(2)
            f(4) = f(1) * v3_avg + p_avg * metrics(3)
            f(5) = f(1) * velocity_square_avg + p_avg * v_dot_n_avg / (gamma_inf - 1.0_rp) &
                  + 0.5_rp * (p_ll * v_dot_n_rr + p_rr * v_dot_n_ll)

         end subroutine flux_shima_etal

         !
         ! Kinetic enery preserving, pressure equilibrium preserving and entropy conserving two-point flux by Ranocha
         ! See:
         ! * Hendrik Ranocha (2018). Generalised Summation-by-Parts Operators and Entropy Stability of Numerical Methods
         !   for Hyperbolic Balance Laws [PhD thesis, TU Braunschweig](https://cuvillier.de/en/shop/publications/7743)
         ! * Hendrik Ranocha (2020). Entropy Conserving and Kinetic Energy Preserving Numerical Methods for
         !   the Euler Equations Using Summation-by-Parts Operators [Proceedings of ICOSAHOM 2018](https://doi.org/10.1007/978-3-030-39647-3_42)
         !
         pure subroutine flux_ranocha(f, rho_ll, u_ll, p_ll, e_ll, k_ll, rho_rr, u_rr, p_rr, e_rr, k_rr, metrics_ll, metrics_rr,metrics,gamma_inf)
         !$acc routine seq
            implicit none
            !-arguments-------------
            real(rp), intent(out) :: f(5)
            real(rp), intent(in)  :: rho_ll ! Density on the "left"
            real(rp), intent(in)  :: u_ll(3) ! Velocities on the "left"
            real(rp), intent(in)  :: p_ll ! Pressure on the "left"
            real(rp), intent(in)  :: e_ll ! Specific internal energy on the "left"
            real(rp), intent(in)  :: k_ll ! Specific kinetic energy on the "left"
            real(rp), intent(in)  :: rho_rr ! Density on the "right"
            real(rp), intent(in)  :: u_rr(3) ! Velocities on the "right"
            real(rp), intent(in)  :: p_rr ! Pressure on the "right"
            real(rp), intent(in)  :: e_rr ! Specific internal energy on the "right"
            real(rp), intent(in)  :: k_rr ! Specific kinetic energy on the "right"
            real(rp), intent(in)  :: metrics_ll(3), metrics_rr(3) ! Metric terms left and right
            real(rp), intent(inout)  :: metrics(3) ! Metric terms
            real(rp), intent(in)  :: gamma_inf
            !--- local variables ---
            real(rp) :: rho_mean, v1_avg, v2_avg, v3_avg, p_avg, v_dot_n_ll, v_dot_n_rr, velocity_square_avg, inv_rho_p_mean
            !-----------------------
            
            ! Compute "normal direction" with "metrics dealiasing"
            ! Note that metrics dealiasing is standard in DG and it improves robustness. It is equivalent to the split form
            ! in Cartesian meshes (He(:, j, igaus, ielem) === He(:, j, iigaus, ielem) aling lines in j direction!) but might differ in curvilinear meshes
            metrics = 0.5_rp * (metrics_ll + metrics_rr)

            v_dot_n_ll = u_ll(1) * metrics(1) + u_ll(2) * metrics(2) + u_ll(3) * metrics(3)
            v_dot_n_rr = u_rr(1) * metrics(1) + u_rr(2) * metrics(2) + u_rr(3) * metrics(3)

            ! Compute the necessary mean values
            rho_mean = ln_mean(rho_ll, rho_rr)
            ! Algebraically equivalent to `inv_ln_mean(rho_ll / p_ll, rho_rr / p_rr)`
            ! in exact arithmetic
            inv_rho_p_mean = p_ll * p_rr / inv_ln_mean(rho_ll * p_rr, rho_rr * p_ll)
            v1_avg = 0.5_rp * (u_ll(1) + u_rr(1))
            v2_avg = 0.5_rp * (u_ll(2) + u_rr(2))
            v3_avg = 0.5_rp * (u_ll(3) + u_rr(3))
            p_avg = 0.5_rp * (p_ll + p_rr)
            velocity_square_avg = 0.5_rp * (u_ll(1) * u_rr(1) + u_ll(2) * u_rr(2) + u_ll(3) * u_rr(3))

            ! Calculate fluxes depending on metrics
            f(1) = rho_mean * 0.5_rp * (v_dot_n_ll + v_dot_n_rr)
            f(2) = f(1) * v1_avg + p_avg * metrics(1)
            f(3) = f(1) * v2_avg + p_avg * metrics(2)
            f(4) = f(1) * v3_avg + p_avg * metrics(3)
            f(5) = f(1) * (velocity_square_avg + inv_rho_p_mean * (gamma_inf - 1.0_rp)) &
                  + 0.5_rp * (p_ll * v_dot_n_rr + p_rr * v_dot_n_ll)

         end subroutine flux_ranocha

         !
         ! Kinetic enery preserving and entropy conserving two-point flux by Chandrashekar
         ! See:
         ! * Chandrashekar (2013). Kinetic Energy Preserving and Entropy Stable Finite Volume Schemes
         !   for Compressible Euler and Navier-Stokes Equations
         !   [DOI: 10.4208/cicp.170712.010313a](https://doi.org/10.4208/cicp.170712.010313a)
         !
         pure subroutine flux_chandrashekar(f, rho_ll, u_ll, p_ll, e_ll, k_ll, rho_rr, u_rr, p_rr, e_rr, k_rr, metrics_ll, metrics_rr,metrics,gamma_inf)
         !$acc routine seq
            implicit none
            !-arguments-------------
            real(rp), intent(out) :: f(5)
            real(rp), intent(in)  :: rho_ll ! Density on the "left"
            real(rp), intent(in)  :: u_ll(3) ! Velocities on the "left"
            real(rp), intent(in)  :: p_ll ! Pressure on the "left"
            real(rp), intent(in)  :: e_ll ! Specific internal energy on the "left"
            real(rp), intent(in)  :: k_ll ! Specific kinetic energy on the "left"
            real(rp), intent(in)  :: rho_rr ! Density on the "right"
            real(rp), intent(in)  :: u_rr(3) ! Velocities on the "right"
            real(rp), intent(in)  :: p_rr ! Pressure on the "right"
            real(rp), intent(in)  :: e_rr ! Specific internal energy on the "right"
            real(rp), intent(in)  :: k_rr ! Specific kinetic energy on the "right"
            real(rp), intent(in)  :: metrics_ll(3), metrics_rr(3) ! Metric terms left and right
            real(rp), intent(inout)  :: metrics(3) ! Metric terms
            real(rp), intent(in)  :: gamma_inf
            !--- local variables ---
            real(rp) :: rho_avg, rho_mean, v1_avg, v2_avg, v3_avg, p_mean, v_dot_n_ll, v_dot_n_rr, velocity_square_avg, inv_rho_p_mean
            real(rp) :: beta_ll, beta_rr, beta_avg, beta_mean, specific_kin_ll, specific_kin_rr
            !-----------------------
            
            ! Compute "normal direction" with "metrics dealiasing"
            ! Note that metrics dealiasing is standard in DG and it improves robustness. It is equivalent to the split form
            ! in Cartesian meshes (He(:, j, igaus, ielem) === He(:, j, iigaus, ielem) aling lines in j direction!) but might differ in curvilinear meshes
            metrics = 0.5_rp * (metrics_ll + metrics_rr)

            v_dot_n_ll = u_ll(1) * metrics(1) + u_ll(2) * metrics(2) + u_ll(3) * metrics(3)
            v_dot_n_rr = u_rr(1) * metrics(1) + u_rr(2) * metrics(2) + u_rr(3) * metrics(3)

            beta_ll = 0.5_rp * rho_ll / p_ll
            beta_rr = 0.5_rp * rho_rr / p_rr
            specific_kin_ll = 0.5_rp * (u_ll(1)**2 + u_ll(2)**2 + u_ll(3)**2)
            specific_kin_rr = 0.5_rp * (u_rr(1)**2 + u_rr(2)**2 + u_rr(3)**2)

            ! Compute the necessary mean values
            rho_avg = 0.5_rp * (rho_ll + rho_rr)
            rho_mean = ln_mean(rho_ll, rho_rr)
            beta_mean = ln_mean(beta_ll, beta_rr)
            beta_avg = 0.5_rp * (beta_ll + beta_rr)
            v1_avg = 0.5_rp * (u_ll(1) + u_rr(1))
            v2_avg = 0.5_rp * (u_ll(2) + u_rr(2))
            v3_avg = 0.5_rp * (u_ll(3) + u_rr(3))
            p_mean = 0.5_rp * rho_avg / beta_avg
            velocity_square_avg = specific_kin_ll + specific_kin_rr

            ! Calculate fluxes depending on metrics
            f(1) = rho_mean * 0.5_rp * (v_dot_n_ll + v_dot_n_rr)
            f(2) = f(1) * v1_avg + p_mean * metrics(1)
            f(3) = f(1) * v2_avg + p_mean * metrics(2)
            f(4) = f(1) * v3_avg + p_mean * metrics(3)
            f(5) = f(1) * 0.5_rp * (1._rp / (gamma_inf - 1.0_rp) / beta_mean - velocity_square_avg) + &
                   f(2) * v1_avg + f(3) * v2_avg + f(4) * v3_avg

         end subroutine flux_chandrashekar

         pure subroutine flux_pirozzoli(f, rho_ll, u_ll, p_ll, e_ll, k_ll, rho_rr, u_rr, p_rr, e_rr, k_rr, metrics_ll, metrics_rr,metrics,gamma_inf)
         !$acc routine seq
            implicit none
            !-arguments-------------
            real(rp), intent(out) :: f(5)
            real(rp), intent(in)  :: rho_ll ! Density on the "left"
            real(rp), intent(in)  :: u_ll(3) ! Velocities on the "left"
            real(rp), intent(in)  :: p_ll ! Pressure on the "left"
            real(rp), intent(in)  :: e_ll ! Specific internal energy on the "left"
            real(rp), intent(in)  :: k_ll ! Specific kinetic energy on the "left"
            real(rp), intent(in)  :: rho_rr ! Density on the "right"
            real(rp), intent(in)  :: u_rr(3) ! Velocities on the "right"
            real(rp), intent(in)  :: p_rr ! Pressure on the "right"
            real(rp), intent(in)  :: e_rr ! Specific internal energy on the "right"
            real(rp), intent(in)  :: k_rr ! Specific kinetic energy on the "right"
            real(rp), intent(in)  :: metrics_ll(3), metrics_rr(3) ! Metric terms left and right
            real(rp), intent(inout)  :: metrics(3) ! Metric terms
            real(rp), intent(in)  :: gamma_inf
            !--- local variables ---
            real(rp) :: rho_avg, v1_avg, v2_avg, v3_avg, p_avg, v_dot_n_ll, v_dot_n_rr, h_ll, h_rr, h_avg
            !-----------------------
            
            ! Compute "normal direction" with "metrics dealiasing"
            ! Note that metrics dealiasing is standard in DG and it improves robustness. It is equivalent to the split form
            ! in Cartesian meshes (He(:, j, igaus, ielem) === He(:, j, iigaus, ielem) aling lines in j direction!) but might differ in curvilinear meshes
            metrics = 0.5_rp * (metrics_ll + metrics_rr)

            ! Compute enthalpy
            h_ll = e_ll + k_ll + p_ll / rho_ll
            h_rr = e_rr + k_rr + p_rr / rho_rr

            v_dot_n_ll = u_ll(1) * metrics(1) + u_ll(2) * metrics(2) + u_ll(3) * metrics(3)
            v_dot_n_rr = u_rr(1) * metrics(1) + u_rr(2) * metrics(2) + u_rr(3) * metrics(3)

            ! Compute the necessary mean values
            rho_avg = 0.5_rp * (rho_ll + rho_rr)
            v1_avg = 0.5_rp * (u_ll(1) + u_rr(1))
            v2_avg = 0.5_rp * (u_ll(2) + u_rr(2))
            v3_avg = 0.5_rp * (u_ll(3) + u_rr(3))
            p_avg = 0.5_rp * (p_ll + p_rr)
            h_avg = 0.5_rp * (h_ll + h_rr)

            ! Calculate fluxes depending on metrics
            f(1) = rho_avg * 0.5_rp * (v_dot_n_ll + v_dot_n_rr)
            f(2) = f(1) * v1_avg + p_avg * metrics(1)
            f(3) = f(1) * v2_avg + p_avg * metrics(2)
            f(4) = f(1) * v3_avg + p_avg * metrics(3)
            f(5) = f(1) * h_avg

         end subroutine flux_pirozzoli

         !==================================================================================================================================
         !> Computes the logarithmic mean: (aR-aL)/(LOG(aR)-LOG(aL)) = (aR-aL)/LOG(aR/aL)
         !> Problem: if aL~= aR, then 0/0, but should tend to --> 0.5*(aR+aL)
         !>
         !> introduce xi=aR/aL and f=(aR-aL)/(aR+aL) = (xi-1)/(xi+1)
         !> => xi=(1+f)/(1-f)
         !> => Log(xi) = log(1+f)-log(1-f), and for smaRl f (f^2<1.0E-02) :
         !>
         !>    Log(xi) ~=     (f - 1/2 f^2 + 1/3 f^3 - 1/4 f^4 + 1/5 f^5 - 1/6 f^6 + 1/7 f^7)
         !>                  +(f + 1/2 f^2 + 1/3 f^3 + 1/4 f^4 + 1/5 f^5 + 1/6 f^6 + 1/7 f^7)
         !>             = 2*f*(1           + 1/3 f^2           + 1/5 f^4           + 1/7 f^6)
         !>  (aR-aL)/Log(xi) = (aR+aL)*f/(2*f*(1 + 1/3 f^2 + 1/5 f^4 + 1/7 f^6)) = (aR+aL)/(2 + 2/3 f^2 + 2/5 f^4 + 2/7 f^6)
         !>  (aR-aL)/Log(xi) = 0.5*(aR+aL)*(105/ (105+35 f^2+ 21 f^4 + 15 f^6)
         !==================================================================================================================================
         PURE FUNCTION LN_MEAN(aL,aR)
         !$acc routine seq
         ! MODULES
         IMPLICIT NONE
         !----------------------------------------------------------------------------------------------------------------------------------
         ! INPUT VARIABLES
         REAL(rp),INTENT(IN) :: aL  !< left value
         REAL(rp),INTENT(IN) :: aR  !< right value
         !----------------------------------------------------------------------------------------------------------------------------------
         ! INPUT / OUTPUT VARIABLES
         REAL(rp)            :: LN_MEAN  !< result
         !----------------------------------------------------------------------------------------------------------------------------------
         ! LOCaR VaLIABLES
         REAL(rp)           :: Xi,u
         REAL(rp),PARAMETER :: eps=1.0E-4_rp  ! tolerance for f^2, such that switch is smooth in double precision
         !==================================================================================================================================
         Xi = aR/aL
         u=(Xi*(Xi-2.0_rp)+1.0_rp)/(Xi*(Xi+2.0_rp)+1.0_rp) !u=f^2, f=(aR-aL)/(aR+aL)=(xi-1)/(xi+1)
         LN_MEAN=MERGE((aL+aR)*52.5_rp/(105.0_rp + u*(35.0_rp + u*(21.0_rp +u*15.0_rp))), & !u <eps (test true)
                     (aR-aL)/LOG(Xi)                                         , & !u>=eps (test false)
                     (u.LT.eps)                                              )   !test
         END FUNCTION LN_MEAN

         !
         ! Compute the inverse `1 / ln_mean(x, y)` of the logarithmic mean LN_MEAN
         ! This function may be used to increase performance where the inverse of the
         ! logarithmic mean is needed, by replacing a (slow) division by a (fast)
         ! multiplication.
         PURE FUNCTION inv_LN_MEAN(aL,aR)
         ! MODULES
         IMPLICIT NONE
         !----------------------------------------------------------------------------------------------------------------------------------
         ! INPUT VARIABLES
         REAL(rp),INTENT(IN) :: aL  !< left value
         REAL(rp),INTENT(IN) :: aR  !< right value
         !----------------------------------------------------------------------------------------------------------------------------------
         ! INPUT / OUTPUT VARIABLES
         REAL(rp)            :: inv_LN_MEAN  !< result
         !----------------------------------------------------------------------------------------------------------------------------------
         ! LOCaR VaLIABLES
         REAL(rp)           :: f2
         REAL(rp),PARAMETER :: eps = 1.0e-4_rp  ! tolerance for f^2, such that switch is smooth in double precision
         real(rp),parameter :: f23 = 2._rp/3._rp
         real(rp),parameter :: f25 = 2._rp/5._rp
         real(rp),parameter :: f27 = 2._rp/7._rp
         !==================================================================================================================================

         f2 = (aL * (aL - 2.0_rp * aR) + aR * aR) / (aL * (aL + 2.0_rp * aR) + aR * aR)

         inv_LN_MEAN=MERGE( (2.0_rp + f23 * f2 + f25 * f2**2 + f27 * f2**3)/(aL+aR), & !u <eps (test true)
                     LOG(aR/aL) / (aR-aL)                       , & !u>=eps (test false)
                     (f2.LT.eps)                                              )   !test
         END FUNCTION inv_LN_MEAN


         pure subroutine flux_sensor_es_flux_conv_numerical(f, rho_ll, u_ll, p_ll, e_ll, k_ll, c_ll, &
                                                rho_rr, u_rr, p_rr, e_rr, k_rr, c_rr, &
                                                metrics_ll, metrics_rr, metrics, gamma,sensor,signl)
            !$acc routine seq
            implicit none
            ! Arguments
            real(rp), intent(out) :: f(5)
            real(rp), intent(in)  :: rho_ll, u_ll(3), p_ll, e_ll, k_ll, c_ll
            real(rp), intent(in)  :: rho_rr, u_rr(3), p_rr, e_rr, k_rr, c_rr
            real(rp), intent(in)  :: metrics_ll(3), metrics_rr(3)
            real(rp), intent(inout) :: metrics(3)
            real(rp), intent(in)  :: sensor, gamma, signl
            real(rp) :: f_ch(5),f_upw(5)

            ! Call flux functions
            call flux_conv_numerical(f_ch, rho_ll, u_ll, p_ll, e_ll, k_ll, &
                                    rho_rr, u_rr, p_rr, e_rr, k_rr, &
                                    metrics_ll, metrics_rr, metrics, gamma)

            call flux_roe_physbased(f_upw, rho_ll, u_ll, p_ll, e_ll, k_ll,& 
                                    rho_rr, u_rr, p_rr, e_rr, k_rr,&
                                    gamma,metrics_ll, metrics_rr, metrics,signl)                                    

            !call flux_hll_symmetric(f_upw, rho_ll, u_ll, p_ll, e_ll, k_ll, c_ll, & 
            !                        rho_rr, u_rr, p_rr, e_rr, k_rr,c_rr,&
            !                        gamma,metrics_ll, metrics_rr, metrics,signl)         


            ! Final flux: conservative one +  stabilizing flux
            f(1) = f_ch(1)*(1.0_rp -sensor) + sensor * f_upw(1)
            f(2) = f_ch(2)*(1.0_rp -sensor) + sensor * f_upw(2)
            f(3) = f_ch(3)*(1.0_rp -sensor) + sensor * f_upw(3)
            f(4) = f_ch(4)*(1.0_rp -sensor) + sensor * f_upw(4)
            f(5) = f_ch(5)*(1.0_rp -sensor) + sensor * f_upw(5)  

         end subroutine flux_sensor_es_flux_conv_numerical


            ! approximate Reimann solvers

         pure subroutine flux_hll_symmetric(f, rho_ll, u_ll, p_ll, e_ll, k_ll, c_ll, &
                                          rho_rr, u_rr, p_rr, e_rr, k_rr, c_rr, &
                                          gamma, metrics_ll, metrics_rr, metrics, signl)
            !$acc routine seq
            implicit none

            ! === Inputs/Outputs ===
            real(rp), intent(out)   :: f(5)
            real(rp), intent(in)    :: rho_ll, p_ll, e_ll, k_ll, c_ll
            real(rp), intent(in)    :: rho_rr, p_rr, e_rr, k_rr, c_rr
            real(rp), intent(in)    :: u_ll(3), u_rr(3)
            real(rp), intent(in)    :: gamma, signl
            real(rp), intent(in)    :: metrics_ll(3), metrics_rr(3)
            real(rp), intent(inout) :: metrics(3)

            ! === Local variables ===
            real(rp) :: et_ll, et_rr, vn_ll, vn_rr, vn_avg
            real(rp) :: u_avg(3), norm, n_hat(3), eps
            real(rp) :: U_l(5), U_r(5), F_l(5), F_r(5), flux(5), diss(5)
            real(rp) :: lambda_max
            real(rp) :: s_ll, s_rr, eta_ll, eta_rr
            integer :: i
            real(rp) :: theta_entropy, delta_eta, eta_eps, beta

            eta_eps = 1.0e-3_rp            
            beta    = 3_rp

            eps = epsilon(e_ll)
            f = 0.0_rp

            ! Metric vector and normalization
            metrics(:) = 0.5_rp * (metrics_ll(:) + metrics_rr(:))
            norm = sqrt(sum(metrics(:)**2))
            if (norm < eps) norm = eps
            n_hat(:) = metrics(:) / norm

            ! Normal velocities
            vn_ll = dot_product(u_ll, n_hat)
            vn_rr = dot_product(u_rr, n_hat)

            ! Total energy
            et_ll = e_ll + k_ll
            et_rr = e_rr + k_rr

            ! Conservative variables
            U_l = (/ rho_ll, rho_ll*u_ll(1), rho_ll*u_ll(2), rho_ll*u_ll(3), rho_ll*et_ll /)
            U_r = (/ rho_rr, rho_rr*u_rr(1), rho_rr*u_rr(2), rho_rr*u_rr(3), rho_rr*et_rr /)

            ! Physical fluxes
            F_l(1) = rho_ll * vn_ll
            F_l(2) = rho_ll * vn_ll * u_ll(1) + p_ll * n_hat(1)
            F_l(3) = rho_ll * vn_ll * u_ll(2) + p_ll * n_hat(2)
            F_l(4) = rho_ll * vn_ll * u_ll(3) + p_ll * n_hat(3)
            F_l(5) = vn_ll * (rho_ll * et_ll + p_ll)

            F_r(1) = rho_rr * vn_rr
            F_r(2) = rho_rr * vn_rr * u_rr(1) + p_rr * n_hat(1)
            F_r(3) = rho_rr * vn_rr * u_rr(2) + p_rr * n_hat(2)
            F_r(4) = rho_rr * vn_rr * u_rr(3) + p_rr * n_hat(3)
            F_r(5) = vn_rr * (rho_rr * et_rr + p_rr)

            ! Max wave speed (HLL-type)
            lambda_max = max(abs(vn_ll) + c_ll, abs(vn_rr) + c_rr)

            ! === Entropy-based dissipation scaling ===
            ! Entropy s = log(p / rho^gamma)
            ! Convex entropy function η = -ρ s

            s_ll = log(p_ll / max(rho_ll, eps)**gamma)
            s_rr = log(p_rr / max(rho_rr, eps)**gamma)
            eta_ll = -rho_ll * s_ll
            eta_rr = -rho_rr * s_rr

            delta_eta = max(0.0_rp, abs(eta_rr - eta_ll) - eta_eps) / (abs(eta_rr) + abs(eta_ll) + 1.0e-10_rp)
            theta_entropy = min(1.0_rp, max(0.0_rp,delta_eta**beta))

            ! Final flux computation
            do i = 1, 5
               flux(i) = 0.5_rp * (F_l(i) + F_r(i))
               diss(i) = 0.5_rp * lambda_max * (U_r(i) - U_l(i)) * signl * theta_entropy
               f(i) = (flux(i) - diss(i)) * norm
            end do

         end subroutine flux_hll_symmetric


         pure subroutine flux_roe_physbased(f, rho_ll, u_ll, p_ll, e_ll, k_ll, &
                                          rho_rr, u_rr, p_rr, e_rr, k_rr, &
                                          gamma, metrics_ll, metrics_rr, metrics,signl)
            !$acc routine seq
            implicit none

            ! === Inputs/Outputs ===
            real(rp), intent(out)   :: f(5)
            real(rp), intent(in)    :: rho_ll, p_ll, e_ll, k_ll
            real(rp), intent(in)    :: rho_rr, p_rr, e_rr, k_rr
            real(rp), intent(in)    :: u_ll(3), u_rr(3)
            real(rp), intent(in)    :: gamma
            real(rp), intent(in)    :: metrics_ll(3), metrics_rr(3), signl
            real(rp), intent(inout) :: metrics(3)

            ! === Local variables ===
            real(rp) :: et_ll, et_rr, h_ll, h_rr
            real(rp) :: rho_avg, p_avg, h_avg
            real(rp) :: vn_ll, vn_rr, vn_avg, c_ll, c_rr, c_avg, speed_max
            real(rp) :: n_hat(3), norm, eps
            real(rp) :: flux(5), diss(5)
            real(rp) :: dp, dvn, alpha
            real(rp) :: s_ll, s_rr, eta_ll, eta_rr
            integer :: i
            real(rp) :: theta_entropy, delta_eta, eta_eps, beta

            ! === Parameters ===
            real(rp), parameter :: rho_floor = 1e-8_rp
            real(rp), parameter :: p_floor   = 1e-8_rp
            real(rp), parameter :: entropy_fix = 0.05_rp

            eps = epsilon(1.0_rp)
            f   = 0.0_rp
            
            eta_eps = 1.0e-3_rp            
            beta    = 3_rp

            ! === Metric vector and normalization ===
            metrics = 0.5_rp * (metrics_ll + metrics_rr)
            norm = sqrt(sum(metrics**2))
            if (norm < eps) norm = eps
            n_hat = metrics / norm

            ! === Thermodynamic state ===
            et_ll = e_ll + k_ll
            et_rr = e_rr + k_rr
            h_ll  = et_ll + p_ll / max(rho_ll, rho_floor)
            h_rr  = et_rr + p_rr / max(rho_rr, rho_floor)

            ! === Averaged quantities with floors ===
            rho_avg = max(0.5_rp * (rho_ll + rho_rr), rho_floor)
            p_avg   = max(0.5_rp * (p_ll + p_rr), p_floor)
            h_avg   = 0.5_rp * (h_ll + h_rr)

            c_ll = sqrt(gamma * max(p_ll, p_floor) / max(rho_ll, rho_floor))
            c_rr = sqrt(gamma * max(p_rr, p_floor) / max(rho_rr, rho_floor))
            c_avg = 0.5_rp * (c_ll + c_rr)

            vn_ll  = dot_product(u_ll, n_hat)
            vn_rr  = dot_product(u_rr, n_hat)
            vn_avg = 0.5_rp * (vn_ll + vn_rr)

            ! === Central (symmetrized) flux ===
            flux(1) = rho_avg * vn_avg
            flux(2) = rho_avg * vn_avg * 0.5_rp * (u_ll(1) + u_rr(1)) + p_avg * n_hat(1)
            flux(3) = rho_avg * vn_avg * 0.5_rp * (u_ll(2) + u_rr(2)) + p_avg * n_hat(2)
            flux(4) = rho_avg * vn_avg * 0.5_rp * (u_ll(3) + u_rr(3)) + p_avg * n_hat(3)
            flux(5) = vn_avg * (rho_avg * h_avg)

            ! === Dissipation based on velocity and pressure jumps ===
            dp  = p_rr - p_ll
            dvn = vn_rr - vn_ll
            speed_max = max(c_avg, abs(vn_avg)) + entropy_fix * max(c_ll, c_rr)
            alpha = 0.5_rp * speed_max * signl

            ! === Entropy-based dissipation scaling ===
            ! Entropy s = log(p / rho^gamma)
            ! Convex entropy function η = -ρ s

            s_ll = log(p_ll / max(rho_ll, eps)**gamma)
            s_rr = log(p_rr / max(rho_rr, eps)**gamma)
            eta_ll = -rho_ll * s_ll
            eta_rr = -rho_rr * s_rr

            delta_eta = max(0.0_rp, abs(eta_rr - eta_ll) - eta_eps) / (abs(eta_rr) + abs(eta_ll) + 1.0e-10_rp)
            theta_entropy = min(1.0_rp, max(0.0_rp,delta_eta**beta))

            alpha = alpha*theta_entropy

            diss(1) = 0.0_rp
            diss(2) = alpha * rho_avg * dvn * n_hat(1)
            diss(3) = alpha * rho_avg * dvn * n_hat(2)
            diss(4) = alpha * rho_avg * dvn * n_hat(3)
            diss(5) = alpha * dp

            ! === Final flux ===
            do i = 1, 5
               f(i) = (flux(i) - diss(i)) * norm
            end do

         end subroutine flux_roe_physbased


         subroutine generic_scalar_convec_ijk(nelem,npoin,connec,Ngp, &
               dNgp,He,gpvol,dlxigp_ip,xgp,invAtoIJK,gmshAtoI,gmshAtoJ,gmshAtoK,q,eta,u,Rconvec,initialze,fact)

            implicit none

            integer(4), intent(in)  :: nelem, npoin
            integer(4), intent(in)  :: connec(nelem,nnode)
            real(rp),    intent(in)  :: Ngp(ngaus,nnode), dNgp(ndime,nnode,ngaus)
            real(rp),    intent(in)  :: He(ndime,ndime,ngaus,nelem),xgp(ngaus,ndime),dlxigp_ip(ngaus,ndime,porder+1)
            real(rp),    intent(in)  :: gpvol(1,ngaus,nelem)
            integer(4), intent(in)  :: invAtoIJK(porder+1,porder+1,porder+1),gmshAtoI(nnode), gmshAtoJ(nnode), gmshAtoK(nnode)
            real(rp),    intent(in)  :: q(npoin,ndime)
            real(rp),    intent(in)  :: eta(npoin)
            real(rp),    intent(in)  :: u(npoin,ndime)
            real(rp),    intent(inout) :: Rconvec(npoin)
            logical, optional, intent(in)    :: initialze
            real(rp), optional, intent(in)  :: fact
            integer(4)              :: ielem, igaus, idime, jdime, inode, isoI, isoJ, isoK,ii
            integer(4)               :: ipoin(nnode)
            real(rp)                 :: gradIsoE(ndime),gradIsoU(ndime,ndime),gradIsoFe(ndime,ndime)
            real(rp)                 :: gradE(ndime),gradU(ndime,ndime),divU,divFe
            real(rp)                 :: ul(nnode,ndime), fel(nnode,ndime), etal(nnode), Re(nnode)
            real(rp), dimension(porder+1) :: dlxi_ip, dleta_ip, dlzeta_ip
            real(rp)  :: aux_fact = 1.0_rp

            call nvtxStartRange("Generic Convection")
            if(present(initialze)) then
               if (initialze .eqv. .true.) then
                  !$acc kernels
                  Rconvec(:) = 0.0_rp
                  !$acc end kernels
               end if
            else
               !$acc kernels
               Rconvec(:) = 0.0_rp
               !$acc end kernels
            end if
            if(present(fact)) then
               aux_fact = fact
            end if
            !$acc parallel loop gang  private(ipoin,Re,ul,fel,etal) !!vector_length(vecLength)
            do ielem = 1,nelem
               !$acc loop vector
               do inode = 1,nnode
                  ipoin(inode) = connec(ielem,inode)
               end do
               !$acc loop vector collapse(2)
               do idime = 1,ndime
                  do inode = 1,nnode
                     ul(inode,idime) = u(ipoin(inode),idime)
                     fel(inode,idime) = q(ipoin(inode),idime)
                  end do
               end do
               !$acc loop vector
               do inode = 1,nnode
                  etal(inode) = eta(ipoin(inode))
               end do
               !$acc loop vector private(gradIsoE,gradIsoU,gradIsoFe,gradE,gradU,divU,divFe, dlxi_ip, dleta_ip, dlzeta_ip)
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

                  gradIsoE(:) = 0.0_rp
                  gradIsoU(:,:) = 0.0_rp
                  gradIsoFe(:,:) = 0._rp
                  !$acc loop seq
                  do ii=1,porder+1
                     gradIsoE(1) = gradIsoE(1) + dlxi_ip(ii)*etal(invAtoIJK(ii,isoJ,isoK))
                     gradIsoE(2) = gradIsoE(2) + dleta_ip(ii)*etal(invAtoIJK(isoI,ii,isoK))
                     gradIsoE(3) = gradIsoE(3) + dlzeta_ip(ii)*etal(invAtoIJK(isoI,isoJ,ii))
                     !$acc loop seq
                     do idime=1,ndime
                        gradIsoU(idime,1) = gradIsoU(idime,1) + dlxi_ip(ii)*ul(invAtoIJK(ii,isoJ,isoK),idime)
                        gradIsoU(idime,2) = gradIsoU(idime,2) + dleta_ip(ii)*ul(invAtoIJK(isoI,ii,isoK),idime)
                        gradIsoU(idime,3) = gradIsoU(idime,3) + dlzeta_ip(ii)*ul(invAtoIJK(isoI,isoJ,ii),idime)

                        gradIsoFe(idime,1) = gradIsoFe(idime,1) + dlxi_ip(ii)*fel(invAtoIJK(ii,isoJ,isoK),idime)
                        gradIsoFe(idime,2) = gradIsoFe(idime,2) + dleta_ip(ii)*fel(invAtoIJK(isoI,ii,isoK),idime)
                        gradIsoFe(idime,3) = gradIsoFe(idime,3) + dlzeta_ip(ii)*fel(invAtoIJK(isoI,isoJ,ii),idime)
                     end do
                  end do

                  gradE(:) = 0.0_rp
                  divU = 0.0_rp
                  divFe = 0.0_rp
                  !$acc loop seq
                  do idime=1, ndime
                     !$acc loop seq
                     do jdime=1, ndime
                         gradE(idime) = gradE(idime) + He(idime,jdime,igaus,ielem) * gradIsoE(jdime)
                         divU = divU + He(idime,jdime,igaus,ielem) * gradIsoU(idime,jdime)
                         divFe = divFe + He(idime,jdime,igaus,ielem) * gradIsoFe(idime,jdime)
                     end do
                  end do

                  Re(igaus) = 0.5_rp*(divFe+etal(igaus)*divU)
                  !$acc loop seq
                  do idime=1, ndime
                     Re(igaus) = Re(igaus) + 0.5_rp*(ul(igaus,idime)*gradE(idime))
                  end do
                  Re(igaus) = gpvol(1,igaus,ielem)*Re(igaus)
               end do
               !
               ! Assembly
               !
               !$acc loop vector
               do inode = 1,nnode
                  !$acc atomic update
                  Rconvec(ipoin(inode)) = Rconvec(ipoin(inode))+aux_fact*Re(inode)
                  !$acc end atomic
               end do
            end do
            !$acc end parallel loop
            call nvtxEndRange

         end subroutine generic_scalar_convec_ijk

         subroutine generic_scalar_convec_projection_residual_ijk(nelem,npoin,connec,Ngp, &
            dNgp,He,gpvol,dlxigp_ip,xgp,invAtoIJK,gmshAtoI,gmshAtoJ,gmshAtoK,q,eta,u,Rproj,Rconvec,initialze,fact)

         implicit none

         integer(4), intent(in)  :: nelem, npoin
         integer(4), intent(in)  :: connec(nelem,nnode)
         real(rp),    intent(in)  :: Ngp(ngaus,nnode), dNgp(ndime,nnode,ngaus)
         real(rp),    intent(in)  :: He(ndime,ndime,ngaus,nelem),xgp(ngaus,ndime),dlxigp_ip(ngaus,ndime,porder+1)
         real(rp),    intent(in)  :: gpvol(1,ngaus,nelem)
         integer(4), intent(in)  :: invAtoIJK(porder+1,porder+1,porder+1),gmshAtoI(nnode), gmshAtoJ(nnode), gmshAtoK(nnode)
         real(rp),    intent(in)  :: q(npoin,ndime)
         real(rp),    intent(in)  :: eta(npoin),Rproj(npoin)
         real(rp),    intent(in)  :: u(npoin,ndime)
         real(rp),    intent(inout) :: Rconvec(npoin)
         logical, optional, intent(in)    :: initialze
         real(rp), optional, intent(in)  :: fact
         integer(4)              :: ielem, igaus, idime, jdime, inode, isoI, isoJ, isoK,ii
         integer(4)               :: ipoin(nnode)
         real(rp)                 :: gradIsoE(ndime),gradIsoU(ndime,ndime),gradIsoFe(ndime,ndime)
         real(rp)                 :: gradE(ndime),gradU(ndime,ndime),divU,divFe
         real(rp)                 :: ul(nnode,ndime), fel(nnode,ndime), etal(nnode), Re(nnode),Rprojl(nnode)
         real(rp), dimension(porder+1) :: dlxi_ip, dleta_ip, dlzeta_ip
         real(rp)  :: aux_fact = 1.0_rp

         call nvtxStartRange("Generic Convection")
         if(present(initialze)) then
            if (initialze .eqv. .true.) then
               !$acc kernels
               Rconvec(:) = 0.0_rp
               !$acc end kernels
            end if
         else
            !$acc kernels
            Rconvec(:) = 0.0_rp
            !$acc end kernels
         end if
         if(present(fact)) then
            aux_fact = fact
         end if
         !$acc parallel loop gang  private(ipoin,Re,ul,fel,etal,Rprojl) !!vector_length(vecLength)
         do ielem = 1,nelem
            !$acc loop vector
            do inode = 1,nnode
               ipoin(inode) = connec(ielem,inode)
            end do
            !$acc loop vector collapse(2)
            do idime = 1,ndime
               do inode = 1,nnode
                  ul(inode,idime) = u(ipoin(inode),idime)
                  fel(inode,idime) = q(ipoin(inode),idime)
               end do
            end do
            !$acc loop vector
            do inode = 1,nnode
               etal(inode) = eta(ipoin(inode))
               Rprojl(inode) = Rproj(ipoin(inode))
            end do
            !$acc loop vector private(gradIsoE,gradIsoU,gradIsoFe,gradE,gradU,divU,divFe, dlxi_ip, dleta_ip, dlzeta_ip)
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

               gradIsoE(:) = 0.0_rp
               gradIsoU(:,:) = 0.0_rp
               gradIsoFe(:,:) = 0._rp
               !$acc loop seq
               do ii=1,porder+1
                  gradIsoE(1) = gradIsoE(1) + dlxi_ip(ii)*etal(invAtoIJK(ii,isoJ,isoK))
                  gradIsoE(2) = gradIsoE(2) + dleta_ip(ii)*etal(invAtoIJK(isoI,ii,isoK))
                  gradIsoE(3) = gradIsoE(3) + dlzeta_ip(ii)*etal(invAtoIJK(isoI,isoJ,ii))
                  !$acc loop seq
                  do idime=1,ndime
                     gradIsoU(idime,1) = gradIsoU(idime,1) + dlxi_ip(ii)*ul(invAtoIJK(ii,isoJ,isoK),idime)
                     gradIsoU(idime,2) = gradIsoU(idime,2) + dleta_ip(ii)*ul(invAtoIJK(isoI,ii,isoK),idime)
                     gradIsoU(idime,3) = gradIsoU(idime,3) + dlzeta_ip(ii)*ul(invAtoIJK(isoI,isoJ,ii),idime)

                     gradIsoFe(idime,1) = gradIsoFe(idime,1) + dlxi_ip(ii)*fel(invAtoIJK(ii,isoJ,isoK),idime)
                     gradIsoFe(idime,2) = gradIsoFe(idime,2) + dleta_ip(ii)*fel(invAtoIJK(isoI,ii,isoK),idime)
                     gradIsoFe(idime,3) = gradIsoFe(idime,3) + dlzeta_ip(ii)*fel(invAtoIJK(isoI,isoJ,ii),idime)
                  end do
               end do

               gradE(:) = 0.0_rp
               divU = 0.0_rp
               divFe = 0.0_rp
               !$acc loop seq
               do idime=1, ndime
                  !$acc loop seq
                  do jdime=1, ndime
                      gradE(idime) = gradE(idime) + He(idime,jdime,igaus,ielem) * gradIsoE(jdime)
                      divU = divU + He(idime,jdime,igaus,ielem) * gradIsoU(idime,jdime)
                      divFe = divFe + He(idime,jdime,igaus,ielem) * gradIsoFe(idime,jdime)
                  end do
               end do

               Re(igaus) = 0.5_rp*(divFe+etal(igaus)*divU)
               !$acc loop seq
               do idime=1, ndime
                  Re(igaus) = Re(igaus) + 0.5_rp*(ul(igaus,idime)*gradE(idime))
               end do
               Re(igaus) = gpvol(1,igaus,ielem)*(Re(igaus)-Rprojl(igaus))
            end do
            !
            ! Assembly
            !
            !$acc loop vector
            do inode = 1,nnode
               !$acc atomic update
               Rconvec(ipoin(inode)) = Rconvec(ipoin(inode))+aux_fact*Re(inode)
               !$acc end atomic
            end do
         end do
         !$acc end parallel loop
         call nvtxEndRange

      end subroutine generic_scalar_convec_projection_residual_ijk

         subroutine full_convec_ijk_jacobian(nelem,npoin,connec,Ngp,dNgp,He,gpvol,dlxigp_ip,xgp,invAtoIJK,gmshAtoI,gmshAtoJ,gmshAtoK,u,q,rho,pr,E,Rmass,Rmom,Rener)

            implicit none

            integer(4), intent(in)  :: nelem, npoin
            integer(4), intent(in)  :: connec(nelem,nnode)
            real(rp),   intent(in)  :: Ngp(ngaus,nnode), dNgp(ndime,nnode,ngaus)
            real(rp),   intent(in)  :: He(ndime,ndime,ngaus,nelem),xgp(ngaus,ndime),dlxigp_ip(ngaus,ndime,porder+1)
            real(rp),   intent(in)  :: gpvol(1,ngaus,nelem)
            integer(4), intent(in)  :: invAtoIJK(porder+1,porder+1,porder+1),gmshAtoI(nnode), gmshAtoJ(nnode), gmshAtoK(nnode)
            real(rp),   intent(in)  :: q(npoin,ndime), u(npoin,ndime), rho(npoin),pr(npoin), E(npoin)
            real(rp),   intent(inout) :: Rmass(npoin)
            real(rp),   intent(inout) :: Rmom(npoin,ndime)
            real(rp),   intent(inout) :: Rener(npoin)
            integer(4)              :: ielem, igaus, idime, jdime, inode, isoI, isoJ, isoK,kdime,ii
            real(rp)                :: Re_mom(nnode,ndime)
            real(rp)                :: Re_mass(nnode), Re_ener(nnode)
            real(rp)                :: gradIsoRho(ndime),gradIsoP(ndime), gradIsoE(ndime),gradIsoU(ndime,ndime), gradIsoF(ndime,ndime,ndime), gradIsoQ(ndime,ndime), gradIsoFe(ndime,ndime)
            real(rp)                :: gradRho(ndime),gradP(ndime),gradE(ndime),gradU(ndime,ndime),divF(ndime),divU,divFe,divQ
            real(rp)                :: ul(nnode,ndime), ql(nnode,ndime), rhol(nnode), prl(nnode),El(nnode),fel(nnode,ndime),fl(nnode,ndime,ndime)
            real(rp), dimension(porder+1) :: dlxi_ip, dleta_ip, dlzeta_ip

            call nvtxStartRange("Full convection")
            !$acc kernels
            Rmom(:,:) = 0.0_rp
            Rmass(:) = 0.0_rp
            Rener(:) = 0.0_rp
            !$acc end kernels

            !$acc parallel loop gang private(Re_ener,Re_mass,Re_mom,ul,ql,rhol,prl,El,fl,fel) !!vector_length(vecLength)
            do ielem = 1,nelem
               !$acc loop vector collapse(2)
               do idime = 1,ndime
                  do inode = 1,nnode
                     ql(inode,idime) = rho(connec(ielem,inode))*u(connec(ielem,inode),idime)
                     fel(inode,idime) = (E(connec(ielem,inode))+pr(connec(ielem,inode)))*u(connec(ielem,inode),idime)
                  end do
               end do
               !$acc loop vector collapse(3)
               do idime = 1,ndime
                  do jdime = 1,ndime
                     do inode = 1,nnode
                        fl(inode,idime,jdime)  = q(connec(ielem,inode),idime)*u(connec(ielem,inode),jdime)
                     end do
                  end do
               end do
               !$acc loop vector
               do inode = 1,nnode
                  prl(inode) = pr(connec(ielem,inode))
               end do
               !$acc loop vector private(dlxi_ip,dleta_ip,dlzeta_ip, gradIsoRho,gradIsoP, gradIsoE,gradIsoU, gradIsoF, gradIsoQ, gradIsoFe,gradRho,gradP,gradE,gradU,divF,divU,divQ,divFe)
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

                  gradIsoRho(:) = 0.0_rp
                  gradIsoP(:) = 0.0_rp
                  gradIsoE(:) = 0.0_rp
                  gradIsoU(:,:) = 0.0_rp
                  gradIsoF(:,:,:) = 0._rp
                  gradIsoQ(:,:) = 0._rp
                  gradIsoFe(:,:) = 0._rp
                  !$acc loop seq
                  do ii=1,porder+1

                     gradIsoP(1) = gradIsoP(1) + dlxi_ip(ii)*prl(invAtoIJK(ii,isoJ,isoK))
                     gradIsoP(2) = gradIsoP(2) + dleta_ip(ii)*prl(invAtoIJK(isoI,ii,isoK))
                     gradIsoP(3) = gradIsoP(3) + dlzeta_ip(ii)*prl(invAtoIJK(isoI,isoJ,ii))
                     
                     !$acc loop seq
                     do idime=1,ndime

                        gradIsoQ(idime,1) = gradIsoQ(idime,1) + dlxi_ip(ii)*ql(invAtoIJK(ii,isoJ,isoK),idime)
                        gradIsoQ(idime,2) = gradIsoQ(idime,2) + dleta_ip(ii)*ql(invAtoIJK(isoI,ii,isoK),idime)
                        gradIsoQ(idime,3) = gradIsoQ(idime,3) + dlzeta_ip(ii)*ql(invAtoIJK(isoI,isoJ,ii),idime)

                        gradIsoFe(idime,1) = gradIsoFe(idime,1) + dlxi_ip(ii)*fel(invAtoIJK(ii,isoJ,isoK),idime)
                        gradIsoFe(idime,2) = gradIsoFe(idime,2) + dleta_ip(ii)*fel(invAtoIJK(isoI,ii,isoK),idime)
                        gradIsoFe(idime,3) = gradIsoFe(idime,3) + dlzeta_ip(ii)*fel(invAtoIJK(isoI,isoJ,ii),idime)
                        
                        !$acc loop seq
                        do jdime=1, ndime
                            gradIsoF(idime,jdime,1) = gradIsoF(idime,jdime,1) + dlxi_ip(ii)*fl(invAtoIJK(ii,isoJ,isoK),idime,jdime)
                            gradIsoF(idime,jdime,2) = gradIsoF(idime,jdime,2) + dleta_ip(ii)*fl(invAtoIJK(isoI,ii,isoK),idime,jdime)
                            gradIsoF(idime,jdime,3) = gradIsoF(idime,jdime,3) + dlzeta_ip(ii)*fl(invAtoIJK(isoI,isoJ,ii),idime,jdime)
                        end do
                     end do
                  end do

                  gradRho(:) = 0.0_rp
                  gradP(:) = 0.0_rp
                  gradE(:) = 0.0_rp
                  gradU(:,:) = 0.0_rp
                  divF(:) = 0.0_rp
                  divQ = 0.0_rp
                  divFe = 0.0_rp
                  !$acc loop seq
                  do idime=1, ndime
                     !$acc loop seq
                     do jdime=1, ndime
                         gradP(idime)   = gradP(idime) + He(idime,jdime,igaus,ielem) * gradIsoP(jdime)
                         divQ = divQ + He(idime,jdime,igaus,ielem) * gradIsoQ(idime,jdime)
                         divFe = divFe + He(idime,jdime,igaus,ielem) * gradIsoFe(idime,jdime)
                         !$acc loop seq
                         do kdime=1,ndime
                            divF(idime) = divF(idime) + He(jdime,kdime,igaus,ielem)*gradIsoF(idime,jdime,kdime)
                         end do
                     end do
                  end do
                  Re_mass(igaus) = divQ 
                  Re_ener(igaus) = divFe
                  !$acc loop seq
                  do idime=1, ndime
                     Re_mom(igaus,idime) = divF(idime)+gradP(idime)
                     Re_mom(igaus,idime) = gpvol(1,igaus,ielem)*Re_mom(igaus,idime)
                  end do
                  Re_mass(igaus) = gpvol(1,igaus,ielem)*Re_mass(igaus)
                  Re_ener(igaus) = gpvol(1,igaus,ielem)*Re_ener(igaus)
               end do
               !
               ! Final assembly
               !
               !$acc loop vector collapse(2)
               do idime = 1,ndime
                  do inode = 1,nnode
                     !$acc atomic update
                     Rmom(connec(ielem,inode),idime) = Rmom(connec(ielem,inode),idime)+Re_mom(inode,idime)
                     !$acc end atomic
                  end do
               end do
               !$acc loop vector
               do inode = 1,nnode
                  !$acc atomic update
                  Rmass(connec(ielem,inode)) = Rmass(connec(ielem,inode))+Re_mass(inode)
                  !$acc end atomic
                  !$acc atomic update
                  Rener(connec(ielem,inode)) = Rener(connec(ielem,inode))+Re_ener(inode)
                  !$acc end atomic
               end do
            end do
            !$acc end parallel loop
            call nvtxEndRange

         end subroutine full_convec_ijk_jacobian
end module elem_convec
