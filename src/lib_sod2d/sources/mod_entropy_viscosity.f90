module mod_entropy_viscosity

   use mod_numerical_params
   use mod_nvtx
   
   use mod_mpi
   use mod_mpi_mesh
   use mod_comms
   use mod_solver
   use mod_filters,only:convertIJK,al_weights,am_weights,an_weights

   implicit none

   real(rp), allocatable, dimension(:)  :: aux_blend
   logical :: memoryBlend = .true.


   contains
      subroutine smart_visc_spectral(nelem,npoin,npoin_w,connec,lpoin_w,Reta,Ngp,coord,dNgp,gpvol,wgp, &
                            gamma_gas,rho,u,csound,Tem,eta,helem,helem_k,Ml,mu_e,invAtoIJK,gmshAtoI,gmshAtoJ,gmshAtoK,mue_l)

              ! TODO: Compute element size h

              implicit none

              integer(4), intent(in)  :: nelem, npoin,npoin_w, connec(nelem,nnode),lpoin_w(npoin_w)
              real(rp),   intent(in)  :: Reta(npoin), Ngp(ngaus,nnode),gamma_gas
              real(rp),   intent(in)  :: rho(npoin), u(npoin,ndime),csound(npoin), Tem(npoin), eta(npoin),helem(nelem,nnode),helem_k(nelem),Ml(npoin)
              real(rp),   intent(out) :: mu_e(nelem,ngaus)
              real(rp),   intent(in)  :: coord(npoin,ndime), dNgp(ndime,nnode,ngaus), wgp(ngaus)
              real(rp),   intent(in)  :: gpvol(1,ngaus,nelem)
              integer(4), intent(in)  :: invAtoIJK(porder+1,porder+1,porder+1),gmshAtoI(nnode),gmshAtoJ(nnode),gmshAtoK(nnode)
              real(rp),intent(inout)  :: mue_l(nelem,nnode)
              integer(4)              :: ielem, inode,igaus,ipoin,npoin_w_g,idime,jdime
              real(rp)                :: R1, R2, Ve
              real(rp)                :: betae,mu,vol,vol2
              real(rp)                :: L3, aux1, aux2, aux3
              real(rp)                :: maxRho, norm_r,norm, Rgas, maxV, maxC
              real(8)                 :: maxEta_r,maxEta
              real(rp)                :: Je(ndime,ndime), maxJe, minJe,ced,magJe, M, ceM, fact_low_mach =1.0_rp
              integer(4)              :: ii,jj,kk,mm,nn,ll

             Rgas = nscbc_Rgas_inf
             if(flag_drop_c_in_envit) fact_low_mach = 0.0_rp


             !$acc kernels
             mue_l(:,:) = mu_e(:,:)
             !$acc end kernels

              if(flag_normalise_entropy .eq. 1) then
                  maxEta_r = 0.0d0
                 !$acc parallel loop reduction(+:maxEta_r)
                 do ipoin = 1,npoin_w
                  maxEta_r = maxEta_r + real(eta(lpoin_w(ipoin)),8)
                 end do
                 !$acc end parallel loop

                 call MPI_Allreduce(maxEta_r,maxEta,1,mpi_datatype_real8,MPI_SUM,MPI_COMM_WORLD,mpi_err)
                 call MPI_Allreduce(npoin_w,npoin_w_g,1,mpi_datatype_int,MPI_SUM,app_comm,mpi_err)

                 maxEta = maxEta/real(npoin_w_g,8)

                 norm_r = 0.0_rp
                 !$acc parallel loop reduction(max:norm_r)
                 do ipoin = 1,npoin_w
                     norm_r = max(norm_r, abs(eta(lpoin_w(ipoin))-real(maxEta,rp)))
                 end do
                 !$acc end parallel loop

                 call MPI_Allreduce(norm_r,norm,1,mpi_datatype_real,MPI_MAX,app_comm,mpi_err)
              else
                 norm = 1.0_rp
              end if

              !$acc parallel loop gang
              do ielem = 1,nelem
                ced = ce

                mu = 0.0_rp
                betae = 0.0_rp
                !$acc loop vector reduction(max:betae)
                do inode = 1,nnode
                   aux2 = sqrt(dot_product(u(connec(ielem,inode),:),u(connec(ielem,inode),:))) ! Velocity mag. at element node
                   aux3 = fact_low_mach*sqrt(Rgas*gamma_gas*Tem(connec(ielem,inode)))     ! Speed of sound at node
                   aux1 = aux2+aux3
                   betae = max(betae,(rho(connec(ielem,inode))*helem_k(ielem))*(cmax/real(porder,rp))*aux1)
                end do
                !$acc loop vector
                do inode = 1,nnode
                   R1 = rho(connec(ielem,inode))*abs(Reta(connec(ielem,inode)))/norm
                   Ve = ced*R1*(helem(ielem,inode))**2
                   mue_l(ielem,inode) = cglob*min(Ve,betae)
                end do
                !$acc loop vector collapse(3)
                do ii=1,porder+1
                   do jj=1,porder+1
                      do kk=1,porder+1
                         aux1 = 0.00_rp
                         !$acc loop seq
                         do ll=-1,1
                            !$acc loop seq
                            do mm=-1,1
                               !$acc loop seq
                               do nn=-1,1
                                  aux1 =   aux1 +  al_weights(ll)*am_weights(mm)*an_weights(nn)*mue_l(ielem,invAtoIJK(convertIJK(ii+ll),convertIJK(jj+mm),convertIJK(kk+nn)))
                               end do
                            end do
                         end do
                         mu_e(ielem,invAtoIJK(convertIJK(ii),convertIJK(jj),convertIJK(kk))) = aux1
                      end do
                   end do
                end do
              end do
              !$acc end parallel loop
      end subroutine smart_visc_spectral

       subroutine smart_visc_spectral_imex(nelem,npoin,npoin_w,connec,lpoin_w,Reta,Ngp,coord,dNgp,gpvol,wgp, &
                            gamma_gas,rho,u,csound,Tem,eta,helem,helem_k,Ml,mu_e,invAtoIJK,gmshAtoI,gmshAtoJ,gmshAtoK,mue_l)

              ! TODO: Compute element size h

              implicit none

              integer(4), intent(in)  :: nelem, npoin,npoin_w, connec(nelem,nnode),lpoin_w(npoin_w)
              real(rp),   intent(in)  :: Reta(npoin), Ngp(ngaus,nnode),gamma_gas
              real(rp),   intent(in)  :: rho(npoin), u(npoin,ndime),csound(npoin), Tem(npoin), eta(npoin),helem(nelem,nnode),helem_k(nelem),Ml(npoin)
              real(rp),   intent(out) :: mu_e(nelem,ngaus)
              real(rp),   intent(in)  :: coord(npoin,ndime), dNgp(ndime,nnode,ngaus), wgp(ngaus)
              real(rp),   intent(in)  :: gpvol(1,ngaus,nelem)
              integer(4), intent(in)  :: invAtoIJK(porder+1,porder+1,porder+1),gmshAtoI(nnode),gmshAtoJ(nnode),gmshAtoK(nnode)
              real(rp),intent(inout)  :: mue_l(nelem,nnode)
              integer(4)              :: ielem, inode,igaus,ipoin,npoin_w_g,idime,jdime
              real(rp)                :: R1, R2, Ve
              real(rp)                :: betae,mu,vol,vol2
              real(rp)                :: L3, aux1, aux2, aux3
              real(rp)                ::  maxRho, norm_r,norm, Rgas, maxV, maxC,maxRl,maxR
              real(8)                 :: maxEta_r,maxEta
              real(rp)                :: Je(ndime,ndime), maxJe, minJe,ced,magJe, M, ceM, fact_low_mach =1.0_rp
              integer(4)              :: ii,jj,kk,mm,nn,ll

             Rgas = nscbc_Rgas_inf

             if(flag_drop_c_in_envit) fact_low_mach = 0.0_rp

             !$acc kernels
             mue_l(:,:) = mu_e(:,:)
             !$acc end kernels

              call nvtxStartRange("Norrmallize Entropy")
              if(flag_normalise_entropy .eq. 1) then 

                  if(flag_high_mach) then
                     call nvtxStartRange("High Mach path")
                     
                     call nvtxStartRange("maxEta_r")               
                     maxRl = 100000.0_rp
                     !$acc parallel loop reduction(min:maxRl)
                     do ipoin = 1,npoin_w
                        maxRl = min(maxRl , rho(lpoin_w(ipoin)))
                     end do
                     !$acc end parallel loop
                     call nvtxEndRange

                     call nvtxStartRange("MPI_Allreduce | maxEta")
                     call MPI_Allreduce(maxRl,maxR,1,mpi_datatype_real,MPI_MIN,app_comm,mpi_err)
                     call nvtxEndRange
                     norm = maxR 
                     ce = ce_comp

                     call nvtxEndRange
                  else
                     call nvtxStartRange("Low Mach path")
                     
                     call nvtxStartRange("maxEta_r")
                     maxEta_r = 0.0d0

                     !$acc parallel loop reduction(+:maxEta_r)
                     do ipoin = 1,npoin_w
                        maxEta_r = maxEta_r + real(eta(lpoin_w(ipoin)),8)
                     end do
                     !$acc end parallel loop
                     call nvtxEndRange

                     call nvtxStartRange("MPI_Allreduce | maxEta & npoin_w_g")                     
                     call MPI_Allreduce(maxEta_r,maxEta,1,mpi_datatype_real8,MPI_SUM,MPI_COMM_WORLD,mpi_err)
                     call MPI_Allreduce(npoin_w,npoin_w_g,1,mpi_datatype_int,MPI_SUM,app_comm,mpi_err)
                     call nvtxEndRange

                     call nvtxStartRange("maxEta")                     
                     maxEta = maxEta/real(npoin_w_g,8)
                     norm_r = 0.0_rp
                     !$acc parallel loop reduction(max:norm_r)
                     do ipoin = 1,npoin_w
                        norm_r = max(norm_r, abs(eta(lpoin_w(ipoin))-real(maxEta,rp)))
                     end do
                     !$acc end parallel loop
                     call nvtxEndRange

                     call nvtxStartRange("MPI_Allreduce | norm")
                     call MPI_Allreduce(norm_r,norm,1,mpi_datatype_real,MPI_MAX,app_comm,mpi_err)
                     call nvtxEndRange
                     call nvtxEndRange
                  endif
              else        
                 norm = 1.0_rp
              end if
              call nvtxEndRange

              call nvtxStartRange("Compute mu_e")
              !$acc parallel loop gang
              do ielem = 1,nelem                
                ced = ce
                mu = 0.0_rp
                betae = 0.0_rp
                !$acc loop vector reduction(max:betae)
                do inode = 1,nnode
                   aux2 = sqrt(dot_product(u(connec(ielem,inode),:),u(connec(ielem,inode),:))) ! Velocity mag. at element node
                   aux3 = fact_low_mach*csound(connec(ielem,inode))     ! Speed of sound at node
                   aux1 = aux2+aux3
                   betae = max(betae,(rho(connec(ielem,inode))*helem_k(ielem))*(cmax/real(porder,rp))*aux1)
                end do
                !$acc loop vector
                do inode = 1,nnode
                   R1 = rho(connec(ielem,inode))*abs(Reta(connec(ielem,inode)))/norm
                   Ve = ced*R1*(helem_k(ielem)/real(porder,rp))**2
                   !mue_l(ielem,inode) = cglob*min(Ve,betae)                   
                   mu_e(ielem,inode) = cglob*min(Ve,betae)       
                end do
                !!$acc loop vector collapse(3)
                !do ii=1,porder+1
                !   do jj=1,porder+1
                !      do kk=1,porder+1
                !         aux1 = 0.00_rp
                !         !$acc loop seq
                !         do ll=-1,1
                !            !$acc loop seq
                !            do mm=-1,1
                !               !$acc loop seq
                !               do nn=-1,1
                !                  aux1 =   aux1 +  al_weights(ll)*am_weights(mm)*an_weights(nn)*mue_l(ielem,invAtoIJK(convertIJK(ii+ll),convertIJK(jj+mm),convertIJK(kk+nn)))
                !               end do
                !            end do
                !         end do
                !         mu_e(ielem,invAtoIJK(convertIJK(ii),convertIJK(jj),convertIJK(kk))) = aux1
                !      end do
                !   end do
                !  end do
              end do
              !$acc end parallel loop
              call nvtxEndRange
      end subroutine smart_visc_spectral_imex     


             subroutine smart_visc_spectral_imex2(nelem,npoin,npoin_w,connec,lpoin_w,Reta,Ngp,coord,dNgp,gpvol,wgp, &
                            gamma_gas,rho,u,csound,Tem,eta,helem,helem_k,invMl,mu_e,mu_en,invAtoIJK,gmshAtoI,gmshAtoJ,gmshAtoK,mue_l)

              ! TODO: Compute element size h

              implicit none

              integer(4), intent(in)  :: nelem, npoin,npoin_w, connec(nelem,nnode),lpoin_w(npoin_w)
              real(rp),   intent(in)  :: Reta(npoin), Ngp(ngaus,nnode),gamma_gas
              real(rp),   intent(in)  :: rho(npoin), u(npoin,ndime),csound(npoin), Tem(npoin), eta(npoin),helem(nelem,nnode),helem_k(nelem),invMl(npoin)
              real(rp),   intent(out) :: mu_e(nelem,ngaus),mu_en(npoin)
              real(rp),   intent(in)  :: coord(npoin,ndime), dNgp(ndime,nnode,ngaus), wgp(ngaus)
              real(rp),   intent(in)  :: gpvol(1,ngaus,nelem)
              integer(4), intent(in)  :: invAtoIJK(porder+1,porder+1,porder+1),gmshAtoI(nnode),gmshAtoJ(nnode),gmshAtoK(nnode)
              real(rp),intent(inout)  :: mue_l(nelem,nnode)
              integer(4)              :: ielem, inode,igaus,ipoin,npoin_w_g,idime,jdime
              real(rp)                :: R1, R2, Ve
              real(rp)                :: betae,mu,vol,vol2
              real(rp)                :: L3, aux1, aux2, aux3
              real(rp)                ::  maxRho, norm_r,norm, Rgas, maxV, maxC,maxRl,maxR
              real(8)                 :: maxEta_r,maxEta
              real(rp)                :: Je(ndime,ndime), maxJe, minJe,ced,magJe, M, ceM, fact_low_mach =1.0_rp
              integer(4)              :: ii,jj,kk,mm,nn,ll

             Rgas = nscbc_Rgas_inf

             if(flag_drop_c_in_envit) fact_low_mach = 0.0_rp

             !$acc kernels
             mue_l(:,:) = mu_e(:,:)
             mu_en(:) = 0.0_rp
             !$acc end kernels

              call nvtxStartRange("Norrmallize Entropy")
              if(flag_normalise_entropy .eq. 1) then 

                  if(flag_high_mach) then
                     call nvtxStartRange("High Mach path")
                     
                     call nvtxStartRange("maxEta_r")               
                     maxRl = 100000.0_rp
                     !$acc parallel loop reduction(min:maxRl)
                     do ipoin = 1,npoin_w
                        maxRl = min(maxRl , rho(lpoin_w(ipoin)))
                     end do
                     !$acc end parallel loop
                     call nvtxEndRange

                     call nvtxStartRange("MPI_Allreduce | maxEta")
                     call MPI_Allreduce(maxRl,maxR,1,mpi_datatype_real,MPI_MIN,app_comm,mpi_err)
                     call nvtxEndRange
                     norm = maxR 
                     ce = ce_comp

                     call nvtxEndRange
                  else
                     call nvtxStartRange("Low Mach path")
                     
                     call nvtxStartRange("maxEta_r")
                     maxEta_r = 0.0d0

                     !$acc parallel loop reduction(+:maxEta_r)
                     do ipoin = 1,npoin_w
                        maxEta_r = maxEta_r + real(eta(lpoin_w(ipoin)),8)
                     end do
                     !$acc end parallel loop
                     call nvtxEndRange

                     call nvtxStartRange("MPI_Allreduce | maxEta & npoin_w_g")                     
                     call MPI_Allreduce(maxEta_r,maxEta,1,mpi_datatype_real8,MPI_SUM,MPI_COMM_WORLD,mpi_err)
                     call MPI_Allreduce(npoin_w,npoin_w_g,1,mpi_datatype_int,MPI_SUM,app_comm,mpi_err)
                     call nvtxEndRange

                     call nvtxStartRange("maxEta")                     
                     maxEta = maxEta/real(npoin_w_g,8)
                     norm_r = 0.0_rp
                     !$acc parallel loop reduction(max:norm_r)
                     do ipoin = 1,npoin_w
                        norm_r = max(norm_r, abs(eta(lpoin_w(ipoin))-real(maxEta,rp)))
                     end do
                     !$acc end parallel loop
                     call nvtxEndRange

                     call nvtxStartRange("MPI_Allreduce | norm")
                     call MPI_Allreduce(norm_r,norm,1,mpi_datatype_real,MPI_MAX,app_comm,mpi_err)
                     call nvtxEndRange
                     call nvtxEndRange
                  endif
              else        
                 norm = 1.0_rp
              end if
              call nvtxEndRange

              call nvtxStartRange("Compute mu_e")
              !$acc parallel loop gang
              do ielem = 1,nelem                
                ced = ce
                mu = 0.0_rp
                betae = 0.0_rp
                !$acc loop vector reduction(max:betae)
                do inode = 1,nnode
                   aux2 = sqrt(dot_product(u(connec(ielem,inode),:),u(connec(ielem,inode),:))) ! Velocity mag. at element node
                   aux3 = fact_low_mach*csound(connec(ielem,inode))     ! Speed of sound at node
                   aux1 = aux2+aux3
                   betae = max(betae,(rho(connec(ielem,inode))*helem_k(ielem))*(cmax/real(porder,rp))*aux1)
                end do
                !$acc loop vector
                do inode = 1,nnode
                   R1 = rho(connec(ielem,inode))*abs(Reta(connec(ielem,inode)))/norm
                   Ve = ced*R1*(helem_k(ielem)/real(porder,rp))**2
                   !mue_l(ielem,inode) = cglob*min(Ve,betae)                   
                   mu_e(ielem,inode) = cglob*min(Ve,betae)       
                  !!$acc atomic update
                  !mu_en(connec(ielem,inode)) = mu_en(connec(ielem,inode))+ mu_e(ielem,inode)*gpvol(1,inode,ielem)
                  !!$acc end atomic
                end do
                !!$acc loop vector collapse(3)
                !do ii=1,porder+1
                !   do jj=1,porder+1
                !      do kk=1,porder+1
                !         aux1 = 0.00_rp
                !         !$acc loop seq
                !         do ll=-1,1
                !            !$acc loop seq
                !            do mm=-1,1
                !               !$acc loop seq
                !               do nn=-1,1
                !                  aux1 =   aux1 +  al_weights(ll)*am_weights(mm)*an_weights(nn)*mue_l(ielem,invAtoIJK(convertIJK(ii+ll),convertIJK(jj+mm),convertIJK(kk+nn)))
                !               end do
                !            end do
                !         end do
                !         mu_e(ielem,invAtoIJK(convertIJK(ii),convertIJK(jj),convertIJK(kk))) = aux1
                !      end do
                !   end do
                !  end do
              end do
              !$acc end parallel loop
              call nvtxEndRange
               !if(mpi_size.ge.2) then
               !   call mpi_halo_atomic_update_real(mu_en)
               !end if

               !call lumped_solver_scal_opt(npoin,npoin_w,lpoin_w,invMl,mu_en)
      end subroutine smart_visc_spectral_imex2

      subroutine entropy_visc_and_blend(nelem,npoin,npoin_w,connec,lpoin_w,Ngp,coord,dNgp,gpvol,wgp, &
                                          Reta,rho,u,divU,vorti,csound,helem,helem_k,invMl,mu_e,mu_en,invAtoIJK,gmshAtoI,gmshAtoJ,gmshAtoK,blend)

         

         implicit none

         integer(4), intent(in)  :: nelem, npoin,npoin_w, connec(nelem,nnode),lpoin_w(npoin_w)
         real(rp),   intent(in)  :: Ngp(ngaus,nnode),helem(nelem,nnode),Reta(npoin)
         real(rp),   intent(in)  :: rho(npoin), u(npoin,ndime),csound(npoin),helem_k(nelem),invMl(npoin),divU(npoin),vorti(npoin,ndime)
         real(rp),   intent(inout) :: mu_e(nelem,ngaus),mu_en(npoin),blend(npoin)
         real(rp),   intent(in)  :: coord(npoin,ndime), dNgp(ndime,nnode,ngaus), wgp(ngaus)
         real(rp),   intent(in)  :: gpvol(1,ngaus,nelem)
         integer(4), intent(in)  :: invAtoIJK(porder+1,porder+1,porder+1),gmshAtoI(nnode),gmshAtoJ(nnode),gmshAtoK(nnode)
         integer(4)              :: ielem, inode,igaus,ipoin,npoin_w_g,idime,jdime
         real(rp)                :: divUl,phi,aux2,aux3,phi2,betae,aux1, fact, maxblend,weight
         real(rp)                ::  maxRho, norm_r,norm, Rgas, maxV, maxC,maxRl,maxR
         real(rp)                :: R1, ced, mu, Ve


         if(memoryBlend .eqv. .true.) then
            memoryBlend = .false.
            allocate(aux_blend(npoin))
            !$acc enter data create(aux_blend(:))
         end if

         !$acc kernels
         mu_en(:) = 0.0_rp
         aux_blend(:) = 0.0_rp
         !$acc end kernels

         call nvtxStartRange("High Mach path")
                     
         call nvtxStartRange("maxEta_r")               
         maxRl = 100000.0_rp
         !$acc parallel loop reduction(min:maxRl)
         do ipoin = 1,npoin_w
            maxRl = min(maxRl , rho(lpoin_w(ipoin)))
         end do
         !$acc end parallel loop
         call nvtxEndRange

         call nvtxStartRange("MPI_Allreduce | maxEta")
         call MPI_Allreduce(maxRl,maxR,1,mpi_datatype_real,MPI_MIN,app_comm,mpi_err)
         call nvtxEndRange
         norm = maxR 
         ce = ce_comp
         call nvtxEndRange

         call nvtxStartRange("Compute mu_e")
         !$acc parallel loop gang
         do ielem = 1,nelem    
            ced = ce
            mu = 0.0_rp
            betae = 0.0_rp
            !$acc loop vector reduction(max:betae)
            do inode = 1,nnode
               aux2 = sqrt(dot_product(u(connec(ielem,inode),:),u(connec(ielem,inode),:))) ! Velocity mag. at element node
               aux3 = csound(connec(ielem,inode))     ! Speed of sound at node
               aux1 = aux2+aux3
               betae = max(betae,(rho(connec(ielem,inode))*helem_k(ielem))*(cmax/real(porder,rp))*aux1)
            end do

            !$acc loop vector 
            do inode = 1,nnode    
              R1 = rho(connec(ielem,inode))*abs(Reta(connec(ielem,inode)))/norm
              Ve = ced*R1*(helem_k(ielem)/real(porder,rp))**2

              divUl = divU(connec(ielem,inode))*invMl(connec(ielem,inode))
              aux2 = sqrt(dot_product(u(connec(ielem,inode),:),u(connec(ielem,inode),:))) ! Velocity mag. at element node
              aux3 = csound(connec(ielem,inode))
              aux1 = aux2+aux3
              betae = (rho(connec(ielem,inode))*helem_k(ielem))*(cmax/real(porder,rp))*aux1              
              phi  = min( (4.0_rp/3.0_rp)*(divUl**2)/(divUl**2 + dot_product(vorti(connec(ielem,inode),:),vorti(connec(ielem,inode),:)) + epsilon(nscbc_u_inf)) , 1.0_rp)
              phi2 = (divUl**2)/(divUl**2 + (1.0_rp*aux2/helem(ielem,inode))**2 + epsilon(nscbc_u_inf))
              mu_e(ielem,inode) = cglob*min(Ve,betae)*(1.0_rp-(max(phi, 0.0_rp)*phi2))*ducros_min_val
              !$acc atomic update
               mu_en(connec(ielem,inode)) = mu_en(connec(ielem,inode))+ mu_e(ielem,inode)*gpvol(1,inode,ielem)
              !$acc end atomic
               !$acc atomic update
               aux_blend(connec(ielem,inode)) = aux_blend(connec(ielem,inode))+ (max(phi, 0.0_rp)*phi2)*gpvol(1,inode,ielem)
              !$acc end atomic
           end do
         end do
         !$acc end parallel loop
         call nvtxEndRange

         call nvtxEndRange
         if(mpi_size.ge.2) then
            call mpi_halo_atomic_update_real(mu_en)
            call mpi_halo_atomic_update_real(aux_blend)
         end if

         call lumped_solver_scal_opt(npoin,npoin_w,lpoin_w,invMl,mu_en)
         call lumped_solver_scal_opt(npoin,npoin_w,lpoin_w,invMl,aux_blend)
         
         
         !$acc parallel loop gang
         do ielem = 1,nelem 
            maxblend = 0.0_rp
            weight = 0.0_rp

           !$acc loop vector reduction(+:maxblend,weight) 
            do inode = 1,nnode            
              maxblend= maxblend + aux_blend(connec(ielem,inode))*wgp(inode)
              weight = weight + wgp(inode)
           end do
            blend(ielem) = maxblend/weight
         end do
         !$acc end parallel loop

      end subroutine entropy_visc_and_blend   


      subroutine ducros_visc_limit(nelem,npoin,npoin_w,connec,lpoin_w,Ngp,coord,dNgp,gpvol,wgp, &
                                          rho,u,divU,vorti,csound,helem,helem_k,invMl,mu_e,mu_en,invAtoIJK,gmshAtoI,gmshAtoJ,gmshAtoK,mue_l)

         

         implicit none

         integer(4), intent(in)  :: nelem, npoin,npoin_w, connec(nelem,nnode),lpoin_w(npoin_w)
         real(rp),   intent(in)  :: Ngp(ngaus,nnode),helem(nelem,nnode)
         real(rp),   intent(in)  :: rho(npoin), u(npoin,ndime),csound(npoin),helem_k(nelem),invMl(npoin),divU(npoin),vorti(npoin,ndime)
         real(rp),   intent(inout) :: mu_e(nelem,ngaus),mu_en(npoin)
         real(rp),   intent(in)  :: coord(npoin,ndime), dNgp(ndime,nnode,ngaus), wgp(ngaus)
         real(rp),   intent(in)  :: gpvol(1,ngaus,nelem)
         integer(4), intent(in)  :: invAtoIJK(porder+1,porder+1,porder+1),gmshAtoI(nnode),gmshAtoJ(nnode),gmshAtoK(nnode)
         real(rp),intent(inout)  :: mue_l(nelem,nnode)
         integer(4)              :: ielem, inode,igaus,ipoin,npoin_w_g,idime,jdime
         real(rp)                :: divUl,phi,aux2,aux3,phi2,betae,aux1, fact


         !$acc kernels
         mu_en(:) = 0.0_rp
         !$acc end kernels

         call nvtxStartRange("Compute mu_e")
         !$acc parallel loop gang
         do ielem = 1,nelem 
           !$acc loop vector 
           do inode = 1,nnode            
              divUl = divU(connec(ielem,inode))*invMl(connec(ielem,inode))
              aux2 = sqrt(dot_product(u(connec(ielem,inode),:),u(connec(ielem,inode),:))) ! Velocity mag. at element node
              aux3 = csound(connec(ielem,inode))
              aux1 = aux2+aux3
              betae = (rho(connec(ielem,inode))*helem_k(ielem))*(cmax/real(porder,rp))*aux1              
              phi  = min( (4.0_rp/3.0_rp)*(divUl**2)/(divUl**2 + dot_product(vorti(connec(ielem,inode),:),vorti(connec(ielem,inode),:)) + epsilon(nscbc_u_inf)) , 1.0_rp)
              phi2 = (divUl**2)/(divUl**2 + (1.0_rp*aux2/helem(ielem,inode))**2 + epsilon(nscbc_u_inf))
              mu_e(ielem,inode) = mu_e(ielem,inode)*(1.0_rp-(max(phi, 0.0_rp)*phi2))
              mu_e(ielem,inode) = mu_e(ielem,inode)*ducros_min_val
              !$acc atomic update
               mu_en(connec(ielem,inode)) = mu_en(connec(ielem,inode))+ mu_e(ielem,inode)*gpvol(1,inode,ielem)
              !$acc end atomic
           end do
         end do
         !$acc end parallel loop
         call nvtxEndRange

         call nvtxEndRange
         if(mpi_size.ge.2) then
            call mpi_halo_atomic_update_real(mu_en)
         end if

         call lumped_solver_scal_opt(npoin,npoin_w,lpoin_w,invMl,mu_en)
         
      end subroutine ducros_visc_limit    

      subroutine ducros_blend(nelem,npoin,npoin_w,connec,lpoin_w,Ngp,coord,dNgp,gpvol,wgp, &
                                          rho,u,divU,vorti,csound,helem,helem_k,invMl,mu_e,invAtoIJK,gmshAtoI,gmshAtoJ,gmshAtoK,blend)

         

         implicit none

         integer(4), intent(in)  :: nelem, npoin,npoin_w, connec(nelem,nnode),lpoin_w(npoin_w)
         real(rp),   intent(in)  :: Ngp(ngaus,nnode),helem(nelem,nnode)
         real(rp),   intent(in)  :: rho(npoin), u(npoin,ndime),csound(npoin),helem_k(nelem),invMl(npoin),divU(npoin),vorti(npoin,ndime)
         real(rp),   intent(inout) :: mu_e(nelem,ngaus)
         real(rp),   intent(in)  :: coord(npoin,ndime), dNgp(ndime,nnode,ngaus), wgp(ngaus)
         real(rp),   intent(in)  :: gpvol(1,ngaus,nelem)
         integer(4), intent(in)  :: invAtoIJK(porder+1,porder+1,porder+1),gmshAtoI(nnode),gmshAtoJ(nnode),gmshAtoK(nnode)
         real(rp),intent(inout)  :: blend(nelem)
         integer(4)              :: ielem, inode,igaus,ipoin,npoin_w_g,idime,jdime
         real(rp)                :: divUl,phi,aux2,aux3,phi2,betae,aux1, fact, maxblend,weight

         if(memoryBlend .eqv. .true.) then
            memoryBlend = .false.
            allocate(aux_blend(npoin))
            !$acc enter data create(aux_blend(:))
         end if

         !$acc kernels
         aux_blend(:) = 0.0_rp
         !$acc end kernels

         call nvtxStartRange("Compute blend")
         !$acc parallel loop gang
         do ielem = 1,nelem 

           !$acc loop vector
           do inode = 1,nnode            
              divUl = divU(connec(ielem,inode))*invMl(connec(ielem,inode))
              aux2 = sqrt(dot_product(u(connec(ielem,inode),:),u(connec(ielem,inode),:))) ! Velocity mag. at element node
              aux3 = csound(connec(ielem,inode))
              aux1 = aux2+aux3
              betae = (rho(connec(ielem,inode))*helem_k(ielem))*(cmax/real(porder,rp))*aux1              
              phi  = min( (4.0_rp/3.0_rp)*(divUl**2)/(divUl**2 + dot_product(vorti(connec(ielem,inode),:),vorti(connec(ielem,inode),:)) + epsilon(nscbc_u_inf)) , 1.0_rp)
              phi2 = (divUl**2)/(divUl**2 + (1.0_rp*aux2/helem(ielem,inode))**2 + epsilon(nscbc_u_inf))
              !$acc atomic update
               aux_blend(connec(ielem,inode)) = aux_blend(connec(ielem,inode))+ (max(phi, 0.0_rp)*phi2)*gpvol(1,inode,ielem)
              !$acc end atomic
           end do
         end do
         !$acc end parallel loop
         call nvtxEndRange
         
         if(mpi_size.ge.2) then
            call mpi_halo_atomic_update_real(aux_blend)
         end if

         call lumped_solver_scal_opt(npoin,npoin_w,lpoin_w,invMl,aux_blend)

         !$acc parallel loop gang
         do ielem = 1,nelem 
            maxblend = 0.0_rp
            weight = 0.0_rp

           !$acc loop vector reduction(+:maxblend,weight) 
            do inode = 1,nnode            
              maxblend= maxblend + aux_blend(connec(ielem,inode))*wgp(inode)
              weight = weight + wgp(inode)
           end do
            blend(ielem) = maxblend/weight
         end do
         !$acc end parallel loop

      end subroutine ducros_blend

      subroutine entropy_blend(nelem,npoin,connec,Reta,blend)
         integer(4), intent(in)    :: nelem, npoin, connec(nelem,nnode)
         real(rp),   intent(in)    :: Reta(npoin)
         real(rp),   intent(inout) :: blend(nelem)

         integer(4) :: ielem, i
         real(rp)   :: eta_global_max, eta_global_max_l
         real(rp)   :: eta_avg_elem, eps, alpha, eta_c, x

         eps   = epsilon(1.0_rp)
         alpha = 40.0_rp    

         eta_global_max_l = 0.0_rp

         !$acc parallel loop reduction(max:eta_global_max_l)
         do i = 1, npoin
            eta_global_max_l = max(eta_global_max_l, abs(Reta(i)))
         end do

         call MPI_Allreduce(eta_global_max_l, eta_global_max, 1, mpi_datatype_real, MPI_MAX, app_comm, mpi_err)

         eta_c = 0.3_rp * eta_global_max 


         !$acc parallel loop gang
         do ielem = 1, nelem
            eta_avg_elem = 0.0_rp
            !$acc loop vector reduction(+:eta_avg_elem)
            do i = 1, nnode
               eta_avg_elem = eta_avg_elem + abs(Reta(connec(ielem,i)))
            end do
            eta_avg_elem = eta_avg_elem / real(nnode, rp)

            ! Normalizar y aplicar función tipo switch
            x = eta_avg_elem / (eta_global_max + eps)
            blend(ielem) = 1.0_rp / (1.0_rp + exp(-alpha * (x - eta_c)))
         end do
         !$acc end parallel loop 
      end subroutine entropy_blend

      subroutine larsson_visc_limit(nelem,npoin,npoin_w,connec,lpoin_w,Ngp,coord,dNgp,gpvol,wgp, &
                                          rho,u,divU,vorti,csound,helem_k,Ml,mu_e,invAtoIJK,gmshAtoI,gmshAtoJ,gmshAtoK,mue_l)

         

         implicit none

         integer(4), intent(in)  :: nelem, npoin,npoin_w, connec(nelem,nnode),lpoin_w(npoin_w)
         real(rp),   intent(in)  :: Ngp(ngaus,nnode)
         real(rp),   intent(in)  :: rho(npoin), u(npoin,ndime),csound(npoin),helem_k(nelem),Ml(npoin),divU(npoin),vorti(npoin,ndime)
         real(rp),   intent(inout) :: mu_e(nelem,ngaus)
         real(rp),   intent(in)  :: coord(npoin,ndime), dNgp(ndime,nnode,ngaus), wgp(ngaus)
         real(rp),   intent(in)  :: gpvol(1,ngaus,nelem)
         integer(4), intent(in)  :: invAtoIJK(porder+1,porder+1,porder+1),gmshAtoI(nnode),gmshAtoJ(nnode),gmshAtoK(nnode)
         real(rp),intent(inout)  :: mue_l(nelem,nnode)
         integer(4)              :: ielem, inode,igaus,ipoin,npoin_w_g,idime,jdime
         real(rp)                :: divUl,phi


         call nvtxStartRange("Compute mu_e")
         !$acc parallel loop gang
         do ielem = 1,nelem 
           !$acc loop vector 
           do inode = 1,nnode            
              divUl = divU(connec(ielem,inode))/Ml(connec(ielem,inode))
              phi = abs(divUl)/max(1.0_rp*sqrt(dot_product(vorti(connec(ielem,inode),:),vorti(connec(ielem,inode),:))),0.01_rp*csound(connec(ielem,inode))/(Ml(connec(ielem,inode))**0.333_rp))
              if(phi .lt. 1.0_rp) then
               phi = 0_rp
              else
               phi = 1.0_rp
              endif
               mu_e(ielem,inode) = mu_e(ielem,inode)*phi
              !end if
           end do
         end do
         !$acc end parallel loop
         call nvtxEndRange
         
      end subroutine larsson_visc_limit    

      subroutine larsson_visc_spectral_imex(nelem,npoin,npoin_w,connec,lpoin_w,Ngp,coord,dNgp,gpvol,wgp, &
                                          rho,u,divU,vorti,csound,helem_k,Ml,mu_e,invAtoIJK,gmshAtoI,gmshAtoJ,gmshAtoK,mue_l)

         

         implicit none

         integer(4), intent(in)  :: nelem, npoin,npoin_w, connec(nelem,nnode),lpoin_w(npoin_w)
         real(rp),   intent(in)  :: Ngp(ngaus,nnode)
         real(rp),   intent(in)  :: rho(npoin), u(npoin,ndime),csound(npoin),helem_k(nelem),Ml(npoin),divU(npoin),vorti(npoin,ndime)
         real(rp),   intent(out) :: mu_e(nelem,ngaus)
         real(rp),   intent(in)  :: coord(npoin,ndime), dNgp(ndime,nnode,ngaus), wgp(ngaus)
         real(rp),   intent(in)  :: gpvol(1,ngaus,nelem)
         integer(4), intent(in)  :: invAtoIJK(porder+1,porder+1,porder+1),gmshAtoI(nnode),gmshAtoJ(nnode),gmshAtoK(nnode)
         real(rp),intent(inout)  :: mue_l(nelem,nnode)
         integer(4)              :: ielem, inode,igaus,ipoin,npoin_w_g,idime,jdime
         real(rp)                :: R1, R2, Ve
         real(rp)                :: betae,mu,vol,vol2
         real(rp)                :: L3, aux1, aux2, aux3
         real(rp)                ::  maxRho, norm_r,norm, Rgas, maxV, maxC,maxRl,maxR
         real(8)                 :: maxEta_r,maxEta,phi
         real(rp)                :: Je(ndime,ndime), maxJe, minJe,ced,magJe, M, ceM, fact_low_mach =1.0_rp,divUl
         integer(4)              :: ii,jj,kk,mm,nn,ll


         call nvtxStartRange("Compute mu_e")
         !$acc parallel loop gang
         do ielem = 1,nelem           
           mu = 0.0_rp
           betae = 0.0_rp
           !$acc loop vector 
           do inode = 1,nnode
              aux2 = sqrt(dot_product(u(connec(ielem,inode),:),u(connec(ielem,inode),:))) ! Velocity mag. at element node
              aux3 = csound(connec(ielem,inode))
              aux1 = aux2+aux3
              betae = (rho(connec(ielem,inode))*helem_k(ielem))*(cmax/real(porder,rp))*aux1
              
              divUl = divU(connec(ielem,inode))/Ml(connec(ielem,inode))

              phi = abs(divUl)/max(0.1_rp*sqrt(dot_product(vorti(connec(ielem,inode),:),vorti(connec(ielem,inode),:))),0.01_rp*aux3/(Ml(connec(ielem,inode))**0.333_rp))
              if(phi .lt. 1.0_rp) then
               phi = 0_rp
              else
               phi = 1.0_rp
              endif
             mu_e(ielem,inode) = betae*phi
           end do           
         end do
         !$acc end parallel loop
         call nvtxEndRange
         
      end subroutine larsson_visc_spectral_imex    


      subroutine thermo_entropy(npoin,npoin_w,lpoin_w,gamma_gas, rho,pr,u,eta,feta)
         
         implicit none

         integer(4), intent(in)     :: npoin,npoin_w,lpoin_w(npoin_w)
         real(rp),   intent(in)     :: rho(npoin), pr(npoin),gamma_gas,u(npoin,ndime)
         real(rp),   intent(inout)  :: eta(npoin,2)         
         real(rp),   intent(inout)  :: feta(npoin,ndime)         
         integer(4)              :: ipoin,idime
         
         !$acc parallel loop
         do ipoin = 1,npoin_w
            eta(lpoin_w(ipoin),1) = eta(lpoin_w(ipoin),2)
            eta(lpoin_w(ipoin),2) = (rho(lpoin_w(ipoin))/(gamma_gas-1.0_rp))* &
               log(max(pr(lpoin_w(ipoin))/nscbc_p_inf,epsilon(nscbc_p_inf))/((rho(lpoin_w(ipoin))/nscbc_rho_inf)**gamma_gas))
            !$acc loop seq
            do idime = 1,ndime
               feta(lpoin_w(ipoin),idime)  = u(lpoin_w(ipoin),idime)*eta(lpoin_w(ipoin),1)
            end do
         end do
         !$acc end parallel loop
         
      end subroutine thermo_entropy          

 
      subroutine mach_entropy(npoin,npoin_w,lpoin_w, rho,mach,csound,u,eta,feta)
         
         implicit none

         integer(4), intent(in)     :: npoin,npoin_w,lpoin_w(npoin_w)
         real(rp),   intent(in)     :: rho(npoin), mach(npoin), csound(npoin),u(npoin,ndime)
         real(rp),   intent(inout)  :: eta(npoin,2)         
         real(rp),   intent(inout)  :: feta(npoin,ndime)         
         integer(4)              :: ipoin,idime
         
         !$acc parallel loop
         do ipoin = 1,npoin_w
            eta(lpoin_w(ipoin),1) = eta(lpoin_w(ipoin),2)
            eta(lpoin_w(ipoin),2) = rho(lpoin_w(ipoin))*mach(lpoin_w(ipoin))
            !$acc loop seq
            do idime = 1,ndime
               feta(lpoin_w(ipoin),idime)  = u(lpoin_w(ipoin),idime)*eta(lpoin_w(ipoin),1)
            end do
         end do
         !$acc end parallel loop
         
      end subroutine mach_entropy       

end module mod_entropy_viscosity
