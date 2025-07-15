module jacobian_oper

	use mod_numerical_params

	contains

		subroutine elem_jacobianFSP(nelem,npoin,connec,coord,dNgp,dlxigp_ip, invAtoIJK, gmshAtoI, gmshAtoJ, gmshAtoK, wgp,gpvol,He,HeJ)

			! Computes the Jacobian transformation of an element, its determinant and
			! inverse, for all Gauss points. Valid for 2D and 3D elements.
			!3D uses cofactor method to obtain the inverse. Dependent on element coordinates and isopar. derivatives.

			implicit none

			integer(4),intent(in) :: nelem, npoin
			integer(4),intent(in) :: connec(nelem,nnode)
			integer(4),intent(in) :: invAtoIJK(porder+1,porder+1,porder+1),gmshAtoI(nnode), gmshAtoJ(nnode), gmshAtoK(nnode) 
			real(rp),intent(in)   :: coord(npoin,ndime), dNgp(ndime,nnode,ngaus), dlxigp_ip(ngaus,ndime,porder+1), wgp(ngaus)
			real(rp),intent(out)  :: gpvol(1,ngaus,nelem), He(ndime,ndime,ngaus,nelem), HeJ(ndime,ndime,ngaus,nelem)
			integer(4)            :: idime, jdime, inode, ielem, igaus, iElemG, ii, iigaus, isoI, isoJ, isoK, m, l
			real(8)               :: Je(ndime,ndime,ngaus),a(9),b(9),dot_prod

			!
			! Initialize He and gpvol
			!
			!$acc kernels
			He(:,:,:,:) = 0.0_rp
			HeJ(:,:,:,:) = 0.0_rp
			gpvol(:,:,:) = 0.0_rp
			!$acc end kernels

			!
			! Loop over elements
			!
			!$acc parallel loop gang private(Je,a,b,dot_prod)
			do ielem = 1,nelem
				!
				! Loop over Gauss points
				!
				!$acc loop seq
				do igaus = 1,ngaus
					!
					! Compute Je at each GP for each elem
					!
					!$acc loop vector collapse(2)
					do idime = 1,ndime
						do jdime = 1,ndime
							Je(idime,jdime,igaus) = 0.0d0
						end do
					end do
					!$acc loop vector collapse(2)
					do idime = 1,ndime
						do jdime = 1,ndime
						 	dot_prod = 0.0d0
						 	do inode = 1,nnode
						 		dot_prod = dot_prod + (dNgp(idime,inode,igaus)*coord(connec(ielem,inode),jdime))
						 	end do
						 	Je(idime,jdime,igaus) = Je(idime,jdime,igaus)+dot_prod
						end do
					end do
					!
					! Compute inverse Jacobian He and gpvol = wgp*detJe
					!
					if (ndime == 2) then
						gpvol(1,igaus,ielem) = Je(1,1,igaus)*Je(2,2,igaus)-Je(2,1,igaus)*Je(1,2,igaus)
						He(1,1,igaus,ielem) = Je(2,2,igaus)
						He(2,2,igaus,ielem) = Je(1,1,igaus)
						He(1,2,igaus,ielem) = -Je(1,2,igaus)
						He(2,1,igaus,ielem) = -Je(2,1,igaus)
						!$acc loop vector collapse(2)
						do idime = 1,ndime
							do jdime = 1,ndime
								He(idime,jdime,igaus,ielem) = (1.0_rp/gpvol(1,igaus,ielem))*He(idime,jdime,igaus,ielem)
							end do
						end do
						gpvol(1,igaus,ielem) = wgp(igaus)*gpvol(1,igaus,ielem)
					else if (ndime == 3) then
						gpvol(1,igaus,ielem) = (Je(1,1,igaus)*Je(2,2,igaus)*Je(3,3,igaus)+ &
							Je(1,2,igaus)*Je(2,3,igaus)*Je(3,1,igaus)+Je(1,3,igaus)*Je(2,1,igaus)*Je(3,2,igaus)-Je(3,1,igaus)*Je(2,2,igaus)*Je(1,3,igaus)- &
							Je(3,2,igaus)*Je(2,3,igaus)*Je(1,1,igaus)-Je(3,3,igaus)*Je(2,1,igaus)*Je(1,2,igaus))
					end if ! (ndime == 3) 
				end do !igaus = 1, ngaus

				if (ndime == 3) then
					!$acc loop seq
					do igaus = 1, ngaus
						! Compute He*J (the matrix of contravariant vectors scaled with the Jacobian) using
						! the invariant curl form. See:
						! * Kopriva, David A. "Metric identities and the discontinuous spectral element method on 
						!	curvilinear meshes". Journal of Scientific Computing (2006)
						! Based on Trixi.jl's implementation.
						!
						!  Jaⁱₙ = 0.5 * ( ∇ × (Xₘ ∇ Xₗ - Xₗ ∇ Xₘ) )ᵢ  where (n, m, l) cyclic and ∇ = (∂/∂ξ, ∂/∂η, ∂/∂ζ)ᵀ
						isoI = gmshAtoI(igaus) 
						isoJ = gmshAtoJ(igaus) 
						isoK = gmshAtoK(igaus) 
						!$acc loop seq
						do idime=1, ndime
							m = modulo(idime, 3)+1
    						l = modulo(idime + 1, 3) + 1
							
							! Calculate Ja¹ₙ = 0.5 * [ (Xₘ Xₗ_ζ - Xₗ Xₘ_ζ)_η - (Xₘ Xₗ_η - Xₗ Xₘ_η)_ζ ]
							! -------

							! First summand 0.5 * (Xₘ Xₗ_ζ - Xₗ Xₘ_ζ)_η
							dot_prod = 0.0_rp
							!$acc loop seq
							do ii=1, porder+1
								iigaus = invAtoIJK(IsoI, ii, isoK)

								dot_prod = dot_prod + &
										   0.5_rp * dlxigp_ip(igaus, 2, ii) * &
										   (coord(connec(ielem,iigaus), m) * &
											Je(3, l, iigaus) - &
											coord(connec(ielem,iigaus), l) * &
											Je(3, m, iigaus))
							end do
							HeJ(idime, 1, igaus, ielem) = HeJ(idime, 1, igaus, ielem) + dot_prod

							! Second summand -0.5 * (Xₘ Xₗ_η - Xₗ Xₘ_η)_ζ
							dot_prod = 0.0_rp
							!$acc loop seq
							do ii=1, porder+1
								iigaus = invAtoIJK(IsoI, IsoJ, ii)

								dot_prod = dot_prod + &
										   0.5_rp * dlxigp_ip(igaus, 3, ii) * &
										   (coord(connec(ielem,iigaus), m) * &
											Je(2, l, iigaus) - &
											coord(connec(ielem,iigaus), l) * &
											Je(2, m, iigaus))
							end do
							HeJ(idime, 1, igaus, ielem) = HeJ(idime, 1, igaus, ielem) - dot_prod

							! Calculate Ja²ₙ = 0.5 * [ (Xₘ Xₗ_ξ - Xₗ Xₘ_ξ)_ζ - (Xₘ Xₗ_ζ - Xₗ Xₘ_ζ)_ξ ]
							! -------

							! First summand 0.5 * (Xₘ Xₗ_ξ - Xₗ Xₘ_ξ)_ζ
							dot_prod = 0.0_rp
							!$acc loop seq
							do ii=1, porder+1
								iigaus = invAtoIJK(IsoI, IsoJ, ii)

								dot_prod = dot_prod + &
										   0.5_rp * dlxigp_ip(igaus, 3, ii) * &
										   (coord(connec(ielem,iigaus), m) * &
											Je(1, l, iigaus) - &
											coord(connec(ielem,iigaus), l) * &
											Je(1, m, iigaus))
							end do
							HeJ(idime, 2, igaus, ielem) = HeJ(idime, 2, igaus, ielem) + dot_prod

							! Second summand -0.5 * (Xₘ Xₗ_ζ - Xₗ Xₘ_ζ)_ξ
							dot_prod = 0.0_rp
							!$acc loop seq
							do ii=1, porder+1
								iigaus = invAtoIJK(ii, IsoJ, IsoK)
								
								dot_prod = dot_prod + &
										   0.5_rp * dlxigp_ip(igaus, 1, ii) * &
										   (coord(connec(ielem,iigaus), m) * &
											Je(3, l, iigaus) - &
											coord(connec(ielem,iigaus), l) * &
											Je(3, m, iigaus))
							end do
							HeJ(idime, 2, igaus, ielem) = HeJ(idime, 2, igaus, ielem) - dot_prod

							! Calculate Ja³ₙ = 0.5 * [ (Xₘ Xₗ_η - Xₗ Xₘ_η)_ξ - (Xₘ Xₗ_ξ - Xₗ Xₘ_ξ)_η ]
							! -------

							! First summand 0.5 * (Xₘ Xₗ_η - Xₗ Xₘ_η)_ξ
							dot_prod = 0.0_rp
							!$acc loop seq
							do ii=1, porder+1
								iigaus = invAtoIJK(ii, IsoJ, IsoK)

								dot_prod = dot_prod + &
									       0.5_rp * dlxigp_ip(igaus, 1, ii) * &
										   (coord(connec(ielem,iigaus), m) * &
											Je(2, l, iigaus) - &
											coord(connec(ielem,iigaus), l) * &
											Je(2, m, iigaus))
							end do
							HeJ(idime, 3, igaus, ielem) = HeJ(idime, 3, igaus, ielem) + dot_prod

							! Second summand -0.5 * (Xₘ Xₗ_ξ - Xₗ Xₘ_ξ)_η
							dot_prod = 0.0_rp
							!$acc loop seq
							do ii=1, porder+1
								iigaus = invAtoIJK(IsoI, ii, IsoK)

								dot_prod = dot_prod + &
										   0.5_rp * dlxigp_ip(igaus, 2, ii) * &
										   (coord(connec(ielem,iigaus), m) * &
											Je(1, l, iigaus) - &
											coord(connec(ielem,iigaus), l) * &
											Je(1, m, iigaus))
							end do
							HeJ(idime, 3, igaus, ielem) = HeJ(idime, 3, igaus, ielem) - dot_prod
						end do ! idime=1, ndime
					end do !igaus = 1, ngaus

					!$acc loop seq
					do igaus = 1, ngaus
						He(1,1,igaus,ielem) = HeJ(1,1,igaus,ielem)/gpvol(1,igaus,ielem)
						He(1,2,igaus,ielem) = HeJ(1,2,igaus,ielem)/gpvol(1,igaus,ielem)
						He(1,3,igaus,ielem) = HeJ(1,3,igaus,ielem)/gpvol(1,igaus,ielem)
						He(2,1,igaus,ielem) = HeJ(2,1,igaus,ielem)/gpvol(1,igaus,ielem)
						He(2,2,igaus,ielem) = HeJ(2,2,igaus,ielem)/gpvol(1,igaus,ielem)
						He(2,3,igaus,ielem) = HeJ(2,3,igaus,ielem)/gpvol(1,igaus,ielem)
						He(3,1,igaus,ielem) = HeJ(3,1,igaus,ielem)/gpvol(1,igaus,ielem)
						He(3,2,igaus,ielem) = HeJ(3,2,igaus,ielem)/gpvol(1,igaus,ielem)
						He(3,3,igaus,ielem) = HeJ(3,3,igaus,ielem)/gpvol(1,igaus,ielem)
						gpvol(1,igaus,ielem) = wgp(igaus)*gpvol(1,igaus,ielem)		
					end do
				end if ! (ndime == 3) 
				
			end do
			!$acc end parallel loop

		end subroutine

				subroutine elem_jacobian(nelem,npoin,connec,coord,dNgp,dlxigp_ip, invAtoIJK, gmshAtoI, gmshAtoJ, gmshAtoK, wgp,gpvol,He,HeJ)

			! Computes the Jacobian transformation of an element, its determinant and
			! inverse, for all Gauss points. Valid for 2D and 3D elements.
			!3D uses cofactor method to obtain the inverse. Dependent on element coordinates and isopar. derivatives.

			implicit none
			
			integer(4),intent(in) :: nelem, npoin
			integer(4),intent(in) :: connec(nelem,nnode)
			integer(4),intent(in) :: invAtoIJK(porder+1,porder+1,porder+1),gmshAtoI(nnode), gmshAtoJ(nnode), gmshAtoK(nnode) 
			real(rp),intent(in)   :: coord(npoin,ndime), dNgp(ndime,nnode,ngaus), dlxigp_ip(ngaus,ndime,porder+1), wgp(ngaus)
			real(rp),intent(out)  :: gpvol(1,ngaus,nelem), He(ndime,ndime,ngaus,nelem), HeJ(ndime,ndime,ngaus,nelem)
			integer(4)            :: idime, jdime, inode, ielem, igaus, iElemG
			real(8)               :: Je(ndime,ndime),a(9),b(9),dot_prod

			!
			! Initialize He and gpvol
			!
			!$acc kernels
			He(:,:,:,:) = 0.0_rp
			HeJ(:,:,:,:) = 0.0_rp
			gpvol(:,:,:) = 0.0_rp
			!$acc end kernels

			!
			! Loop over elements
			!
			!$acc parallel loop gang private(Je,a,b,dot_prod)
			do ielem = 1,nelem
				!
				! Loop over Gauss points
				!
				!$acc loop seq
				do igaus = 1,ngaus
					!
					! Compute Je at each GP for each elem
					!
					!$acc loop vector collapse(2)
					do idime = 1,ndime
						do jdime = 1,ndime
							Je(idime,jdime) = 0.0d0
						end do
					end do
					!$acc loop vector collapse(2)
					do idime = 1,ndime
						do jdime = 1,ndime
						 	dot_prod = 0.0d0
						 	do inode = 1,nnode
						 		dot_prod = dot_prod + (dNgp(idime,inode,igaus)*coord(connec(ielem,inode),jdime))
						 	end do
						 	Je(idime,jdime) = Je(idime,jdime)+dot_prod
						end do
					end do
					!
					! Compute inverse Jacobian He and gpvol = wgp*detJe
					!
					if (ndime == 2) then
						gpvol(1,igaus,ielem) = Je(1,1)*Je(2,2)-Je(2,1)*Je(1,2)
						He(1,1,igaus,ielem) = Je(2,2)
						He(2,2,igaus,ielem) = Je(1,1)
						He(1,2,igaus,ielem) = -Je(1,2)
						He(2,1,igaus,ielem) = -Je(2,1)
						!$acc loop vector collapse(2)
						do idime = 1,ndime
						do jdime = 1,ndime
							He(idime,jdime,igaus,ielem) = (1.0_rp/gpvol(1,igaus,ielem))*He(idime,jdime,igaus,ielem)
						end do
						end do
						gpvol(1,igaus,ielem) = wgp(igaus)*gpvol(1,igaus,ielem)
					else if (ndime == 3) then
						gpvol(1,igaus,ielem) = (Je(1,1)*Je(2,2)*Je(3,3)+ &
							Je(1,2)*Je(2,3)*Je(3,1)+Je(1,3)*Je(2,1)*Je(3,2)-Je(3,1)*Je(2,2)*Je(1,3)- &
							Je(3,2)*Je(2,3)*Je(1,1)-Je(3,3)*Je(2,1)*Je(1,2))
						!
						! Minors for inverse
						!
						a(1) = Je(2,2)*Je(3,3)-Je(3,2)*Je(2,3)
						a(2) = Je(2,1)*Je(3,3)-Je(3,1)*Je(2,3)
						a(3) = Je(2,1)*Je(3,2)-Je(3,1)*Je(2,2)
						a(4) = Je(1,2)*Je(3,3)-Je(3,2)*Je(1,3)
						a(5) = Je(1,1)*Je(3,3)-Je(3,1)*Je(1,3)
						a(6) = Je(1,1)*Je(3,2)-Je(3,1)*Je(1,2)
						a(7) = Je(1,2)*Je(2,3)-Je(2,2)*Je(1,3)
						a(8) = Je(1,1)*Je(2,3)-Je(2,1)*Je(1,3)
						a(9) = Je(1,1)*Je(2,2)-Je(2,1)*Je(1,2)

						!
						! Sign changes
						!
						a(2) = -a(2)
						a(4) = -a(4)
						a(6) = -a(6)
						a(8) = -a(8)

						!
						! Transpose a into b
						!
						!$acc loop seq
						do idime = 1,9
						b(idime) = a(idime)
						end do
						b(2) = a(4)
						b(3) = a(7)
						b(4) = a(2)
						b(6) = a(8)
						b(7) = a(3)
						b(8) = a(6)

						!
						! Divide by detJe
						!
						!$acc loop seq
						do idime = 1,9
						b(idime) = (1.0_rp/gpvol(1,igaus,ielem))*b(idime)
						end do

						!
						! Organize into inverse
						!
						He(1,1,igaus,ielem) = b(1)
						He(1,2,igaus,ielem) = b(2)
						He(1,3,igaus,ielem) = b(3)
						He(2,1,igaus,ielem) = b(4)
						He(2,2,igaus,ielem) = b(5)
						He(2,3,igaus,ielem) = b(6)
						He(3,1,igaus,ielem) = b(7)
						He(3,2,igaus,ielem) = b(8)
						He(3,3,igaus,ielem) = b(9)

						HeJ(1,1,igaus,ielem) = He(1,1,igaus,ielem)*gpvol(1,igaus,ielem)
						HeJ(1,2,igaus,ielem) = He(1,2,igaus,ielem)*gpvol(1,igaus,ielem)
						HeJ(1,3,igaus,ielem) = He(1,3,igaus,ielem)*gpvol(1,igaus,ielem)
						HeJ(2,1,igaus,ielem) = He(2,1,igaus,ielem)*gpvol(1,igaus,ielem)
						HeJ(2,2,igaus,ielem) = He(2,2,igaus,ielem)*gpvol(1,igaus,ielem)
						HeJ(2,3,igaus,ielem) = He(2,3,igaus,ielem)*gpvol(1,igaus,ielem)
						HeJ(3,1,igaus,ielem) = He(3,1,igaus,ielem)*gpvol(1,igaus,ielem)
						HeJ(3,2,igaus,ielem) = He(3,2,igaus,ielem)*gpvol(1,igaus,ielem)
						HeJ(3,3,igaus,ielem) = He(3,3,igaus,ielem)*gpvol(1,igaus,ielem)

						gpvol(1,igaus,ielem) = wgp(igaus)*gpvol(1,igaus,ielem)
					end if
				end do
			end do
			!$acc end parallel loop

		end subroutine


		subroutine compute_jacobian(mnnode,mngaus,nelem,npoin,ielem,igaus,dNgp,wigp,coord,connec,Je,gpvol)
			implicit none

			integer(4), intent(in) :: mnnode,mngaus,ielem,igaus,npoin,nelem
			integer(4), intent(in) :: connec(nelem,mnnode)
			real(8), intent(in)  :: wigp,coord(npoin,ndime),dNgp(ndime,mnnode,mngaus)
			real(8), intent(out) :: Je(ndime,ndime),gpvol
			integer(4) :: idime,jdime
			
			Je(:,:) = 0.0_rp
			do idime = 1,ndime
			    do jdime = 1,ndime
			        Je(idime,jdime) = dot_product(dNgp(idime,:,igaus),coord(connec(ielem,:),jdime))
				end do
			end do
			gpvol = wigp*(Je(1,1)*Je(2,2)*Je(3,3)+Je(1,2)*Je(2,3)*Je(3,1)+Je(1,3)*Je(2,1)*Je(3,2)-Je(3,1)*Je(2,2)*Je(1,3)-Je(3,2)*Je(2,3)*Je(1,1)-Je(3,3)*Je(2,1)*Je(1,2))

		end subroutine compute_jacobian

end module jacobian_oper
