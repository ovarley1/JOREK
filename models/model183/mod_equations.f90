module mod_equations
  use mod_semianalytical
  use mod_parameters
  use data_structure, only: nbthreads
  implicit none
  
  type type_thread_eq

    ! Indices in eq array: variable index (see algexpr's below), R derivative order, z derivative order, phi derivative order,
    !   separation of terms with covariant phi derivatives in test function and unknown (FFT)
    real*8, dimension(:,:,:,:,:), allocatable :: eq
  end type type_thread_eq
  
  ! Indices
  integer, parameter  :: var_dPsi          = n_var+var_Psi
  integer, parameter  :: var_dPhi          = n_var+var_Phi
  integer, parameter  :: var_dzj           = n_var+var_zj
  integer, parameter  :: var_dw            = n_var+var_w
  integer, parameter  :: var_drho          = n_var+var_rho
  integer, parameter  :: var_dT            = n_var+var_T
  integer, parameter  :: var_dvpar         = n_var+var_vpar
  integer, parameter  :: var_dTi           = n_var+var_Ti
  integer, parameter  :: var_dTe           = n_var+var_Te
  integer, parameter  :: var_v             = 2*n_var+1
  integer, parameter  :: var_varStar       = 2*n_var+2
  integer, parameter  :: var_varStar_pol   = 2*n_var+3
  integer, parameter  :: var_chi           = 2*n_var+4
  integer, parameter  :: var_R             = 2*n_var+5
  integer, parameter  :: var_rho_equil     = 2*n_var+6
  integer, parameter  :: var_T_equil       = 2*n_var+7
  integer, parameter  :: var_Ti_equil      = 2*n_var+8
  integer, parameter  :: var_Te_equil      = 2*n_var+9
  integer, parameter  :: var_D_perp        = 2*n_var+10
  integer, parameter  :: var_S_rho         = 2*n_var+11
  integer, parameter  :: var_D_par         = 2*n_var+12
  integer, parameter  :: var_S_j           = 2*n_var+13
  integer, parameter  :: var_eta           = 2*n_var+14
  integer, parameter  :: var_deta_dT       = 2*n_var+15
  integer, parameter  :: var_visco         = 2*n_var+16
  integer, parameter  :: var_dvisco_dT     = 2*n_var+17
  integer, parameter  :: var_k_perp        = 2*n_var+18
  integer, parameter  :: var_k_perp_i      = 2*n_var+19
  integer, parameter  :: var_k_perp_e      = 2*n_var+20
  integer, parameter  :: var_S_e           = 2*n_var+21
  integer, parameter  :: var_S_e_i         = 2*n_var+22
  integer, parameter  :: var_S_e_e         = 2*n_var+23
  integer, parameter  :: var_S_phi_pol     = 2*n_var+24
  integer, parameter  :: var_Phi_pol       = 2*n_var+25
  integer, parameter  :: var_k_par         = 2*n_var+26
  integer, parameter  :: var_k_par_i       = 2*n_var+27
  integer, parameter  :: var_k_par_e       = 2*n_var+28
  integer, parameter  :: var_dk_par_dT     = 2*n_var+29
  integer, parameter  :: var_dk_par_dT_i   = 2*n_var+30
  integer, parameter  :: var_dk_par_dT_e   = 2*n_var+31
  integer, parameter  :: var_dTe_i         = 2*n_var+32
  integer, parameter  :: var_ddTe_i_dT_i   = 2*n_var+33
  integer, parameter  :: var_ddTe_i_dT_e   = 2*n_var+34
  integer, parameter  :: var_ddTe_i_drho   = 2*n_var+35
  integer, parameter  :: var_Bv2           = 2*n_var+36
  integer, parameter  :: var_B2            = 2*n_var+37
  integer, parameter  :: var_zero          = 2*n_var+38
  integer, parameter  :: var_rho0_corr     = 2*n_var+39
  integer, parameter  :: var_drho0_corr_dn = 2*n_var+40

  ! Variables at current time step
  type(algexpr), parameter, private :: Psi0       = algexpr(basic=.true.,var=var_Psi)
  type(algexpr), parameter, private :: Phi0       = algexpr(basic=.true.,var=var_Phi)
  type(algexpr), parameter, private :: zj0        = algexpr(basic=.true.,var=var_zj)
  type(algexpr), parameter, private :: w0         = algexpr(basic=.true.,var=var_w)
  type(algexpr), parameter, private :: rho0       = algexpr(basic=.true.,var=var_rho)
  type(algexpr), parameter, private :: T0         = algexpr(basic=.true.,var=var_T)
#if WITH_Vpar
  type(algexpr), parameter, private :: vpar0      = algexpr(basic=.true.,var=var_vpar)
#else
  type(algexpr), parameter, private :: vpar0      = algexpr(basic=.true., var=var_zero)
#endif
  type(algexpr), parameter, private :: T0_i       = algexpr(basic=.true.,var=var_Ti)
  type(algexpr), parameter, private :: T0_e       = algexpr(basic=.true.,var=var_Te)
  ! Changes since previous time step
  type(algexpr), parameter, private :: delta_Psi  = algexpr(basic=.true.,var=var_dPsi )
  type(algexpr), parameter, private :: delta_Phi  = algexpr(basic=.true.,var=var_dPhi )
  type(algexpr), parameter, private :: delta_zj   = algexpr(basic=.true.,var=var_dzj  )
  type(algexpr), parameter, private :: delta_w    = algexpr(basic=.true.,var=var_dw   )
  type(algexpr), parameter, private :: delta_rho  = algexpr(basic=.true.,var=var_drho )
  type(algexpr), parameter, private :: delta_T    = algexpr(basic=.true.,var=var_dT   )
  type(algexpr), parameter, private :: delta_vpar = algexpr(basic=.true.,var=var_dvpar)
  type(algexpr), parameter, private :: delta_T_i  = algexpr(basic=.true.,var=var_dTi  )
  type(algexpr), parameter, private :: delta_T_e  = algexpr(basic=.true.,var=var_dTe  )  
  ! Test function
  type(algexpr), parameter, private :: v          = algexpr(basic=.true.,var=var_v)
  ! Unknowns
  type(algexpr), parameter, private :: Psi        = algexpr(basic=.true.,var=var_varStar)
  type(algexpr), parameter, private :: Phi        = algexpr(basic=.true.,var=var_varStar)
  type(algexpr), parameter, private :: zj         = algexpr(basic=.true.,var=var_varStar)
  type(algexpr), parameter, private :: w          = algexpr(basic=.true.,var=var_varStar)
  type(algexpr), parameter, private :: rho        = algexpr(basic=.true.,var=var_varStar)
  type(algexpr), parameter, private :: T          = algexpr(basic=.true.,var=var_varStar)
#if WITH_Vpar
  type(algexpr), parameter, private :: vpar       = algexpr(basic=.true.,var=var_varStar)
#else
  type(algexpr), parameter, private :: vpar       = algexpr(basic=.true., var=var_zero)
#endif
  type(algexpr), parameter, private :: T_i        = algexpr(basic=.true.,var=var_varStar)
  type(algexpr), parameter, private :: T_e        = algexpr(basic=.true.,var=var_varStar)
  type(algexpr), parameter, private :: Phi_pol    = algexpr(basic=.true.,var=var_varStar_pol)
  type(algexpr), parameter, private :: rho0_equil = algexpr(basic=.true.,var=var_rho_equil)
  type(algexpr), parameter, private :: T0_equil   = algexpr(basic=.true.,var=var_T_equil)
  type(algexpr), parameter, private :: T0_i_equil = algexpr(basic=.true.,var=var_Ti_equil)
  type(algexpr), parameter, private :: T0_e_equil = algexpr(basic=.true.,var=var_Te_equil)
  ! Other quantities
  type(algexpr), parameter, private :: chi           = algexpr(basic=.true.,var=var_chi          )
  type(algexpr), parameter, private :: R             = algexpr(basic=.true.,var=var_R            )
  type(algexpr), parameter, private :: D_perp        = algexpr(basic=.true.,var=var_D_perp       )
  type(algexpr), parameter, private :: S_rho         = algexpr(basic=.true.,var=var_S_rho        )
  type(algexpr), parameter, private :: D_par         = algexpr(basic=.true.,var=var_D_par        )
  type(algexpr), parameter, private :: S_j           = algexpr(basic=.true.,var=var_S_j          )
  type(algexpr), parameter, private :: eta           = algexpr(basic=.true.,var=var_eta          )
  type(algexpr), parameter, private :: deta_dT       = algexpr(basic=.true.,var=var_deta_dT      )
  type(algexpr), parameter, private :: visco         = algexpr(basic=.true.,var=var_visco        )
  type(algexpr), parameter, private :: dvisco_dT     = algexpr(basic=.true.,var=var_dvisco_dT    )
  type(algexpr), parameter, private :: k_perp        = algexpr(basic=.true.,var=var_k_perp       )
  type(algexpr), parameter, private :: k_perp_i      = algexpr(basic=.true.,var=var_k_perp_i     )
  type(algexpr), parameter, private :: k_perp_e      = algexpr(basic=.true.,var=var_k_perp_e     )
  type(algexpr), parameter, private :: S_e           = algexpr(basic=.true.,var=var_S_e          )
  type(algexpr), parameter, private :: S_e_i         = algexpr(basic=.true.,var=var_S_e_i        )
  type(algexpr), parameter, private :: S_e_e         = algexpr(basic=.true.,var=var_S_e_e        )
  type(algexpr), parameter, private :: S_phi_pol     = algexpr(basic=.true.,var=var_S_phi_pol    )
  type(algexpr), parameter, private :: Phi0_pol      = algexpr(basic=.true.,var=var_Phi_pol      )
  type(algexpr), parameter, private :: k_par         = algexpr(basic=.true.,var=var_k_par        ) 
  type(algexpr), parameter, private :: k_par_i       = algexpr(basic=.true.,var=var_k_par_i      )
  type(algexpr), parameter, private :: k_par_e       = algexpr(basic=.true.,var=var_k_par_e      )
  type(algexpr), parameter, private :: dk_par_dT     = algexpr(basic=.true.,var=var_dk_par_dT    )
  type(algexpr), parameter, private :: dk_par_dT_i   = algexpr(basic=.true.,var=var_dk_par_dT_i  )
  type(algexpr), parameter, private :: dk_par_dT_e   = algexpr(basic=.true.,var=var_dk_par_dT_e  )
  type(algexpr), parameter, private :: dTe_i         = algexpr(basic=.true.,var=var_dTe_i        )
  type(algexpr), parameter, private :: ddTe_i_dT_i   = algexpr(basic=.true.,var=var_ddTe_i_dT_i  )
  type(algexpr), parameter, private :: ddTe_i_dT_e   = algexpr(basic=.true.,var=var_ddTe_i_dT_e  )
  type(algexpr), parameter, private :: ddTe_i_drho   = algexpr(basic=.true.,var=var_ddTe_i_drho  )
  type(algexpr), parameter, private :: rho0_corr     = algexpr(basic=.true.,var=var_rho0_corr    )
  type(algexpr), parameter, private :: drho0_corr_dn = algexpr(basic=.true.,var=var_drho0_corr_dn)

  ! Auxiliary variables (aux)
  type(algexpr), parameter, private :: Bv2        = algexpr(basic=.true.,var=var_Bv2)
  type(algexpr), parameter, private :: B2         = algexpr(basic=.true.,var=var_B2)
  
  ! Used when terms in the representation of terms are ignored
  type(algexpr), parameter, private :: zero       = algexpr(basic=.true., var=var_zero)

  type(const), private :: tstep, zeta, theta 
  type(const), private :: visco_num, visco_par, visco_par_par, visco_par_num, nu_phi_source, eta_num, D_perp_num, k_perp_num, gamma, reta, tauIC, vpar_ExB
  
  type(algexpr), public  :: rhs_semianalytic(n_var)
  type(algexpr), public  :: amat_semianalytic(n_var, n_var)
  type(algexpr), private :: a_Bv2, a_B2
  type(algexpr), private :: B2_psi
  type(algexpr), private :: v2, v2_Psi, v2_Phi, v2_vpar, vpar2, vpar2_Psi, vpar2_Phi, vpar2_vpar
  type(algexpr), private :: div_rhov0, div_rhov_Psi, div_rhov_Phi, div_rhov_rho, div_rhov_vpar, div_rhov_Ti, div_rhov_T

  integer, parameter :: n_aux  = 5
  
  type(algexpr), private :: ea_Bv2x, ea_Bv2y, ea_Bv2p
  
  type(type_thread_eq), dimension(:), allocatable, target :: thread_eq
  
  contains
  
  subroutine init_equations()
    use phys_module, only: time_evol_zeta, time_evol_theta, Igamma => gamma, Itstep => tstep, Ivisco_num => visco_num,    &
                           Ivisco_par => visco_par, Ivisco_par_par => visco_par_par, Ivisco_par_num => visco_par_num,     &
                           Ieta_num => eta_num, ID_perp_num => D_perp_num, zk_perp_num,  &
                           Ieta => eta, eta_ohmic, Inu_phi_source => nu_phi_source, ItauIC => tauIC, Ivpar_ExB => vpar_ExB
    implicit none
    
    integer  :: i, i_var, j_var

#ifdef WITH_TiTe
#define DIMT 2
#else
#define DIMT 1
#endif
    integer                           :: num_T, T_indices(DIMT)
    type(algexpr), dimension(DIMT, 8) :: T_expr
    type(algexpr)                     :: i_T0, i_delta_T, i_T, i_k_perp, i_k_par, i_dk_par_dT, i_S_e, i_T0_equil

    tstep            = const(value = Itstep,            token = "tstep"        )
    zeta             = const(value = time_evol_zeta,    token = "zeta"         )
    theta            = const(value = time_evol_theta,   token = "theta"        )
    visco_num        = const(value = Ivisco_num,        token = "visco_num"    )
    visco_par        = const(value = Ivisco_par,        token = "visco_par"    )
    visco_par_par    = const(value = Ivisco_par_par,    token = "visco_par_par")
    visco_par_num    = const(value = Ivisco_par_num,    token = "visco_par_num")
    nu_phi_source    = const(value = Inu_phi_source,    token = "nu_phi_source") 
    eta_num          = const(value = Ieta_num,          token = "eta_num"      )
    D_perp_num       = const(value = ID_perp_num,       token = "D_perp_num"   )
    k_perp_num       = const(value = zk_perp_num,       token = "zk_perp_num"  )
    gamma            = const(value = Igamma,            token = "gamma"        )
    tauIC            = const(value = ItauIC,            token = "tauIC"        )    ! Diamagnetic drift constant
    vpar_ExB         = const(value = Ivpar_ExB,         token = "vpar_ExB"     )    ! E x B advection of v_par switch
    if (Ieta .ne. 0.d0) then
      reta           = const(value = eta_ohmic/Ieta,  token = "reta")
    else
      reta           = const(value = 0.d0,            token = "reta")
    end if

    
    !###################################################################################################
    !#  Auxiliary vacuum and total magnetic field                                                      #
    !###################################################################################################
    a_Bv2  = dx(chi)*dx(chi) + dy(chi)*dy(chi) + dp(chi)*dp(chi)/(R*R)                               ! Magnitude of vacuum field squared
    a_B2   = Bv2 + Bv2*inprod(Psi0,Psi0)                                                             ! Magnitude of total field squared
    B2_psi = 2.d0*Bv2*inprod(Psi0,Psi)

    ! Magnitude of the total velocity squared used in poloidal and parallel momentum equation
    ! WARNING: This doesn't include diamagnetic drift terms, as gyroviscous cancellation leads to (v-v_*)^2 in the momentum equation.
#if INCLUDE_ADDITIONAL_TERMS
    v2      = inprod(Phi0,Phi0)/Bv2 + 2.d0*vpar0*inprod(Phi0,Psi0) + vpar0*vpar0*(Bv2*(1.d0 + inprod(Psi0,Psi0)))
    v2_Psi  = 2.d0*vpar0*inprod(Phi0, Psi) + 2.d0*vpar0*vpar0*(Bv2*inprod(Psi0,Psi))
    v2_Phi  = 2.d0*inprod(Phi0,Phi)/Bv2 + 2.d0*vpar0*inprod(Phi, Psi0)
    v2_vpar = 2.d0*vpar*inprod(Phi0, Psi0) + 2.d0*vpar0*vpar*(Bv2*(1.d0 + inprod(Psi0,Psi0)))
    
    vpar2      = v2
    vpar2_Psi  = v2_Psi 
    vpar2_Phi  = v2_Phi 
    vpar2_vpar = v2_vpar
#else
    v2      = inprod(Phi0,Phi0)/Bv2
    v2_Psi  = zero 
    v2_Phi  = 2.d0*inprod(Phi0,Phi)/Bv2 
    v2_vpar = zero

    vpar2   = vpar0*vpar0*(Bv2*(1.0 + inprod(Psi0,Psi0)))
    vpar2_Psi  = 2.d0*vpar0*vpar0*(Bv2*inprod(Psi0,Psi))
    vpar2_Phi  = zero
    vpar2_vpar = 2.d0*vpar0*vpar*(Bv2*(1.d0 + inprod(Psi0,Psi0)))
#endif

    ! Divergence of rho v
    div_rhov0     = Bv_pbrack(rho0/Bv2,Phi0) + Bv_parderiv(rho0*vpar0) + Bv_pbrack(rho0*vpar0, Psi0)
    div_rhov_Psi  = Bv_pbrack(rho0*vpar0, Psi)
    div_rhov_Phi  = Bv_pbrack(rho0/Bv2,Phi)
    div_rhov_rho  = Bv_pbrack(rho/Bv2, Phi0) + Bv_parderiv(rho*vpar0) + Bv_pbrack(rho*vpar0, Psi0)
    div_rhov_vpar = Bv_parderiv(rho0*vpar) + Bv_pbrack(rho0*vpar, Psi0)
    ! Diamagnetic drift updates.
#ifdef WITH_TiTe
    div_rhov0     = div_rhov0    - tauIC*Bv_pbrack(rho0*T0_i, Bv2)/(Bv2*Bv2)
    div_rhov_rho  = div_rhov_rho - tauIC*Bv_pbrack(rho*T0_i, Bv2)/(Bv2*Bv2)
    div_rhov_Ti   =              - tauIC*Bv_pbrack(rho0*T_i, Bv2)/(Bv2*Bv2)
#else
    div_rhov0     = div_rhov0    - tauIC*Bv_pbrack(rho0*T0, Bv2)/(Bv2*Bv2)*0.5d0
    div_rhov_rho  = div_rhov_rho - tauIC*Bv_pbrack(rho*T0, Bv2)/(Bv2*Bv2)*0.5d0
    div_rhov_T    =              - tauIC*Bv_pbrack(rho0*T, Bv2)/(Bv2*Bv2)*0.5d0
#endif

    !###################################################################################################
    !#  Induction Equation                                                                             #
    !###################################################################################################
    rhs_semianalytic(var_Psi) = tstep*v*((Bv_parderiv(Phi0) - Bv_pbrack(Psi0,Phi0))/Bv2     &       ! v x B ideal component
                              + eta*(zj0 - S_j))                                            &       ! Resistivity and current source
                              + tstep*eta_num*inprod(v,zj0)*R                                 &       ! Hyper resistivity
                              + zeta*v*delta_Psi                                                    ! dPsi_dt
                                                                                                    
    amat_semianalytic(var_Psi, var_Psi) = (1.d0 + zeta)*v*Psi                               &       ! dPsi_dt
                                        + tstep*theta*v*Bv_pbrack(Psi,Phi0)/Bv2                     ! v x B ideal component
    amat_semianalytic(var_Psi, var_Phi) = (-tstep*theta)*v*(Bv_parderiv(Phi)                &       ! v x B ideal component
                                        - Bv_pbrack(Psi0,Phi))/Bv2                                  ! v x B ideal component
    amat_semianalytic(var_Psi, var_zj ) = (-tstep*theta)*(eta*v*zj                          &       ! Resistivity and current source
                                        + eta_num*inprod(v,zj)*R)                                     ! Hyper resistivity
    if (with_TiTe) then                                                                             
      amat_semianalytic(var_Psi, var_Te) = (-tstep*theta)*v*deta_dT*T_e*(zj0 - S_j)                 ! Resistivity and current source
    else                                                                                            
      amat_semianalytic(var_Psi, var_T) = (-tstep*theta)*v*deta_dT*T*(zj0 - S_j)                    ! Resistivity and current source

      ! rhs_semianalytic(var_Psi)           = rhs_semianalytic(var_Psi)                                  &
      !                                     + tstep*v*tauIC*(Bv_parderiv(rho0*T0)-Bv_pbrack(Psi0,rho0*T0))/(2.d0*rho0_corr*B2)    &
      !                                     - tstep*v*tauIC*(Bv_parderiv(rho0*T0)-Bv_pbrack(Psi0,rho0*T0))*inprod(Psi0,Psi0)/(2.d0*rho0_corr*B2)
      ! amat_semianalytic(var_Psi, var_T)   = amat_semianalytic(var_Psi, var_T)                   &
      !                                     - (tstep*theta)*v*tauIC*(Bv_parderiv(rho0*T)-Bv_pbrack(Psi0,rho0*T))/(2.d0*rho0_corr*B2)  &
      !                                     + (tstep*theta)*v*tauIC*(Bv_parderiv(rho0*T)-Bv_pbrack(Psi0,rho0*T))*inprod(Psi0,Psi0)/(2.d0*rho0_corr*B2)
      ! amat_semianalytic(var_Psi, var_Psi) = amat_semianalytic(var_Psi, var_Psi)                                     &
      !                                     - (tstep*theta)*v*tauIC*(-Bv_pbrack(Psi,rho0*T0)*(1.d0-inprod(Psi0,Psi0))       &
      !                                     - 2.d0*(Bv_parderiv(rho0*T0) - Bv_pbrack(Psi0,rho0*T0))*inprod(Psi,Psi0)  &
      !                                     - B2_Psi*(Bv_parderiv(rho0*T0)-Bv_pbrack(Psi0,rho0*T0))*(1.d0-inprod(Psi0,Psi0))/B2 &
      !                                     )/(2.d0*rho0_corr*B2)
      ! amat_semianalytic(var_Psi, var_rho) = (-tstep*theta)*v*tauIC*((Bv_parderiv(rho*T0)-Bv_pbrack(Psi0,rho*T0))        &
      !                                     - (Bv_parderiv(rho0*T0)-Bv_pbrack(Psi0,rho0*T0))*drho0_corr_dn*rho/rho0_corr  &
      !                                     - inprod(Psi0,Psi0)*(Bv_parderiv(rho*T0)-Bv_pbrack(Psi0,rho*T0)               &
      !                                     - (Bv_parderiv(rho0*T0)-Bv_pbrack(Psi0,rho0*T0))*drho0_corr_dn*rho/rho0_corr) &
      !                                     )/(2.d0*rho0_corr*B2)

      ! This is what they do in the tokamak model:

      rhs_semianalytic(var_Psi)           = rhs_semianalytic(var_Psi)                                  &
                                          + tstep*v*tauIC*(Bv_parderiv(rho0*T0)-Bv_pbrack(Psi0,rho0*T0))/(2.d0*rho0_corr*B2)
      amat_semianalytic(var_Psi, var_T)   = amat_semianalytic(var_Psi, var_T)                   &
                                          - (tstep*theta)*v*tauIC*(Bv_parderiv(rho0*T)-Bv_pbrack(Psi0,rho0*T))/(2.d0*rho0_corr*B2)
      amat_semianalytic(var_Psi, var_Psi) = amat_semianalytic(var_Psi, var_Psi)                                     &
                                          - (tstep*theta)*v*tauIC*(-Bv_pbrack(Psi,rho0*T0)            &
                                          - (Bv_parderiv(rho0*T0)-Bv_pbrack(Psi0,rho0*T0))*B2_Psi/B2  &
                                          )/(2.d0*rho0_corr*B2)
      amat_semianalytic(var_Psi, var_rho) = (-tstep*theta)*v*tauIC*((Bv_parderiv(rho*T0)-Bv_pbrack(Psi0,rho*T0))        &
                                          - (Bv_parderiv(rho0*T0)-Bv_pbrack(Psi0,rho0*T0))*drho0_corr_dn*rho/rho0_corr  &
                                          )/(2.d0*rho0_corr*B2)


    end if

    !###################################################################################################
    !#  Perpendicular Momentum Equation                                                                #
    !#                                                                                                 #
    !#  Missing terms:                                                                                 #
    !#     - d(v_par B)_dt:       change in parallel momentum                                          #
    !#     - v_par div(rho v)                                                                          #
    !#     - v_par d(rho)_dt                                                                           #
    !#     - rho omega x v_par                                                                         #
    !###################################################################################################
    rhs_semianalytic(var_Phi) = -tstep*(Bv_pbrack(rho0/Bv2,v)*v2/2.d0                   &            ! 1/2 rho grad(v^2)  4
                              - (Bv_pbrack(v,Phi0)*rho0*w0/Bv2                          &            ! rho omega x v_ExB  5 ! I have a sign difference here - figure it out.
                              + div_rhov0*inprod(v,Phi0))/Bv2                           &            ! v_ExB div(rho v) 3
                              - v*Bv_parderiv(zj0)                                      &            ! j x B component  6
                              - v*Bv_pbrack(zj0,Psi0)                                   &            ! j x B component  7
                              + visco*inprod(v,w0)                                      &            ! Ad-hoc viscous tensor 9
                              + visco_num*Lap(v)*Lap(w0)                                &            ! Hyper viscosity
                              + nu_phi_source*rho0/Bv2*inprod(v,S_phi_pol - Phi0_pol))  &            ! Ad-hoc poloidal momentum source
                              - zeta*(rho0*inprod(v,delta_Phi)                          &            ! rho d(v_ExB)_dt 2
                              + delta_rho*inprod(v,Phi0))/Bv2                                        ! v_ExB d(rho)_dt 1
                                                                                                     
    if (with_TiTe) then                                                                              
      rhs_semianalytic(var_Phi) = rhs_semianalytic(var_Phi)                             &            
                                -tstep * Bv_pbrack(v,rho0*(T0_i+T0_e))/Bv2                           ! grad(p) component
    else                                                                                             
      rhs_semianalytic(var_Phi) = rhs_semianalytic(var_Phi)                                           &            
                                - tstep * Bv_pbrack(v,rho0*T0)/Bv2                                    &   ! grad(p) component  8
                                - tstep * tauIC*div_rhov0*inprod(v,rho0*T0)/(2.d0*rho0_corr*Bv2)           &   ! v_* div(rho v)
                                + tstep * tauIC*(-inprod(v,Phi0)*Bv_pbrack(rho0*T0,Bv2)/(2.d0*Bv2)     &   ! v_* * grad(v_ExB)
                                + (Bv_pbrack(T0*rho0,dx(Phi0)-Bv_parderiv(Phi0)*dx(chi)/Bv2)-(dx(chi)*dy(T0*rho0)-dy(chi)*dx(T0*rho0))*(dp(Phi0)-Bv_parderiv(Phi0)*dp(chi)/Bv2)/(R*R)) &
                                * (dx(v)-Bv_parderiv(v)*dx(chi)/Bv2)                                  &
                                + Bv_pbrack(T0*rho0,dy(Phi0)-Bv_parderiv(Phi0)*dy(chi)/Bv2)*(dy(v)-Bv_parderiv(v)*dy(chi)/Bv2)   &
                                + (Bv_pbrack(T0*rho0,(dp(Phi0)-Bv_parderiv(Phi0)*dp(chi)/Bv2)/R)+(dx(chi)*dy(T0*rho0)-dy(chi)*dx(T0*rho0))*(dx(Phi0)-Bv_parderiv(Phi0)*dx(chi)/Bv2)/R) &
                                * (dp(v)-Bv_parderiv(v)*dp(chi)/Bv2)/R                                &
                                )/(2.d0*Bv2*Bv2)                                                      &
                                + zeta*tauIC*delta_rho*inprod(v,rho0*T0)/(2.d0*rho0_corr*Bv2)             ! v_* d(rho)_dt
    end if                                                                                           
                                                                                                     
    amat_semianalytic(var_Phi, var_Psi) = tstep*theta*(Bv_pbrack(rho0/Bv2,v)*v2_Psi/2.d0      &      ! 1/2 rho grad(v^2)
                                        - div_rhov_Psi*inprod(v,Phi0)/Bv2                     &      ! v_ExB div(rho v)
                                        - v*Bv_pbrack(zj0,Psi))                                      ! j x B component

    amat_semianalytic(var_Phi, var_Phi) = -(1.d0 + zeta)*rho0*inprod(v,Phi)/Bv2               &      ! rho d(v_ExB)_dt
                                        + tstep*theta*(Bv_pbrack(rho0/Bv2,v)*v2_Phi/2.d0      &      ! 1/2 rho grad(v^2)
                                        - (rho0*w0*Bv_pbrack(v,Phi)/Bv2                       &      ! rho omega x v_ExB  ! I have a sign difference here - figure it out.
                                        + div_rhov_Phi*inprod(v,Phi0)                         &      ! v_ExB div(rho v)
                                        + div_rhov0*inprod(v,Phi)                             &      ! v_ExB div(rho v)
                                        + nu_phi_source*rho0*inprod(v,-Phi_pol))/Bv2)                ! Ad-hoc poloidal momentum source
                                                                                                     
    amat_semianalytic(var_Phi,  var_zj) = (-tstep*theta)*v*(Bv_parderiv(zj)                   &      ! j x B component
                                        + Bv_pbrack(zj,Psi0))                                        ! j x B component
                                                                                                     
    amat_semianalytic(var_Phi,   var_w) = -tstep*theta*rho0*w*Bv_pbrack(v,Phi0)/(Bv2*Bv2)     &      ! rho omega x v
                                        + tstep*theta*(visco*inprod(v,w)                      &      ! Ad-hoc viscous tensor
                                        + visco_num*Lap(v)*Lap(w))                                   ! Hyper viscosity
    
    amat_semianalytic(var_Phi, var_rho) = -(1.d0 + zeta)*rho*inprod(v,Phi0)/Bv2                    & ! v_ExB d(rho)_dt
                                        + tstep*theta*(Bv_pbrack(rho/Bv2,v)*v2/2.d0                & ! 1/2 rho grad(v^2)
                                        - (rho*w0*Bv_pbrack(v,Phi0)/Bv2                            & ! rho omega x v      ! I have a sign difference here - figure it out.
                                        + div_rhov_rho*inprod(v,Phi0)                              & ! v_ExB div(rho v)
                                        + nu_phi_source*rho*inprod(v,S_phi_pol-Phi0_pol))/Bv2)       ! Ad-hoc poloidal momentum source

    if (with_vpar) then
      amat_semianalytic(var_Phi, var_vpar) = tstep*theta*(Bv_pbrack(rho0/Bv2,v)*v2_vpar/2.d0       & ! 1/2 rho grad(v^2)
                                           - div_rhov_vpar*inprod(v,Phi0)/Bv2)                       ! v_ExB div(rho v)
    endif

    if (with_TiTe) then 
      amat_semianalytic(var_Phi, var_rho) = amat_semianalytic(var_Phi, var_rho)                    &
                                          + tstep*theta*Bv_pbrack(v,rho*(T0_i+T0_e))/Bv2             ! grad(p) component

      amat_semianalytic(var_Phi, var_Ti) = tstep*theta*Bv_pbrack(v,rho0*T_i)/Bv2                     ! grad(p) component

      amat_semianalytic(var_Phi, var_Te) = tstep*theta*Bv_pbrack(v,rho0*T_e)/Bv2                   & ! grad(p) component
                                         + tstep*theta*dvisco_dT*T_e*inprod(v,w0)                    ! dvisco_dT_e
    else
      amat_semianalytic(var_Phi, var_Psi) = amat_semianalytic(var_Phi, var_Psi)                    &
                                          + tstep*theta*tauIC*div_rhov_psi*inprod(v,rho0*T0)/(2.d0*rho0_corr*Bv2)                 ! v_* div(rho v)
      amat_semianalytic(var_Phi, var_Phi) = amat_semianalytic(var_Phi, var_Phi)                                 &
                                          + tstep*theta*tauIC*div_rhov_phi*inprod(v,rho0*T0)/(2.d0*rho0_corr*Bv2)    &   ! v_* div(rho v)
                                          - tstep*theta*tauIC*(-inprod(v,Phi)*Bv_pbrack(rho0*T0,Bv2)/(2.d0*Bv2)  &   ! v_* * grad(v_ExB)
                                          + (Bv_pbrack(T0*rho0,dx(Phi)-Bv_parderiv(Phi)*dx(chi)/Bv2)-(dx(chi)*dy(T0*rho0)-dy(chi)*dx(T0*rho0))*(dp(Phi)-Bv_parderiv(Phi)*dp(chi)/Bv2)/(R*R)) &
                                          * (dx(v)-Bv_parderiv(v)*dx(chi)/Bv2)                                  &
                                          + Bv_pbrack(T0*rho0,dy(Phi)-Bv_parderiv(Phi)*dy(chi)/Bv2)*(dy(v)-Bv_parderiv(v)*dy(chi)/Bv2)   &
                                          + (Bv_pbrack(T0*rho0,(dp(Phi)-Bv_parderiv(Phi)*dp(chi)/Bv2)/R)+(dx(chi)*dy(T0*rho0)-dy(chi)*dx(T0*rho0))*(dx(Phi)-Bv_parderiv(Phi)*dx(chi)/Bv2)/R) &
                                          * (dp(v)-Bv_parderiv(v)*dp(chi)/Bv2)/R                                &
                                          )/(2.d0*Bv2*Bv2)
      amat_semianalytic(var_Phi, var_rho) = amat_semianalytic(var_Phi, var_rho)                                  &
                                          + (1.d0 + zeta)*tauIC*rho*inprod(v,rho0*T0)/(2.d0*rho0_corr*Bv2)            &   ! v_* d(rho)_dt
                                          + tstep*theta*(Bv_pbrack(v,rho*(T0))/Bv2                               &    ! grad(p) component
                                          + tauIC*(div_rhov_rho*inprod(v,rho0*T0)-drho0_corr_dn*rho/rho0_corr*div_rhov0*inprod(v,rho0*T0)+div_rhov0*inprod(v,rho*T0))/(2.d0*rho0_corr*Bv2)) & ! v_* div(rho v)
                                          - tstep*theta*tauIC*(-inprod(v,Phi0)*Bv_pbrack(rho*T0,Bv2)/(2.d0*Bv2)   &   ! v_* * grad(v_ExB)
                                          + (Bv_pbrack(T0*rho,dx(Phi0)-Bv_parderiv(Phi0)*dx(chi)/Bv2)-(dx(chi)*dy(T0*rho)-dy(chi)*dx(T0*rho))*(dp(Phi0)-Bv_parderiv(Phi0)*dp(chi)/Bv2)/(R*R)) &
                                          * (dx(v)-Bv_parderiv(v)*dx(chi)/Bv2)                                  &
                                          + Bv_pbrack(T0*rho,dy(Phi0)-Bv_parderiv(Phi0)*dy(chi)/Bv2)*(dy(v)-Bv_parderiv(v)*dy(chi)/Bv2)   &
                                          + (Bv_pbrack(T0*rho,(dp(Phi0)-Bv_parderiv(Phi0)*dp(chi)/Bv2)/R)+(dx(chi)*dy(T0*rho)-dy(chi)*dx(T0*rho))*(dx(Phi0)-Bv_parderiv(Phi0)*dx(chi)/Bv2)/R) &
                                          * (dp(v)-Bv_parderiv(v)*dp(chi)/Bv2)/R                                &
                                          )/(2.d0*Bv2*Bv2)

      amat_semianalytic(var_Phi,   var_T) = tstep*theta*Bv_pbrack(v,rho0*T)/Bv2                                  & ! grad(p) component
                                          + tstep*theta*dvisco_dT*T*inprod(v,w0)                                 & ! dvisco_dT
                                          - tstep*theta*div_rhov_T*inprod(v,phi0)/Bv2                            & ! v_ExB div(rho v)
                                          + tstep*theta*tauIC*(div_rhov_T*inprod(v,rho0*T0)+div_rhov0*inprod(v,rho0*T))/(2.d0*rho0_corr*Bv2) &  ! v_* div(rho v)
                                          - tstep*theta*tauIC*(-inprod(v,Phi0)*Bv_pbrack(rho0*T,Bv2)/(2.d0*Bv2)   &   ! v_* * grad(v_ExB)
                                          + (Bv_pbrack(T*rho0,dx(Phi0)-Bv_parderiv(Phi0)*dx(chi)/Bv2)-(dx(chi)*dy(T*rho0)-dy(chi)*dx(T*rho0))*(dp(Phi0)-Bv_parderiv(Phi0)*dp(chi)/Bv2)/(R*R)) &
                                          * (dx(v)-Bv_parderiv(v)*dx(chi)/Bv2)                                  &
                                          + Bv_pbrack(T*rho0,dy(Phi0)-Bv_parderiv(Phi0)*dy(chi)/Bv2)*(dy(v)-Bv_parderiv(v)*dy(chi)/Bv2)   &
                                          + (Bv_pbrack(T*rho0,(dp(Phi0)-Bv_parderiv(Phi0)*dp(chi)/Bv2)/R)+(dx(chi)*dy(T*rho0)-dy(chi)*dx(T*rho0))*(dx(Phi0)-Bv_parderiv(Phi0)*dx(chi)/Bv2)/R) &
                                          * (dp(v)-Bv_parderiv(v)*dp(chi)/Bv2)/R                                &
                                          )/(2.d0*Bv2*Bv2)
      if (with_vpar) then
        amat_semianalytic(var_Phi, var_vpar) = amat_semianalytic(var_Phi, var_vpar) &
                                             + tstep*theta*tauIC*div_rhov_vpar*inprod(v,rho0*T0)/(2.d0*rho0_corr*Bv2)   ! v_* div(rho v)
      endif
    end if

    !###################################################################################################
    !#  Current Definition Equation                                                                    #
    !###################################################################################################
    rhs_semianalytic(var_zj) = -Bv2*inprod(v,Psi0)                                                  & ! Lap(Psi) 
                             - v*Bv2*zj0                                                              ! current zj
    
    amat_semianalytic(var_zj, var_Psi) = theta*Bv2*inprod(v,Psi)                                      ! change in Lap(Psi)
    amat_semianalytic(var_zj,  var_zj) = theta*v*Bv2*zj                                               ! change in zj

    !###################################################################################################
    !#  Vorticity Definition Equation                                                                  #
    !###################################################################################################
    rhs_semianalytic(var_w) = -inprod(v,Phi0)                                                       & ! Lap(Phi) 
                            - v*w0                                                                    ! current w
    
    amat_semianalytic(var_w, var_Phi) = theta*inprod(v,Phi)                                           ! change in Lap(Phi)
    amat_semianalytic(var_w,   var_w) = theta*v*w                                                     ! change in w

    !###################################################################################################
    !#  Density Equation                                                                               #
    !###################################################################################################
    rhs_semianalytic(var_rho) = -tstep*(v*div_rhov0                                              &    ! div(rho v)
                              + D_perp*gradprod(v,rho0-rho0_equil)                               &    ! D_perp grad(rho)
                              + (D_par - D_perp)*B0_parderiv(v)*B0_parderiv(rho0-rho0_equil)/B2  &    ! (D_par - D_perp) * grad_par(rho)
                              - S_rho*v)                                                         &    ! Density source
                              + zeta*v*delta_rho                                                      ! drho_dt
                                                                                                 
    amat_semianalytic(var_rho, var_Psi)  = tstep*theta*(v*div_rhov_Psi                           &    ! div(rho v)
                                         + (D_par - D_perp)*gradDgrad_par(v,rho0-rho0_equil))         ! (D_par - D_perp) * grad_par(rho)
    amat_semianalytic(var_rho, var_Phi)  = tstep*theta*v*div_rhov_Phi                                 ! div(rho v)
    amat_semianalytic(var_rho, var_rho)  = (1.d0 + zeta)*v*rho                                   &    ! drho_dt 
                                         + tstep*theta*(v*div_rhov_rho                           &    ! div(rho v)
                                         + D_perp*gradprod(v,rho)                                &    ! D_perp grad(rho)
                                         + (D_par - D_perp)*B0_parderiv(v)*B0_parderiv(rho)/B2)       ! (D_par - D_perp) * grad_par(rho)
    if (with_vpar) then
      amat_semianalytic(var_rho, var_vpar) = tstep*theta*v*div_rhov_vpar                              ! div(rho v)
    endif

#ifdef WITH_TiTe
    amat_semianalytic(var_rho, var_Ti)  = tstep*theta*v*div_rhov_Ti                                   ! div(rho v)
#else
    amat_semianalytic(var_rho, var_T)  = tstep*theta*v*div_rhov_T                                     ! div(rho v)
#endif

    !###################################################################################################
    !#  Pressure Equation                                                                              #
    !###################################################################################################
    ! index, T0, T, k_perp, k_par, S_e
#ifdef WITH_TiTe
      num_T = 2
      T_expr(1,:)   = (/ T0_i, delta_T_i, T_i, k_perp_i, k_par_i, dk_par_dT_i, S_e_i, T0_i_equil /); 
      T_expr(2,:)   = (/ T0_e, delta_T_e, T_e, k_perp_e, k_par_e, dk_par_dT_e, S_e_e, T0_e_equil /)
      T_indices(:) = (/ var_Ti, var_Te /)
#else
      num_T = 1
      T_expr(1,:)   = (/ T0, delta_T, T, k_perp, k_par, dk_par_dT, S_e, T0_equil /)
      T_indices(1) = var_T
#endif

    do i = 1, num_T
      i_var = T_indices(i)
      i_T0     = T_expr(i,1); i_delta_T    = T_expr(i,2); i_T         = T_expr(i,3); 
      i_k_perp = T_expr(i,4); i_k_par      = T_expr(i,5); i_dk_par_dT = T_expr(i,6)
      i_S_e    = T_expr(i,7); i_T0_equil   = T_expr(i,8)

      rhs_semianalytic(i_var) = -tstep*(v*Bv_pbrack(rho0*i_T0, Phi0)/Bv2                              & ! v_ExB.grad(p) component
                               + v*vpar0*Bv_parderiv(rho0*i_T0)                                       & ! v_par.grad(p) component
                               + v*vpar0*Bv_pbrack(rho0*i_T0, Psi0)                                   & ! v_par.grad(p) component
                               - gamma*v*rho0*i_T0*Bv_pbrack(Bv2,Phi0)/(Bv2*Bv2)                      & ! gamma p div(v_ExB) component
                               + gamma*v*rho0*i_T0*Bv_parderiv(vpar0)                                 & ! gamma p div(v_par) component
                               + gamma*v*rho0*i_T0*Bv_pbrack(vpar0, Psi0)                             & ! gamma p div(v_par) component 
                               + i_k_perp*gradprod(v,i_T0-i_T0_equil)                                 & ! K_perp grad(T)
                               + (i_k_par-i_k_perp)*B0_parderiv(v)*B0_parderiv(i_T0-i_T0_equil)/B2    & ! (K_par - K_perp) grad_par(T)
                               + k_perp_num*Lap(v)*Lap(i_T0-i_T0_equil)                               & ! ad-hoc hyper-conductivity
                              !  + D_perp*i_T0*gradprod(v, rho0-rho0_equil)                             & ! D_perp T grad(rho)
                              !  + (D_par - D_perp)*i_T0*B0_parderiv(v)*B0_parderiv(rho0-rho0_equil)/B2 & ! (D_par - D_perp) T grad_par(rho) 
                               - v*i_S_e)                                                             & ! heat source
                               + zeta*v*(rho0*i_delta_T + i_T0*delta_rho)                               ! dp_dt

      amat_semianalytic(i_var, var_Psi)  = tstep*theta*(v*vpar0*Bv_pbrack(rho0*i_T0, Psi)            & ! v_par.grad(p) component
                                         + gamma*v*rho0*i_T0*Bv_pbrack(vpar0, Psi)                   & ! gamma p div(v_par) component 
                                         + (i_k_par - i_k_perp)*gradDgrad_par(v,i_T0-i_T0_equil)     & ! (K_par - K_perp) grad_par(T)
                                        !  + (D_par - D_perp)*i_T0*gradDgrad_par(v,rho0-rho0_equil))     ! (D_par - D_perp) T grad_par(rho)
                                          )

      amat_semianalytic(i_var, var_Phi)  = tstep*theta*v*(Bv_pbrack(rho0*i_T0,Phi)                   & ! v_ExB.grad(p) component
                                         - gamma*rho0*i_T0*Bv_pbrack(Bv2,Phi)/Bv2)/Bv2                 ! gamma p div(v_ExB) component

      amat_semianalytic(i_var, var_rho)  = (1.d0 + zeta)*v*rho*i_T0                                  & ! dp_dt
                                         + tstep*theta*(v*Bv_pbrack(rho*i_T0,Phi0)/Bv2               & ! v_ExB.grad(p) component
                                         + v*vpar0*Bv_parderiv(rho*i_T0)                             & ! v_par.grad(p) component
                                         + v*vpar0*Bv_pbrack(rho*i_T0, Psi0)                         & ! v_par.grad(p) component
                                         - gamma*v*rho*i_T0*Bv_pbrack(Bv2,Phi0)/(Bv2*Bv2)            & ! gamma p div(v_ExB) component
                                         + gamma*v*rho*i_T0*Bv_parderiv(vpar0)                       & ! gamma p div(v_par) component
                                         + gamma*v*rho*i_T0*Bv_pbrack(vpar0, Psi0)                   & ! gamma p div(v_par) component 
                                        !  + D_perp*i_T0*gradprod(v,rho)                               & ! D_perp T grad(rho)
                                        !  + (D_par - D_perp)*i_T0*B0_parderiv(v)*B0_parderiv(rho)/B2)   ! (D_par - D_perp) T grad_par(rho)
                                         )

      amat_semianalytic(i_var, i_var)    = (1.d0 + zeta)*v*rho0*i_T                                          &  ! dp_dt
                                         + tstep*theta*(v*Bv_pbrack(rho0*i_T,Phi0)/Bv2                       &  ! v_ExB.grad(p) component 
                                         + v*vpar0*Bv_parderiv(rho0*i_T)                                     &  ! v_par.grad(p) component
                                         + v*vpar0*Bv_pbrack(rho0*i_T, Psi0)                                 &  ! v_par.grad(p) component
                                         - gamma*v*rho0*i_T*Bv_pbrack(Bv2,Phi0)/(Bv2*Bv2)                    &  ! gamma p div(v_ExB) component
                                         + gamma*v*rho0*i_T*Bv_parderiv(vpar0)                               &  ! gamma p div(v_par) component
                                         + gamma*v*rho0*i_T*Bv_pbrack(vpar0, Psi0)                           &  ! gamma p div(v_par) component 
                                         + i_k_perp*gradprod(v,i_T)                                          &  ! K_perp grad(T)
                                         + (i_k_par - i_k_perp)*B0_parderiv(v)*B0_parderiv(i_T)/B2           &  ! (K_par - K_perp) grad_par(T)
                                         + i_dk_par_dT*i_T*B0_parderiv(v)*B0_parderiv(i_T0-i_T0_equil)/B2    &  ! (K_par - K_perp) grad_par(T)
                                         + k_perp_num*Lap(v)*Lap(i_T)                                        &  ! ad-hoc hyper-conductivity
                                        !  + D_perp*i_T*gradprod(v,rho0-rho0_equil)                            &  ! D_perp T grad(rho)
                                        !  + (D_par - D_perp)*i_T*B0_parderiv(v)*B0_parderiv(rho0-rho0_equil)/B2) ! (D_par - D_perp) T grad_par(rho)
                                         )

      if (with_vpar) then
        amat_semianalytic(i_var, var_vpar) = tstep*theta*(v*vpar*Bv_parderiv(rho0*i_T0)              &  ! v_par.grad(p) component
                                           + v*vpar*Bv_pbrack(rho0*i_T0, Psi0)                       &  ! v_par.grad(p) component
                                           + gamma*v*rho0*i_T0*Bv_parderiv(vpar)                     &  ! gamma p div(v_par) component
                                           + gamma*v*rho0*i_T0*Bv_pbrack(vpar, Psi0))                   ! gamma p div(v_par) component
      endif
    enddo

    if (with_TiTe) then
      rhs_semianalytic(var_Ti) = rhs_semianalytic(var_Ti) + tstep*v*dTe_i                                     ! thermalization
    
      amat_semianalytic(var_Ti, var_rho) = amat_semianalytic(var_Ti, var_rho) - tstep*theta*v*ddTe_i_drho*rho ! thermalization
      amat_semianalytic(var_Ti, var_Ti)  = amat_semianalytic(var_Ti, var_Ti)  - tstep*theta*v*ddTe_i_dT_i*T_i ! thermalization
      amat_semianalytic(var_Ti, var_Te)  = - tstep*theta*v*ddTe_i_dT_e*T_e                                    ! thermalization
      
      rhs_semianalytic(var_Te) = rhs_semianalytic(var_Te) - tstep*v*dTe_i                           &         ! thermalization
                               + tstep * (gamma - 1.d0)*reta*eta*v*Bv2*zj0*zj0

      amat_semianalytic(var_Te,  var_zj) = -2.d0*tstep*theta*(gamma - 1.d0)*v*reta*eta*Bv2*zj0*zj             ! ohmic heating

      amat_semianalytic(var_Te, var_rho) = amat_semianalytic(var_Te, var_rho) + tstep*theta*v*ddTe_i_drho*rho ! thermalization
      amat_semianalytic(var_Te,  var_Ti) = tstep * theta * v * ddTe_i_dT_i * T_i                              ! thermalization
      amat_semianalytic(var_Te,  var_Te) = amat_semianalytic(var_Te,  var_Te)                       &         
                                         + tstep*theta*(v*ddTe_i_dT_e*T_e                           &         ! thermalization
                                         - v*reta*deta_dT*T_e*Bv2*zj0*zj0)                                    ! ohmic heating
    else            
      rhs_semianalytic(var_T) = rhs_semianalytic(var_T) + tstep*(gamma - 1.d0)*reta*eta*v*Bv2*zj0*zj0         ! ohmic heating

      amat_semianalytic(var_T,  var_zj) = -2.d0*tstep*theta*(gamma - 1.d0)*v*reta*eta*Bv2*zj0*zj              ! ohmic heating
      
      amat_semianalytic(var_T,   var_T) = amat_semianalytic(var_T,   var_T)                         &
                                        - tstep*theta*v*reta*deta_dT*T*Bv2*zj0*zj0                            ! ohmic heating
      rhs_semianalytic(var_T) = rhs_semianalytic(var_T)                                                                     &
                              + tstep*0.5d0*(v*tauIC*gamma*T0/(Bv2*Bv2*rho0_corr)*Bv_pbrack(rho0*T0,Bv2*rho0)                    &
                              ! These are the extra J terms
                              ! + v*tauIC/(rho0_corr*rho0_corr)*Bv_parderiv(rho0)*gradprod(rho0*T0,Psi0)                                &
                              ! - v*tauIC/(rho0_corr*rho0_corr)*Bv_parderiv(rho0*T0)*gradprod(Psi0,rho0)                                &
                              ! + v*tauIC*gamma*(Bv_parderiv(T0)/rho0_corr-Bv_parderiv(rho0)*T0/(rho0_corr*rho0_corr))*gradprod(Psi0,rho0)   &
                              ! - v*tauIC*gamma*Bv_parderiv(rho0)*(gradprod(Psi0,T0)/rho0_corr-gradprod(Psi0,rho0)*T0/(rho0_corr*rho0_corr)) &
                              )

      amat_semianalytic(var_T, var_T) = amat_semianalytic(var_T, var_T) - tstep*theta*0.5d0*(                                       &
                                        v*tauIC*gamma/(Bv2*Bv2*rho0_corr)*(T*Bv_pbrack(rho0*T0,Bv2*rho0)+T0*Bv_pbrack(rho0*T,Bv2*rho0))  &
                                      ! Extra J terms - for later
                                      ! + v*tauIC/(rho0_corr*rho0_corr)*Bv_parderiv(rho0)*gradprod(Psi0,rho0 * T)                               &
                                      ! - v*tauIC/(rho0_corr*rho0_corr)*Bv_parderiv(rho0*T)*gradprod(Psi0,rho0)                                 &
                                      ! + v*tauIC*gamma*(Bv_parderiv(T)/rho0_corr-Bv_parderiv(rho0)*T/(rho0_corr*rho0_corr))*gradprod(Psi0,rho0)     &
                                      ! - v*tauIC*gamma*Bv_parderiv(rho0)*(gradprod(Psi0,T)/rho0_corr-gradprod(Psi0,rho0)*T/(rho0_corr*rho0_corr))   &
                                      )
                                      ! Extra J terms - for later
      ! amat_semianalytic(var_T, var_Psi) = amat_semianalytic(var_T, var_Psi) - tstep*theta*0.5d0*(                                   &
      !                                     v*tauIC/(rho0_corr*rho0_corr)*Bv_parderiv(rho0)*gradprod(Psi,rho0*T0)                               &
      !                                   - v*tauIC/(rho0_corr*rho0_corr)*Bv_parderiv(rho0*T0)*gradprod(Psi,rho0)                               &
      !                                   + v*tauIC*gamma*(Bv_parderiv(T0)/rho0_corr-Bv_parderiv(rho0)*T0/(rho0_corr*rho0_corr))*gradprod(Psi,rho0)  &
      !                                   - v*tauIC*gamma*Bv_parderiv(rho0)*(gradprod(Psi,T0)/rho0_corr-gradprod(Psi,rho0)*T0/(rho0_corr*rho0_corr)) &
      !                                   )
      amat_semianalytic(var_T, var_rho) = amat_semianalytic(var_T, var_rho) - tstep*theta*0.5d0*(                         &
                                          v*tauIC*gamma*T0/(Bv2*Bv2*rho0_corr)*(-drho0_corr_dn*rho/rho0_corr*Bv_pbrack(rho0*T0,Bv2*rho0)+Bv_pbrack(T0*rho,Bv2*rho0)+Bv_pbrack(T0*rho0,Bv2*rho)) &
                                        ! Extra J terms - for later
                                        ! + v*tauIC/(rho0_corr*rho0_corr)*(-2.d0*drho0_corr_dn*rho/rho0_corr*Bv_parderiv(rho0)*gradprod(rho0*T0,Psi0)+Bv_parderiv(rho)*gradprod(Psi0,rho0*T0)+Bv_parderiv(rho0)*gradprod(Psi0,rho*T0))  &
                                        ! - v*tauIC/(rho0_corr*rho0_corr)*(-2.d0*drho0_corr_dn*rho/rho0_corr*Bv_parderiv(rho0*T0)*gradprod(Psi0,rho0)+Bv_parderiv(rho*T0)*gradprod(Psi0,rho0)+Bv_parderiv(rho0*T0)*gradprod(Psi0,rho))  &
                                        ! + v*tauIC*gamma*((-drho0_corr_dn*rho/(rho0_corr*rho0_corr)*Bv_parderiv(T0)+2.d0*T0*drho0_corr_dn*rho/(rho0_corr*rho0_corr*rho0_corr)*Bv_parderiv(rho0)-T0/(rho0_corr*rho0_corr)*Bv_parderiv(rho))*gradprod(Psi0,rho0)  &
                                        ! + (Bv_parderiv(T0)/rho0_corr-T0/(rho0_corr*rho0_corr)*Bv_parderiv(rho0))*gradprod(Psi0,rho))  &
                                        ! - v*tauIC*gamma*(Bv_parderiv(rho)*(gradprod(Psi0,T0)/rho0_corr-gradprod(Psi0,rho0)*T0/(rho0_corr*rho0_corr)) &
                                        ! + Bv_parderiv(rho0)*(-drho0_corr_dn*rho/(rho0_corr*rho0_corr)*gradprod(Psi0,T0)+ 2.d0*T0*drho0_corr_dn*rho/(rho0_corr*rho0_corr*rho0_corr)*gradprod(Psi0,rho0) - T0/(rho0_corr*rho0_corr)*gradprod(Psi0,rho))) &
                                        )
                                        
    end if

    !###################################################################################################
    !#  Parallel Momentum Equation                                                                     #
    !#                                                                                                 #
    !#    Missing terms:                                                                               #
    !#      - rho inprod(Psi, dPhi_dt)                                                                 #
    !#      - rho omega x v (except E x B advection of v_par when vpar_ExB = 1)                        #
    !#      - v_ExB div(rho v)                                                                         #
    !#      - v_ExB d(rho)_dt                                                                          #
    !#                                                                                                 #
    !#    Comments:                                                                                    #
    !#      - hyper-viscosity seems to be destabilising                                                #
    !###################################################################################################
    if (with_vpar) then
      rhs_semianalytic(var_vpar) = tstep*(vpar2/2.0 * Bv_parderiv(v*rho0)                                     &     ! 1/2 rho grad(v^2)  6
                                 - vpar2*Bv_pbrack(Psi0, rho0*v)/2.0                                          &     ! 1/2 rho grad(v^2)  7
                                 - v*div_rhov0*vpar0*B2                                                       &     ! vpar div(rho v)  4
                                 - vpar_ExB*v*rho0*B2*Bv_pbrack(vpar0, Phi0)/Bv2                              &     ! rho B2 (v_ExB . grad vpar)
                                 - visco_par*gradprod(v, vpar0)                                               &     ! ad-hoc parallel viscosity  10
                                 - (visco_par_par-visco_par)*B0_parderiv(v)*B0_parderiv(vpar0)/B2             &     ! ad-hoc parallel viscosity
                                 - visco_par_num*Lap(v)*Lap(vpar0))                                           &     ! ad-hoc parallel hyper viscosity
                                 + zeta*v*B2*rho0*delta_vpar                                                  &     ! rho B2 d(vpar)_dt  1
                                 + zeta*v*B2*delta_rho*vpar0                                                  &     ! vpar B2 d(rho)_dt  3
                                 + zeta*v*Bv2*inprod(Psi0,delta_Psi)*rho0*vpar0                                     ! 1/2 rho vpar d(B2)_dt  2

                                                                                                              
      amat_semianalytic(var_vpar, var_Psi)  = (1.0 + zeta)*v*B2_psi*rho0*vpar0/2.0                            &     ! 1/2 rho vpar d(B2)_dt
                                            - tstep*theta*(vpar2_Psi*Bv_parderiv(v*rho0)/2.0                  &     ! 1/2 rho grad(v^2)
                                            - vpar2*Bv_pbrack(Psi, rho0*v)/2.0                                &     ! 1/2 rho grad(v^2)
                                            - vpar2_Psi*Bv_pbrack(Psi0, rho0*v)/2.0                           &     ! 1/2 rho grad(v^2)
                                            - v*div_rhov_Psi*vpar0*B2                                         &     ! vpar div(rho v)
                                            - v*div_rhov0*vpar0*B2_psi                                        &     ! vpar div(rho v)
                                            - vpar_ExB*v*rho0*B2_psi*Bv_pbrack(vpar0, Phi0)/Bv2               &     ! rho B2 (v_ExB . grad vpar)
                                            - (visco_par_par-visco_par)*gradDgrad_par(v,vpar0))                     ! ad-hoc parallel viscosity                                                                 

      amat_semianalytic(var_vpar, var_Phi)  = -tstep*theta*(vpar2_Phi/2.0 * Bv_parderiv(v*rho0)               &     ! 1/2 rho grad(v^2) 
                                            - vpar2_Phi*Bv_pbrack(Psi0, rho0*v)/2.0                           &     ! 1/2 rho grad(v^2)
                                            - v*div_rhov_Phi*vpar0*B2                                         &     ! vpar div(rho v)
                                            - vpar_ExB*v*rho0*B2*Bv_pbrack(vpar0, Phi)/Bv2)                         ! rho B2 (v_ExB . grad vpar)

      amat_semianalytic(var_vpar, var_rho)  = (1.d0 + zeta)*v*B2*rho*vpar0                                    &     ! rho B2 d(v_par)_dt  ! I think this is vpar B2 d(rho)_dt
                                            - tstep*theta*(vpar2/2.0 * Bv_parderiv(v*rho)                     &     ! 1/2 rho grad(v^2)
                                            - vpar2*Bv_pbrack(Psi0, rho*v)/2.0                                &     ! 1/2 rho grad(v^2)
                                            - v*div_rhov_rho*vpar0*B2                                         &     ! vpar div(rho v)
                                            - vpar_ExB*v*rho*B2*Bv_pbrack(vpar0, Phi0)/Bv2)                         ! rho B2 (v_ExB . grad vpar)
                                                                                                              
      amat_semianalytic(var_vpar, var_vpar) = (1.d0 + zeta)*v*B2*rho0*vpar                                    &     ! rho B2 d(v_par)_dt                                                                                  
                                            - tstep*theta*(vpar2_vpar/2.0 * Bv_parderiv(v*rho0)               &     ! 1/2 rho grad(v^2)     
                                            - vpar2_vpar*Bv_pbrack(Psi0, rho0*v)/2.0                          &     ! 1/2 rho grad(v^2)
                                            - v*div_rhov_vpar*vpar0*B2                                        &     ! vpar div(rho v)
                                            - v*div_rhov0*vpar*B2                                             &     ! vpar div(rho v)
                                            - vpar_ExB*v*rho0*B2*Bv_pbrack(vpar, Phi0)/Bv2                    &     ! rho B2 (v_ExB . grad vpar)
                                            - visco_par*gradprod(v, vpar)                                     &     ! ad-hoc parallel viscosity
                                            - (visco_par_par-visco_par)*B0_parderiv(v)*B0_parderiv(vpar)/B2   &     ! ad-hoc parallel viscosity
                                            - visco_par_num*Lap(v)*Lap(vpar))                                       ! ad-hoc parallel hyper viscosity

      if (with_TiTe) then                                                                              
        rhs_semianalytic(var_vpar) = rhs_semianalytic(var_vpar)                                               &            
                                   - tstep * (v*Bv_parderiv(rho0*(T0_i+T0_e))                                 &     ! grad(p) component
                                   + v*Bv_pbrack(rho0*(T0_i+T0_e),Psi0))                                            ! grad(p) component
                                                                                                              
        amat_semianalytic(var_vpar, var_Psi) = amat_semianalytic(var_vpar, var_Psi)                           &     
                                             + tstep*theta*(v*Bv_pbrack(rho0*(T0_i+T0_e),Psi))                      ! grad(p) component
                                                                                                              
        amat_semianalytic(var_vpar, var_rho) = amat_semianalytic(var_vpar, var_rho)                           &       
                                             + tstep*theta*(v*Bv_parderiv(rho*(T0_i+T0_e))                    &     ! grad(p) component
                                             + v*Bv_pbrack(rho*(T0_i+T0_e),Psi0))                                   ! grad(p) component
                                                                                                              
        amat_semianalytic(var_vpar, var_Ti)  = tstep*theta*(v*Bv_parderiv(rho0*T_i)                    &     ! grad(p) component
                                             + v*Bv_pbrack(rho0*T_i,Psi0))                                   ! grad(p) component
                                                                                                              
        amat_semianalytic(var_vpar, var_Te)  = tstep*theta*(v*Bv_parderiv(rho0*T_e)                    &     ! grad(p) component
                                             + v*Bv_pbrack(rho0*T_e,Psi0))                                   ! grad(p) component
      else                                                                                                      
         rhs_semianalytic(var_vpar) = rhs_semianalytic(var_vpar)                                              &            
                                    - tstep * (v*Bv_parderiv(rho0*T0)                                         &     ! grad(p) component  8
                                    + v*Bv_pbrack(rho0*T0,Psi0)                                               &     ! grad(p) component  9 ! Why the sign change???!!!
                                    - v*tauIC*div_rhov0*inprod(T0*rho0,Psi0)/(2.d0*rho0_corr)                 &     ! v_* div(rho v)
                                    - tauIC*Bv_pbrack(T0*rho0,v/Bv2)*inprod(Phi0,Psi0)/4.d0                   &     ! v_* grad(v_ExB)
                                    + v*tauIC/(4.d0*Bv2)*(Bv_pbrack(T0*rho0,Psi0)*w0 - Bv_pbrack(T0*rho0,Phi0)*zj0                  &   ! v_* grad(v_ExB)
                                    - inprod(T0*rho0,Bv_pbrack(Phi0,Psi0)) + inprod(T0*rho0,Bv2)*Bv_pbrack(Phi0,Psi0)/(2.d0*Bv2))   &   ! v_* grad(v_ExB)
                                    - v*tauIC/(4.d0*Bv2*Bv2)*(Bv_pbrack(T0*rho0,Bv2)*inprod(Phi0,Psi0) - inprod(T0*rho0,Bv2)*Bv_pbrack(Phi0,Psi0)/2.d0  &  ! v_* grad(v_ExB)
                                    + Bv_parderiv(Bv2)*inprod(T0*rho0,Phi0) - Bv_pbrack(T0*rho0,Phi0)*inprod(Bv2,Psi0))                                 &  ! v_* grad(v_ExB)
                                    - v*tauIC/(2.d0*Bv2)*(inprod(T0*rho0,dx(chi))*dx(Phi0) + inprod(T0*rho0,dy(chi))*dy(Phi0)               &  ! v_* grad(v_ExB)
                                    + inprod(T0*rho0,dp(chi)/R)*dp(Phi0)/R - inprod(T0*rho0,Bv2)*Bv_parderiv(Phi0)/(2.d0*Bv2))              &  ! v_* grad(v_ExB)
                                    - v*tauIC/(2.d0*Bv2*R*R*R)*(dp(T0*rho0)-Bv_parderiv(T0*rho0)*dp(chi)/Bv2)*(dx(chi)*dp(Phi0)-dp(chi)*dx(Phi0))  &  ! v_* grad(v_ExB)
                                    ) &
                                    - zeta*v*tauIC*(delta_rho/rho0_corr)*inprod(rho0*T0,Psi0)/2.d0                  ! v_* B2 d(rho)/dt
                                                                                                              
         amat_semianalytic(var_vpar, var_Psi) = amat_semianalytic(var_vpar, var_Psi)                          &   
                                              + tstep*theta*(v*Bv_pbrack(rho0*T0,Psi)                         &     ! grad(p) component
                                              - v*tauIC*(div_rhov0*inprod(T0*rho0,Psi) + div_rhov_Psi*inprod(T0*rho0,Psi0))/(2.d0*rho0_corr)  &   ! v_* div(rho v)
                                              - tauIC*Bv_pbrack(T0*rho0,v/Bv2)*inprod(Phi0,Psi)/4.d0          &     ! v_* grad(v_ExB)
                                              + v*tauIC/(4.d0*Bv2)*(Bv_pbrack(T0*rho0,Psi)*w0                                               &   ! v_* grad(v_ExB)
                                              - inprod(T0*rho0,Bv_pbrack(Phi0,Psi)) + inprod(T0*rho0,Bv2)*Bv_pbrack(Phi0,Psi)/(2.d0*Bv2))   &   ! v_* grad(v_ExB)
                                              - v*tauIC/(4.d0*Bv2*Bv2)*(Bv_pbrack(T0*rho0,Bv2)*inprod(Phi0,Psi) - inprod(T0*rho0,Bv2)*Bv_pbrack(Phi0,Psi)/2.d0  &  ! v_* grad(v_ExB)
                                              - Bv_pbrack(T0*rho0,Phi0)*inprod(Bv2,Psi))                                                                        &  ! v_* grad(v_ExB)
                                              )

         amat_semianalytic(var_vpar, var_Phi) = amat_semianalytic(var_vpar, var_Phi)                                      &
                                              + tstep*theta*(-v*tauIC*div_rhov_Phi*inprod(T0*rho0,Psi0)/(2.d0*rho0_corr)  &   ! v_* div(rho v)
                                              - tauIC*Bv_pbrack(T0*rho0,v/Bv2)*inprod(Phi,Psi0)/4.d0                      &   ! v_* grad(v_ExB)
                                              + v*tauIC/(4.d0*Bv2)*(- Bv_pbrack(T0*rho0,Phi)*zj0                                            &   ! v_* grad(v_ExB)
                                              - inprod(T0*rho0,Bv_pbrack(Phi,Psi0)) + inprod(T0*rho0,Bv2)*Bv_pbrack(Phi,Psi0)/(2.d0*Bv2))   &   ! v_* grad(v_ExB)
                                              - v*tauIC/(4.d0*Bv2*Bv2)*(Bv_pbrack(T0*rho0,Bv2)*inprod(Phi,Psi0) - inprod(T0*rho0,Bv2)*Bv_pbrack(Phi,Psi0)/2.d0  &  ! v_* grad(v_ExB)
                                              + Bv_parderiv(Bv2)*inprod(T0*rho0,Phi) - Bv_pbrack(T0*rho0,Phi)*inprod(Bv2,Psi0))                                 &  ! v_* grad(v_ExB)
                                              - v*tauIC/(2.d0*Bv2)*(inprod(T0*rho0,dx(chi))*dx(Phi) + inprod(T0*rho0,dy(chi))*dy(Phi)               &  ! v_* grad(v_ExB)
                                              + inprod(T0*rho0,dp(chi)/R)*dp(Phi)/R - inprod(T0*rho0,Bv2)*Bv_parderiv(Phi)/(2.d0*Bv2))              &  ! v_* grad(v_ExB)
                                              - v*tauIC/(2.d0*Bv2*R*R*R)*(dp(T0*rho0)-Bv_parderiv(T0*rho0)*dp(chi)/Bv2)*(dx(chi)*dp(Phi)-dp(chi)*dx(Phi))  &  ! v_* grad(v_ExB)
                                              )
         
                                                                                                                   
         amat_semianalytic(var_vpar, var_rho) = amat_semianalytic(var_vpar, var_rho)                          & 
                                              + tstep*theta*(v*Bv_parderiv(rho*T0)                            &     ! grad(p) component
                                              + v*Bv_pbrack(rho*T0,Psi0)                                      &     ! grad(p) component
                                              - v*tauIC*(div_rhov_rho*inprod(T0*rho0,Psi0) + div_rhov0*inprod(T0*rho,Psi0) - div_rhov0*inprod(T0*rho0,Psi0)*drho0_corr_dn*rho/rho0_corr)/(2.d0*rho0_corr)  & ! v_* div(rho v)
                                              - tauIC*Bv_pbrack(T0*rho,v/Bv2)*inprod(Phi0,Psi0)/4.d0          &     ! v_* grad(v_ExB)
                                              + v*tauIC/(4.d0*Bv2)*(Bv_pbrack(T0*rho,Psi0)*w0 - Bv_pbrack(T0*rho,Phi0)*zj0                  &   ! v_* grad(v_ExB)
                                              - inprod(T0*rho,Bv_pbrack(Phi0,Psi0)) + inprod(T0*rho,Bv2)*Bv_pbrack(Phi0,Psi0)/(2.d0*Bv2))   &   ! v_* grad(v_ExB)
                                              - v*tauIC/(4.d0*Bv2*Bv2)*(Bv_pbrack(T0*rho,Bv2)*inprod(Phi0,Psi0) - inprod(T0*rho,Bv2)*Bv_pbrack(Phi0,Psi0)/2.d0  &  ! v_* grad(v_ExB)
                                              + Bv_parderiv(Bv2)*inprod(T0*rho,Phi0) - Bv_pbrack(T0*rho,Phi0)*inprod(Bv2,Psi0))                                 &  ! v_* grad(v_ExB)
                                              - v*tauIC/(2.d0*Bv2)*(inprod(T0*rho,dx(chi))*dx(Phi0) + inprod(T0*rho,dy(chi))*dy(Phi0)                 &  ! v_* grad(v_ExB)
                                              + inprod(T0*rho,dp(chi)/R)*dp(Phi0)/R - inprod(T0*rho,Bv2)*Bv_parderiv(Phi0)/(2.d0*Bv2))                &  ! v_* grad(v_ExB)
                                              - v*tauIC/(2.d0*Bv2*R*R*R)*(dp(T0*rho)-Bv_parderiv(T0*rho)*dp(chi)/Bv2)*(dx(chi)*dp(Phi0)-dp(chi)*dx(Phi0))    &  ! v_* grad(v_ExB)
                                              ) &
                                              - (1.d0+zeta)*v*tauIC*(rho/rho0_corr)*inprod(T0*rho0,Psi0)/2.d0       ! v_* B2 d(rho)/dt

         amat_semianalytic(var_vpar, var_vpar) = amat_semianalytic(var_vpar, var_vpar)                                      & 
                                               + tstep*theta*(-v*tauIC*div_rhov_vpar*inprod(T0*rho0,Psi0)/(2.d0*rho0_corr))    ! v_* div(rho v)
                                               
                                                                                                                   
         amat_semianalytic(var_vpar, var_T)   = tstep*theta*(v*Bv_parderiv(rho0*T)                            &     ! grad(p) component
                                              + v*Bv_pbrack(rho0*T,Psi0)                                      &     ! grad(p) component
                                              + v*div_rhov_T*vpar0*B2                                         &     ! vpar div(rho v)
                                              - v*tauIC*(div_rhov_T*inprod(T0*rho0,Psi0) + div_rhov0*inprod(T*rho0,Psi0))/(2.d0*rho0_corr)  &   ! v_* div(rho v)
                                              - tauIC*Bv_pbrack(T*rho0,v/Bv2)*inprod(Phi0,Psi0)/4.d0          &     ! v_* grad(v_ExB)
                                              + v*tauIC/(4.d0*Bv2)*(Bv_pbrack(T*rho0,Psi0)*w0 - Bv_pbrack(T*rho0,Phi0)*zj0                  &   ! v_* grad(v_ExB)
                                              - inprod(T*rho0,Bv_pbrack(Phi0,Psi0)) + inprod(T*rho0,Bv2)*Bv_pbrack(Phi0,Psi0)/(2.d0*Bv2))   &   ! v_* grad(v_ExB)
                                              - v*tauIC/(4.d0*Bv2*Bv2)*(Bv_pbrack(T*rho0,Bv2)*inprod(Phi0,Psi0) - inprod(T*rho0,Bv2)*Bv_pbrack(Phi0,Psi0)/2.d0  &  ! v_* grad(v_ExB)
                                              + Bv_parderiv(Bv2)*inprod(T*rho0,Phi0) - Bv_pbrack(T*rho0,Phi0)*inprod(Bv2,Psi0))                                 &  ! v_* grad(v_ExB)
                                              - v*tauIC/(2.d0*Bv2)*(inprod(T*rho0,dx(chi))*dx(Phi0) + inprod(T*rho0,dy(chi))*dy(Phi0)                 &  ! v_* grad(v_ExB)
                                              + inprod(T*rho0,dp(chi)/R)*dp(Phi0)/R - inprod(T*rho0,Bv2)*Bv_parderiv(Phi0)/(2.d0*Bv2))                &  ! v_* grad(v_ExB)
                                              - v*tauIC/(2.d0*Bv2*R*R*R)*(dp(T*rho0)-Bv_parderiv(T*rho0)*dp(chi)/Bv2)*(dx(chi)*dp(Phi0)-dp(chi)*dx(Phi0))    &  ! v_* grad(v_ExB)
                                              )

         amat_semianalytic(var_vpar, var_w)   = tstep*theta*v*tauIC/(4.d0*Bv2)*(Bv_pbrack(T0*rho0,Psi0)*w)    ! v_* grad(v_ExB)
         
         amat_semianalytic(var_vpar, var_zj)  = -tstep*theta*v*tauIC/(4.d0*Bv2)*(Bv_pbrack(T0*rho0,Phi0)*zj)   ! v_* grad(v_ExB)

      end if 
    endif

    ! Expansion of differential operators
    do i_var = 1, n_var
      if ((associated(rhs_semianalytic(i_var)%operand1)) .and. (associated(rhs_semianalytic(i_var)%operand2))) then
        rhs_semianalytic(i_var) = Dexpand(deepcopy(rhs_semianalytic(i_var)))
      endif
      do j_var = 1, n_var  
        if ((associated(amat_semianalytic(i_var, j_var)%operand1)) .and. (associated(amat_semianalytic(i_var, j_var)%operand2))) then
          amat_semianalytic(i_var, j_var) = Dexpand(deepcopy(amat_semianalytic(i_var, j_var)))
        endif
      enddo
    enddo
    ea_Bv2x = Dexpand(deepcopy(dx(a_Bv2))); ea_Bv2y = Dexpand(deepcopy(dy(a_Bv2))); ea_Bv2p = Dexpand(deepcopy(dp(a_Bv2)))
  end subroutine init_equations
  
  subroutine init_eq_struct()
    use data_structure, only: nbthreads
    implicit none
    integer :: i
    
    if (.not. allocated(thread_eq)) then
      allocate(thread_eq(nbthreads))
      do i=1,nbthreads
        allocate(thread_eq(i)%eq(2*n_var+40,0:n_order-1,0:n_order-1,0:n_order-1,4))
      end do
    end if
  end subroutine init_eq_struct
  
  subroutine get_varnames(varnames)
    implicit none
    character(8), dimension(n_var), intent(out) :: varnames
      
    varnames(var_Psi)    = " var_Psi"
    varnames(var_Phi)    = " var_Phi"
    varnames( var_zj)    = "  var_zj"
    varnames(  var_w)    = "   var_w"
    varnames(var_rho)    = " var_rho"
    if (with_vpar) then
      varnames(var_vpar) = "var_vpar"
    endif
    if (with_TiTe) then
      varnames( var_Ti)    = "  var_Ti"
      varnames( var_Te)    = "  var_Te"
    else
      varnames( var_T)     = "   var_T"
    endif
  end subroutine get_varnames

  subroutine get_aux(aux,varnames)
    implicit none
    type(algexpr), dimension(n_aux), intent(out) :: aux
    character(19), dimension(n_aux), intent(out) :: varnames
    integer      :: i
    character(2) :: num
    
    aux = (/ a_Bv2, ea_Bv2x, ea_Bv2y, ea_Bv2p, a_B2 /)
    varnames = (/ "eq(var_Bv2,0,0,0,:)", "eq(var_Bv2,1,0,0,:)", "eq(var_Bv2,0,1,0,:)", "eq(var_Bv2,0,0,1,:)", "eq( var_B2,0,0,0,:)" /)
  end subroutine get_aux
  
  type(algexpr) function Bv_pbrack(a,b)
    implicit none
    type(algexpr), intent(in) :: a, b
  
    Bv_pbrack = ((dy(a)*dp(b) - dp(a)*dy(b))*dx(chi) + (dp(a)*dx(b) - dx(a)*dp(b))*dy(chi) + (dx(a)*dy(b) - dy(a)*dx(b))*dp(chi))/R
  end function Bv_pbrack
  
  type(algexpr) function Bv_parderiv(a)
    implicit none
    type(algexpr), intent(in) :: a
    
    Bv_parderiv = dx(a)*dx(chi) + dy(a)*dy(chi) + dp(a)*dp(chi)/(R*R)
  end function Bv_parderiv
  
  type(algexpr) function B0_parderiv(a)
    implicit none
    type(algexpr), intent(in) :: a
    
    B0_parderiv = Bv_parderiv(a) + Bv_pbrack(a,Psi0)
  end function B0_parderiv
  
  type(algexpr) function B_parderiv(a)
    implicit none
    type(algexpr), intent(in) :: a
    
    B_parderiv = Bv_pbrack(a,Psi)
  end function B_parderiv
  
  type(algexpr) function gradprod(a,b)
    implicit none
    type(algexpr), intent(in) :: a, b
    
    gradprod = dx(a)*dx(b) + dy(a)*dy(b) + dp(a)*dp(b)/(R*R)
  end function gradprod

  type(algexpr) function inprod(a,b)
    implicit none
    type(algexpr), intent(in) :: a, b
  
    inprod = gradprod(a,b) - Bv_parderiv(a)*Bv_parderiv(b)/Bv2
  end function inprod
  
  type(algexpr) function gradgrad_perp(a,b)
    implicit none
    type(algexpr), intent(in) :: a, b
  
    gradgrad_perp = gradprod(a,b) - B0_parderiv(a)*B0_parderiv(b)/B2
  end function gradgrad_perp
  
  type(algexpr) function gradDgrad_par(a,b)
    implicit none
    type(algexpr), intent(in) :: a, b
    
    gradDgrad_par = (B_parderiv(a)*B0_parderiv(b) + B0_parderiv(a)*B_parderiv(b) - 2.d0*Bv2*inprod(Psi0,Psi)*B0_parderiv(a)*B0_parderiv(b)/B2)/B2
  end function gradDgrad_par
  
  type(algexpr) function Lap(a)
    implicit none
    type(algexpr), intent(in) :: a
    
    Lap = dx(R*dx(a))/R + dy(dy(a)) + dp(dp(a))/(R*R)
  end function Lap
  
  type(algexpr) function pLap(a)
    implicit none
    type(algexpr), intent(in) :: a
    
    pLap = Lap(a) - Bv_parderiv(Bv_parderiv(a)/Bv2)
  end function pLap
end module mod_equations
