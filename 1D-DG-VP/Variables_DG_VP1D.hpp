// Emacs will be in -*- Mode: c++ -*-
//--------------------------------------------------------//
//                                                        //
//         AUTHOR : Francis FILBET                        //
//         E-MAIL : filbet@math.univ-toulouse.fr          //
//         ORGANISM : IMT, University of Toulouse         //
//         CREATION           :  04/07/25                 //
//         MODIFICATION       :  04/07/25                 //
//         MODIFIED BY Myself :  21/08/25                 //
//         E-MAIL : francis.filbet@math.univ-toulouse.fr  //
//                                                        //
//--------------------------------------------------------//

#ifndef VARIABLES_DG_VP1D_HPP_
#define VARIABLES_DG_VP1D_HPP_

#include "Mesh.hpp"
#include "Physics.hpp"
#include "PoissonLDG_1D.hpp"

//******************************************************************
/*!
 * \file Variables_DG_VP1D.hpp
 * \brief Unknowns of the 1D1V Vlasov-Poisson system and time scheme
 */
//******************************************************************

/*! \class Variables_DG_VP1D
 *  \brief 1D1V Vlasov-Poisson solver: Hermite basis in velocity, DG basis in space
 *
 *  The distribution function f(t,x,v) is expanded as
 *
 *      f(t,x,v) = sum_p sum_m  c[p][m](t) * H_p(v) * pn(x,m)
 *
 *  where H_p is the p-th (rescaled) Hermite function in velocity, and
 *  pn(.,m) is the m-th Legendre-type polynomial (degree m, m = 0.._mp) on
 *  each spatial cell of a Discontinuous Galerkin mesh in x (class Mesh).
 *  The 3D array of coefficients c[p][m][k] (p = Hermite index, m = DG
 *  polynomial degree, k = cell index) is what gets evolved in time;
 *  everything else (density, momentum, energy, the field, diagnostics)
 *  is read off it.
 *
 *  Time stepping (solve_transport) is an SSP-RK2 (Heun) scheme applied to
 *  the split system: a DG transport step in x for each Hermite mode p
 *  (with a global Lax-Friedrichs flux) coupled to a Poisson solve for the
 *  self-consistent electric field E(t,x), itself expanded in the same DG
 *  basis and computed by the class PoissonLDG_1D.
 *
 *  The three built-in initial conditions (see initialise()) are classic
 *  Vlasov-Poisson benchmarks: Landau damping, the two-stream instability,
 *  and a bump-on-tail distribution.
 */

class Variables_DG_VP1D {

public:

  //******************************************************************
  /*!
   * \brief Constructor: allocates every array used by the solver (state
   *        coefficients, fields, diagnostics scratch space)
   * \param msh mesh and DG basis
   * \param pois Poisson solver
   * \param phys physical parameters
   */
  Variables_DG_VP1D(Mesh* msh, PoissonLDG_1D* pois, Physics* phys) : _msh(msh), _pois(pois)
  {
    cout << "-------------------------------------------------------------------------------------\n";
    cout << "                                                                                     \n";
    cout << "- Mathematical Model  : DG approximation of transport equation                      -\n";
    cout << "-------------------------------------------------------------------------------------\n";

    // mesh sizes in x and v
    _nx      = _msh->nx();      // number of DG cells in x
    _Np      = _msh->nv();      // number of Hermite modes in v (p = 0.._Np-1)
    _mp      = _msh->mp();      // DG polynomial degree per cell (m = 0.._mp)

    _xmin    = _msh->xmin();
    _xmax    = _msh->xmax();

    _vmin    = _msh->vmin();
    _vmax    = _msh->vmax();

    _lambda2 = phys->lambda*phys->lambda;
    _delta   = phys->delta;

    // Electric field E and potential phi, expanded in the DG basis
    // (mp+1 modes per cell, cells indexed 0.._nx-1, plus ghost cells -1
    // and _nx used to store the periodic wrap-around copies).
    // The 0/1 suffix pairs (_E0/_E1, _phi0/_phi1) hold the field at the
    // two Runge-Kutta sub-stage times within a single solve_transport()
    // call; _E/_phi hold the field at the end of the full time step.
    //----------------------------------------
    _E       = dmatrix(0,_mp,-1,_nx);
    _E0      = dmatrix(0,_mp,-1,_nx);
    _E1      = dmatrix(0,_mp,-1,_nx);
    _phi     = dmatrix(0,_mp,-1,_nx);
    _phi0    = dmatrix(0,_mp,-1,_nx);
    _phi1    = dmatrix(0,_mp,-1,_nx);

    _den     = dmatrix(0,_mp,0,_nx-1);   // charge density rho, DG-expanded
    _Fm      = dvector(0,3);             // first 4 Fourier modes of E (diagnostic)

    // State of the Vlasov equation: the Hermite-DG coefficients c[p][m][k].
    // _crit[p] flags whether Hermite mode p is still "active" (see
    // adaptive()); _c0 holds the state at the start of a time step, _c1
    // is the scratch array for the intermediate RK stage.
    //-------------------------------------------------------
    _crit = ivector(-1,_Np);
    _crit0= ivector(-1,_Np);
    // ---> to solve the Vlasov equation in solve_transport
    _c1   = dtensor(-1,_Np,0,_mp,-1,_nx);
    _c0   = dtensor(-1,_Np,0,_mp,-1,_nx);

    // highest Hermite mode currently kept active by adaptive(); starts
    // at the maximum (all modes active) until initialise() calls
    // adaptive() to (possibly) shrink it.
    //-------------------------------------
    _nhb_max = _Np-1;

    // scratch space for diagnostic(): reconstructing f(x,v) on a phase
    // space mesh, and the per-cell macroscopic moments (mass, momentum,
    // kinetic + potential energy) it writes to file.
    //-------------------------
    // --> project the PDF on a phase space mesh
    _tmp_diag  = dtensor(0,_mp,0,_nx-1,0,_Np);
    _tmp_diag1 = dvector(0,_nx-1);   // per-cell density
    _tmp_diag2 = dvector(0,_nx-1);   // per-cell momentum
    _tmp_diag3 = dvector(0,_nx-1);   // per-cell kinetic energy
    _tmp_diag4 = dvector(0,_nx-1);   // per-cell potential energy (E^2)
    _tmp_diag5 = dvector(0,_nx-1);   // per-cell L-infinity norm of E

    // --> Hermite basis values at the velocity grid points, updated by
    //     the 3-term recursion in initialise()/diagnostic() (_hp is the
    //     current mode, _hp_1/_hp_2 the previous two, needed to build it)
    _hp        = dvector(0,_Np);
    _hp_1      = dvector(0,_Np);
    _hp_2      = dvector(0,_Np);

    // Small (size mp+1 <= 4) scratch buffers holding one cell's worth of
    // DG coefficients, reused throughout solve_transport()/diagnostic()
    // to avoid reallocating on every access.
    ak         = dvector(0,_mp);
    ak1        = dvector(0,_mp);
    ak_1       = dvector(0,_mp);
  }

  //******************************************************************
  /*!
   * \brief Destructor
   */

  ~Variables_DG_VP1D()
  {}

  //******************************************************************
  /*!
   * \brief Initialise the distribution function coefficients c0[p][m][k]
   *        with one of three classic Vlasov-Poisson benchmarks, then
   *        prepare everything needed to start time-stepping:
   *          num = 0 -> Landau damping
   *          num = 1 -> two-stream instability
   *          num = 2 -> bump-on-tail instability
   *
   *        All three cases share the same construction: the spatial part
   *        f(x,v=const) = 1 + delta*cos(kx*x) (density perturbation) is
   *        expanded exactly in the DG basis via _msh->fint(), then multiplied,
   *        mode by mode, by a target velocity profile expanded in the
   *        Hermite basis through the standard 3-term recursion
   *          H_0 = 1, H_1 = v, sqrt(p+1)*H_{p+1} = v*H_p - sqrt(p)*H_{p-1}
   *        (here computed on the velocity grid and projected onto H_p by
   *        numerical quadrature in j, since the target profiles below are
   *        not themselves pure Hermite functions).
   */

  void initialise(int num)
  {
    // truncate/recreate e.out (mass/momentum/energy history); diagnostic()
    // will then only ever append to it
    {   ofstream getE("e.out",ios::out);        }

    // start from f = 0 everywhere (including the -1/_nx ghost cells) and
    // mark every Hermite mode as active
    for (int p = -1; p <= _Np; p++) {
      _crit[p] = 2;
      for (int k = -1; k <= _nx; k++) {
	for (int m = 0; m <= _mp; m++){
	  _c0[p][m][k] = 0.;
	  _c1[p][m][k] = 0.;
	}}}

    double dv = (_vmax - _vmin)/_Np;
    double dx = (_xmax - _xmin)/_nx;
    double kx,xk,ctmp;
    double d1,vj,xi_j,vth;

    cout<<"Start initializing with test case    "<< num <<"\n";

    if ( num == 0 ) {

      //-------------------------------------------------------------------------------------
      // Landau damping: f0(x,v) = (1 + delta*cos(kx*x)) * Maxwellian(v; vth)
      //-------------------------------------------------------------------------------------

      cout <<"Test 0: Landau damping \n";

      _total_mass = 1.;
      vth         = 1.;                      // thermal velocity of the background Maxwellian
      kx          = 2*_mypi/(_xmax-_xmin);   // wavenumber of the density perturbation (1 period in the box)
      _vs0        = 1.;                      // velocity-space rescaling factor (see solve_transport)
      
      // p = 0 mode: exact DG projection of 1 + delta*cos(kx*x) onto pn(.,m)
      for (int k = 0; k < _nx; k++) {
	xk = _xmin + (k+0.5)*dx;
	// density
	for (int m = 0; m <= _mp; m++){
	  // exact integration for 1 + delta*cos(k*x) for conservation of energy
	  _c0[0][m][k] = _msh->fint(xk,dx,kx,m);
	  
	  if ( m == 2 ) {
	    _c0[0][m][k] -= _msh->fint(xk,dx,kx,0)/12.;
	  }
	  else if ( m == 3 ) {
	    _c0[0][m][k] -= _msh->fint(xk,dx,kx,1)*3./20.;
	  }

	  _c0[0][m][k] *= _delta*ai[m];

	}
	_c0[0][0][k] += 1.;
      }

      // p >= 1 modes: initialize the 3-term Hermite recursion (H_0=1, H_1=v)
      for (int j = 0; j <= _Np; j++) {
	_hp_1[j] = 1;
	_hp_2[j] = 0.; }

      for (int p = 1; p < _Np; p++) {
	// evaluate H_p on the velocity grid from H_{p-1}, H_{p-2}
	for (int j = 0; j <= _Np; j++) {
	  xi_j = _vmin + j*dv;

	  _hp[j] = (xi_j*_hp_1[j] - sqrt(p-1.)*_hp_2[j])/sqrt(p); }

	// project (target velocity profile) * (spatial density _c0[0])
	// onto Hermite mode p by quadrature over the velocity grid j;
	// _c0[0][m][i] here still holds the pure spatial factor computed
	// above, so this scales the same spatial shape by the profile's
	// p-th Hermite coefficient (a rectangle-rule integral in v)
	for (int i = 0; i < _nx; i++) {
	  for (int m = 0; m <= _mp; m++) {
	    _c0[p][m][i] = 0.;
	    for (int j = 0; j <= _Np; j++) {
	      vj = (_vmin + j*dv)*_vs0;
	      d1 = 0.5*vj*vj/(vth*vth);
	      _c0[p][m][i] += _hp[j]*_c0[0][m][i]*exp(-d1)/sqrt(2*_mypi*vth*vth);
	    }
	    _c0[p][m][i] *= dv*_vs0; }}

	// shift the recursion window for the next mode p+1
	for (int j = 0; j <= _Np; j++) {
	  _hp_2[j] = _hp_1[j];
	  _hp_1[j] = _hp[j]; }
      }
    }

    if ( num == 1 ) {
      //-------------------------------------------------------------------------------------
      // Two-stream instability: same construction as Landau damping above,
      // but with a density perturbation on 3 harmonics of kx and a target
      // velocity profile v^2*Maxwellian(v) (two counter-streaming beams)
      //-------------------------------------------------------------------------------------
      cout <<"Test 1: two stream instability \n";
      
      _total_mass = 12./7;
      vth         = 1.;
      kx          = 2*_mypi/(_xmax-_xmin);
      
      _vs0        = 1.;  
      
      for (int k = 0; k < _nx; k++) {
	xk = _xmin + (k+0.5)*dx;
	// density
	for (int m = 0; m <= _mp; m++){
	  // exact integration
	  ctmp = _msh->fint(xk,dx,kx,m) + (_msh->fint(xk,dx,2.*kx,m) + _msh->fint(xk,dx,3.*kx,m))/1.2;
	  
	  if ( m == 2 ) {
	    ctmp -= (_msh->fint(xk,dx,kx,0) + (_msh->fint(xk,dx,2.*kx,0) + _msh->fint(xk,dx,3.*kx,0))/1.2)/12.;
	  }
	  else if ( m == 3 ) {
	    ctmp -= (_msh->fint(xk,dx,kx,1) + (_msh->fint(xk,dx,2.*kx,1) + _msh->fint(xk,dx,3.*kx,1))/1.2)*3./20.;
	  }
	  ctmp *= _delta*ai[m];	
	  
	  if( m == 0 ){
	    ctmp += 1.;
	  }
	  
	  _c0[0][m][k] = ctmp*12./7.;
	}
      }
      
      // for the velocity variable (p >= 1)
      for (int j = 0; j <= _Np; j++) {
	_hp_1[j] = 1;
	_hp_2[j] = 0.; }
      
      for (int p = 1; p < _Np; p++) {
	// for the velocity variable
	for (int j = 0; j <= _Np; j++) {
	  xi_j = _vmin + j*dv;
	  _hp[j] = (xi_j*_hp_1[j] - sqrt(p-1.)*_hp_2[j])/sqrt(p); }
	
	for (int i = 0; i < _nx; i++) {
	  for (int m = 0; m <= _mp; m++) {
	    _c0[p][m][i] = 0.;
	    for (int j = 0; j <= _Np; j++) {
	      vj = (_vmin + j*dv)*_vs0;
	      d1 = 0.5*vj*vj/(vth*vth);
	      _c0[p][m][i] += _hp[j]*_c0[0][m][i]*(1+10*d1)*exp(-d1)/(6*sqrt(2*_mypi*vth*vth));
	    }
	    _c0[p][m][i] *= dv*_vs0; }}
	
	// update the hermite basis
	for (int j = 0; j <= _Np; j++) {
	  _hp_2[j] = _hp_1[j];
	  _hp_1[j] = _hp[j]; }
      }
    }
    
    
    if ( num == 2 ) {
      //-------------------------------------------------------------------------------------
      // Bump on the tail: same construction again, target velocity profile
      // is a two-temperature sum of Maxwellians -- a cold bulk (n0,T0) at
      // rest plus a warm minority beam (nb,Tb) drifting at vb, which forms
      // a "bump" on the tail of the bulk distribution.
      //
      // Ref. J.W. Schumer and J.P. Holloway, JCP, 1998
      // eqs. (71) (73) and Table 7
      //-------------------------------------------------------------------------------------

      cout <<"Test 3: bump on the tail \n";

      _total_mass = 1.;
      kx          =  3.*2*_mypi/(_xmax-_xmin); //10*2*_mypi/(_xmax-_xmin); // 3.*2*_mypi/(_xmax-_xmin);

      _vs0       = 1.4; //0.4; // 1.4;

      double d2;

      double T0 = 1.; //pow(0.28284271,2.)/2.; // 1.;   // bulk temperature
      double n0 = 0.9; //0.99; // 0.9;                   // bulk density fraction
      double Tb = 0.25; //pow(7.0710678e-2,2.)/2.; // 0.25; // beam temperature
      double nb = 0.1; //0.01; // 0.1;                   // beam density fraction
      double vb = 4.5;// 1.0;	// 4.5;                       // beam drift velocity
      
      for (int k = 0; k < _nx; k++) {
	xk = _xmin + (k+0.5)*dx;
	// density
	for (int m = 0; m <= _mp; m++){  
	  // exact integration 
	  _c0[0][m][k] = _msh->fint(xk,dx,kx,m);
	  
	  if(m == 2){
	    _c0[0][m][k] -= _msh->fint(xk,dx,kx,0)/12.;
	  }
	  else if(m == 3){
	    _c0[0][m][k] -= _msh->fint(xk,dx,kx,1)*3./20.;
	  }
	  _c0[0][m][k] *= _delta*ai[m];
	}
	
	_c0[0][0][k] += 1.;
      }
      
      // for the velocity variable ( p >= 1)
      for (int j = 0; j <= _Np; j++) {
	_hp_1[j] = 1;
	_hp_2[j] = 0.; }
      
      for (int p = 1; p < _Np; p++) {
	// for the velocity variable
	for (int j = 0; j <= _Np; j++) {
	  xi_j = _vmin + j*dv;
	  _hp[j] = (xi_j*_hp_1[j] - sqrt(p-1.)*_hp_2[j])/sqrt(p); }
	
	for (int i = 0; i < _nx; i++) {
	  for (int m = 0; m <= _mp; m++) {
	    _c0[p][m][i] = 0.;
	    for (int j = 0; j <= _Np; j++) {
	      vj = (_vmin + j*dv)*_vs0;
	      d1 = 0.5*vj*vj/T0;
	      d2 = 0.5*(vj-vb)*(vj-vb)/Tb;
	      _c0[p][m][i] += _hp[j]*_c0[0][m][i]*( n0*exp(-d1)/sqrt(2*_mypi*T0) + nb*exp(-d2)/sqrt(2*_mypi*Tb) );
	    }
	    _c0[p][m][i] *= dv*_vs0; }}
	
	// update the hermite basis
	for (int j = 0; j <= _Np; j++) {
	  _hp_2[j] = _hp_1[j];
	  _hp_1[j] = _hp[j]; }
      }
    }
    
    //-------------------------------------------------------------------------------------
    //
    //-------------------------------------------------------------------------------------
    
    cout<<"The frequency of perturbation is k = "<< kx  << endl;
    cout<<"The amptitude of perturbation is   = " << _delta << endl;
    cout<<"The velocity scaling is vth = " << _vs0 << endl;

    // _alpha = 1/_vs0 is the inverse velocity-space rescaling; in
    // solve_transport() it can in principle be advanced in time to keep
    // the Hermite basis matched to the distribution's thermal width, but
    // that adaptation is currently disabled (CC = 0 there), so _alpha
    // stays fixed at this initial value for the whole run.
    _alpha   = 1/_vs0;
    _nhb_max = _Np-1;

    // drop trailing Hermite modes that are already (numerically) zero in
    // the initial condition -- see adaptive() for the exact criterion
    adaptive();
    // fill the x = -1 / x = _nx ghost cells from periodicity
    bc_transport(_c0);

    // (the DG-Poisson system has been assembled and factorized once
    // by the PoissonLDG_1D constructor)

    // Solve Poisson for the initial field: rho = c0[0] - total_mass
    // (the neutralizing background charge is subtracted off so the
    // periodic system has a solvable, zero-mean right-hand side)
    for (int k = 0; k < _nx; k++){
      for (int m = 0; m <= _mp; m++){
	_den[m][k] = _c0[0][m][k];
      }
      _den[0][k] = (_den[0][k]  - _total_mass);
    }

    _pois->solve(_den,_E,_phi);
    bc_field(_E,_phi);
  }

  //******************************************************************
  /*!
   * \brief Apply periodic boundary conditions to a Hermite-DG coefficient
   *        array c[p][m][k] by copying the two physical edge cells (k=0
   *        and k=_nx-1) into the ghost cells (k=_nx and k=-1 respectively)
   */
  void bc_transport(double ***c)
  {
    for (int p = 0; p <= _nhb_max; p++) {
      for (int m = 0; m <= _mp; m++){
	c[p][m][-1]  = c[p][m][_nx-1];
	c[p][m][_nx] = c[p][m][0];
      }}
  }

  /*!
   * \brief Same periodic ghost-cell copy as bc_transport(), for the
   *        (p-less) field arrays E and phi
   */
  void bc_field(double **E, double **phi)
  {
    for (int m = 0; m <= _mp; m++){  
      E[m][-1]    = E[m][_nx-1];
      E[m][_nx]   = E[m][0];
      
      phi[m][-1]  = phi[m][_nx-1];
      phi[m][_nx] = phi[m][0];
    }
  }
  
  /*!
   * \brief Advance the Hermite-DG coefficients c0[p][m][k] by one time
   *        step dt, using an SSP-RK2 (Heun) scheme: a first-stage update
   *        into _c1 using the field at t=tn, then a Poisson solve at the
   *        half step, then a second-stage update back into _c0 using the
   *        average of the fields at tn and tn+dt (this is what makes the
   *        scheme 2nd-order and is why the Poisson solver is called three
   *        times per step: at tn, at the first-stage estimate, and at the
   *        end of the step).
   *
   *        For each Hermite mode p, the Vlasov equation reduces (after
   *        projecting onto the Hermite basis in v, rescaled by the
   *        velocity factor _vs0) to a 1D transport equation in x:
   *
   *          dc_p/dt + _vs0 * d/dx( sqrt(p+1)*c_{p+1} + sqrt(p)*c_{p-1} )
   *                  = (E-coupling term, from -E*df/dv) + (rescaling term)
   *
   *        which is discretized with a standard DG scheme: _msh->fxi() is the
   *        volume term (derivative of the Hermite-recursion flux against
   *        the DG test functions), _msh->fi() is the E-coupling volume term
   *        (needs a 5-pt quadrature since it's a product of 3 factors),
   *        and fp/fm are the numerical (global Lax-Friedrichs) fluxes at
   *        the k+1/2 and k-1/2 cell interfaces. nu0 is the LF penalization
   *        strength: 0 for the p=0 (density) mode so mass stays exactly
   *        conserved, and sqrt(_nhb_max+1) -- an upper bound on the
   *        transport operator's spectral radius over the active modes --
   *        for p >= 1.
   */
  void solve_transport(double tn,double dt)
  {
    //------------------------------------------------------------
    // Start the resolution
    //------------------------------------------------------------
    double dx = (_xmax-_xmin)/_nx;

    // global LF numerical viscosity coefficient
    double nu0;

    // for DG fluxes and volume integrals (p = 0 stages only; the p >= 1
    // stages below declare their own thread-local copies, see below)
    double fp,fm,fci,flx;

    // alpha1/dalph: rate of change of the velocity-rescaling factor
    // _alpha = 1/_vs0. Emax*CC drives this adaptation; it is currently
    // switched off (CC = 0 below), so dalph = 0 and _alpha/_vs0 stay
    // constant for the whole run -- kept here so the rescaling can be
    // re-enabled later without touching the flux formulas.
    double alpha1,dalph;
    double Emax = 0.;
    double CC = 0.00;

    // Compute rho(tn,x) = c0[0](x) - total_mass (mode p=0 is the density;
    // total_mass is the uniform neutralizing ion background)
    for (int k = 0; k < _nx; k++){
      for (int m = 0; m <= _mp; m++){
	_den[m][k] = _c0[0][m][k];
      }
      _den[0][k] = _den[0][k] - _total_mass;
    }

    // Compute E(tn,x) from Poisson's equation
    _pois->solve(_den,_E0, _phi0);
    bc_field(_E0,_phi0);

    // ================= RK2 first stage: _c0 (at tn) -> _c1 =================

    // --- p = 0 (density) mode: transport only, no field coupling, no LF
    //     viscosity (nu0 = 0) so that sum_k c0[0][0][k] is conserved exactly
    //--------------------------------------------------------------------
    // flux at the left face of cell 0 (i.e. the k=-1/2 interface, using
    // periodic ghost cell -1): fm = numerical flux f^-, averaged between
    // the two one-sided DG traces coming from the ghost cell and cell 0
    nu0 = 0.;//sqrt(_nhb_max+1);
    for (int m = 0; m <= _mp; m++){
      ak[m] = _c0[1][m][-1]  + nu0*_c0[0][m][-1];
    }
    fm = _msh->eval_p(ak);

    for (int m = 0; m <= _mp; m++){
      ak[m] = _c0[1][m][0] - nu0*_c0[0][m][0];
    }
    fm = 0.5*(_msh->eval_m(ak)+fm);
    // sweep the cells left to right: fp = flux at the right face of cell
    // k (reused as fm for cell k+1, so each interface flux is computed
    // once), fci = DG volume term, flx = surface-flux term; c1[0] is then
    // the forward-Euler half-step update of c0[0]
    for (int k = 0; k < _nx; k++) {
      for (int m = 0; m <= _mp; m++){
	ak[m]   = _c0[1][m][k] + nu0*_c0[0][m][k];
      }
      fp = _msh->eval_p(ak);

      for (int m = 0; m <= _mp; m++){
	ak[m] = _c0[1][m][k+1] - nu0*_c0[0][m][k+1];
      }
      fp = 0.5*(_msh->eval_m(ak)+fp);

      for (int m = 0; m <= _mp; m++){
	ak[m]   = _c0[1][m][k];
      }

      for (int m = 0; m <= _mp; m++) {
	fci = _msh->fxi(ak,m)/dx;
	flx = - (fp*_msh->pnP(m) - fm*_msh->pnM(m))/dx;

	_c1[0][m][k] = _c0[0][m][k] + 0.5*dt*ai[m]*_vs0*(flx+fci);
      }

      fm = fp;
    }

    // Compute rho and E at the half step (tn + 0.5*dt), from the p=0
    // update just performed
    for (int k = 0; k < _nx; k++){
      for (int m = 0; m <= _mp; m++){
	_den[m][k] = _c1[0][m][k];
      }
      _den[0][k] = _den[0][k] - _total_mass;
    }
    // E at tn+0.5*dt;
    _pois->solve(_den,_E1,_phi1);
    bc_field(_E1,_phi1);

    // Update alpha (see the alpha1/dalph comment above -- a no-op while CC = 0)
    Emax = 0.;
    for (int k = 0; k < _nx; k++) {
      for (int m = 0; m <= _mp; m++) {
	Emax  = max(Emax,0.5*fabs(_E0[m][k]+_E1[m][k]));
      }}
    
    dalph  = -0.5*CC*Emax*Emax*pow(_alpha,3);
    alpha1 = _alpha + 0.5*dt*dalph;
    _vs0  = 1./alpha1;
    
    // --- p >= 1 modes: transport (via the Hermite recursion flux
    //     sqrt(p+1)*c_{p+1} + sqrt(p)*c_{p-1}) plus the electric-field
    //     coupling term. Independent across p: each iteration only reads
    //     the previous-stage array _c0 and writes its own slice
    //     _c1[p][.][.], so this is safe to parallelize over p; the
    //     flux/scratch scalars and the ak/ak1/ak_1 buffers are made
    //     loop-local so each thread gets its own copy. _crit[p] <= 0
    //     skips permanently-truncated modes (see adaptive()).
    //-------------------------------------------------------------------
    nu0 = sqrt(_nhb_max+1);
    
#pragma omp parallel for schedule(dynamic)
    for (int p = 1; p <= _nhb_max; p++) {
      if ( _crit[p] > 0 ) {
	double ak[4],ak1[4],ak_1[4];
	double fp,fm,fci,fei,flx,ffi;

	// flux at the left face of cell 0: ak is the (LF-penalized)
	// Hermite recursion combination sqrt(p+1)*c_{p+1}+sqrt(p)*c_{p-1}
	for (int m = 0; m <= _mp; m++){
	  ak[m] = sqrt(p+1.)*_c0[p+1][m][-1] + sqrt(p)*_c0[p-1][m][-1] + nu0*_c0[p][m][-1];
	}
	fm = _msh->eval_p(ak);

	for (int m = 0; m <= _mp; m++){
	  ak[m] = sqrt(p+1.)*_c0[p+1][m][0]+sqrt(p)*_c0[p-1][m][0] - nu0*_c0[p][m][0];
	}
	fm = 0.5*(_msh->eval_m(ak)+fm);

	// sweep the cells: ak = recursion flux for fp/fci; ak1 = the
	// cell-average field sqrt(p)*E (the sqrt(p) comes from the
	// Hermite derivative identity H_p' = sqrt(p)*H_{p-1}, i.e. the
	// -E*df/dv term projects onto mode p as sqrt(p)*E*c_{p-1});
	// ak_1 = c_{p-1}, so _msh->fi(ak_1,ak1,m) below computes the volume
	// integral of that E-coupling term
	for (int k = 0; k < _nx; k++) {
	  for (int m = 0; m <= _mp; m++) {
	    ak[m]   = sqrt(p+1.)*_c0[p+1][m][k] + sqrt(p)*_c0[p-1][m][k] + nu0*_c0[p][m][k];
	    ak1[m]  = sqrt(p)*0.5*(_E0[m][k]+_E1[m][k]);
	    ak_1[m] = _c0[p-1][m][k];
	  }
	  fp = _msh->eval_p(ak);

	  for (int m = 0; m <= _mp; m++){
	    ak[m] = sqrt(p+1.)*_c0[p+1][m][k+1] + sqrt(p)*_c0[p-1][m][k+1] - nu0*_c0[p][m][k+1];
	  }
	  fp = 0.5*(_msh->eval_m(ak)+fp);

	  for (int m = 0; m <= _mp; m++){
	    ak[m] = sqrt(p+1.)*_c0[p+1][m][k] + sqrt(p)*_c0[p-1][m][k];
	  }

	  for (int m = 0; m <= _mp; m++) {
	    fci = _msh->fxi(ak,m)/dx;                     // transport volume term
	    fei = _msh->fi(ak_1,ak1,m);                   // E-coupling volume term
	    ffi = dalph*( p*_c0[p][m][k] + sqrt(p*(p-1.))*_c0[p-2][m][k] ); // rescaling term (0 while CC=0)
	    flx = - ( fp*_msh->pnP(m) - fm*_msh->pnM(m) )/dx; // transport surface term

	    _c1[p][m][k] = _c0[p][m][k] + 0.5*ai[m]*dt*( _vs0*(flx + fci + ffi) + fei/_vs0 );
	  }

	  fm = fp;
	}
      }}

    bc_transport(_c1);

    // ========= RK2 second stage: average of the two stages -> _c0 (at tn+dt) =========
    // Same flux formulas as the first stage above, just reading from the
    // first-stage state _c1 (at tn+0.5*dt effectively) and the field
    // averaged over [tn, tn+dt], and accumulating the full step (factor
    // dt, not 0.5*dt) directly into _c0 -- this Heun combination is what
    // makes solve_transport() 2nd-order accurate in time.
    //-----------------------------------------------------------------------------------

    // --- p = 0 (density) mode, same structure as the first stage
    //--------------------------------------------------------
    nu0 = 0.;//sqrt(_nhb_max+1);
    for (int m = 0; m <= _mp; m++){
      ak[m] = _c1[1][m][-1] + nu0*_c1[0][m][-1];
    }
    fm = _msh->eval_p(ak);
    
    for (int m = 0; m <= _mp; m++){
      ak[m] = _c1[1][m][0] - nu0*_c1[0][m][0];
    }
    fm = 0.5*(_msh->eval_m(ak)+fm);
    // compute the flux f^+ and C_0 
    for (int k = 0; k < _nx; k++) {
      for (int m = 0; m <= _mp; m++){
	ak[m]   = _c1[1][m][k] + nu0*_c1[0][m][k];
      }
      fp = _msh->eval_p(ak);	
      
      for (int m = 0; m <= _mp; m++){
	ak[m] = _c1[1][m][k+1] - nu0*_c1[0][m][k+1];
      }
      fp = 0.5*(_msh->eval_m(ak)+fp);
      
      for (int m = 0; m <= _mp; m++){
	ak[m]   = _c1[1][m][k];
      }
      
      for (int m = 0; m <= _mp; m++) {
	fci = _msh->fxi(ak,m)/dx;
	flx = -(fp*_msh->pnP(m)-fm*_msh->pnM(m))/dx;
	
	_c0[0][m][k] = _c0[0][m][k] + dt*ai[m]*_vs0*(flx+fci);
      }			
      
      fm = fp;
    }
    
    // Compute the electric field operator at tn+dt
    for (int k = 0; k < _nx; k++) {
      for (int m = 0; m <= _mp; m++) {
	_den[m][k] = _c0[0][m][k];
      }	
      _den[0][k] = _den[0][k] - _total_mass;		
    }
    // E at tn+dt
    _pois->solve(_den,_E,_phi);  
    bc_field(_E,_phi);
    
    // Update alpha
    Emax = 0.;
    for (int k = 0; k < _nx; k++) {
      for (int m = 0; m <= _mp; m++) {
	Emax  = max(Emax,0.5*fabs(_E0[m][k]+_E[m][k]));
      }}
    dalph  = -0.5*CC*Emax*Emax*pow(alpha1,3);
    _alpha = _alpha + dt*dalph;
    _vs0 = 1./_alpha;
    
    // --- p >= 1 modes, same structure as the first stage (see the
    //     detailed comments above); reads _c1, accumulates into _c0
    //---------------------------------------------------------------
    nu0 = sqrt(_nhb_max+1);
#pragma omp parallel for schedule(dynamic)
    for (int p = 1; p <= _nhb_max; p++) {

      if ( _crit[p] > 0 ) {
	double ak[4],ak1[4],ak_1[4];
	double fp,fm,fci,fei,flx,ffi;

	// compute the flux f^-
	for (int m = 0; m <= _mp; m++) {
	  ak[m] = sqrt(p+1.)*_c1[p+1][m][-1] + sqrt(p)*_c1[p-1][m][-1] + nu0*_c1[p][m][-1];
	}
	fm = _msh->eval_p(ak);

	for (int m = 0; m <= _mp; m++) {
	  ak[m] = sqrt(p+1.)*_c1[p+1][m][0] + sqrt(p)*_c1[p-1][m][0] - nu0*_c1[p][m][0];
	}
	fm = 0.5*(_msh->eval_m(ak)+fm);

	// compute the flux f^+ and C_0
	for (int k = 0; k < _nx; k++) {
	  for (int m = 0; m <= _mp; m++) {
	    ak[m]   = sqrt(p+1.)*_c1[p+1][m][k] + sqrt(p)*_c1[p-1][m][k] + nu0*_c1[p][m][k];
	    ak1[m]  = sqrt(p)*0.5*(_E0[m][k]+_E[m][k]);
	    ak_1[m] = _c1[p-1][m][k];
	  }

	  fp = _msh->eval_p(ak);

	  for (int m = 0; m <= _mp; m++) {
	    ak[m]   = sqrt(p+1.)*_c1[p+1][m][k+1] + sqrt(p)*_c1[p-1][m][k+1] - nu0*_c1[p][m][k+1];
	  }
	  fp = 0.5*(_msh->eval_m(ak)+fp);

	  for (int m = 0; m <= _mp; m++) {
	    ak[m]   = sqrt(p+1.)*_c1[p+1][m][k] + sqrt(p)*_c1[p-1][m][k];
	  }

	  for (int m = 0; m <= _mp; m++) {
	    fci = _msh->fxi(ak,m)/dx;
	    fei = _msh->fi(ak_1,ak1,m);
	    ffi = dalph*( p*_c1[p][m][k] + sqrt(p*(p-1.))*_c1[p-2][m][k] );
	    flx = -(fp*_msh->pnP(m)-fm*_msh->pnM(m))/dx;

	    _c0[p][m][k] = _c0[p][m][k] + dt*ai[m]*( _vs0*(flx + fci + ffi ) + fei/_vs0 );
	  }

	  fm = fp;
	}
      }}
    
    // Spectral filter: damp the highest third of the active Hermite modes
    // (p >= 2*_Np/3) by a smooth exp(-36*dt*(p/_Np)^36) factor. This is a
    // standard Hermite/spectral stabilization -- it barely touches modes
    // near 2*_Np/3 (the exponent's argument is small there) but strongly
    // damps modes near the truncation p = _Np, controlling the
    // Gibbs-type oscillations/aliasing that a hard cutoff would create.
    //----------------------------------------------------------------------

    for (int p = 2*_Np/3; p <= _nhb_max; p++){
      for (int k = 0; k < _nx; k++){
	for (int m = 0; m <= _mp; m++){
	  _c0[p][m][k] *= exp(-36.*dt*pow(p/(_Np+0.),36.));
	}}}


    // Re-running adaptive() every step would let _nhb_max shrink over
    // time as high modes decay; left disabled so the active mode count
    // (set once in initialise()) stays fixed for the whole simulation.
    //---------------------------------------------
    //adaptive();

    // refresh the x-periodic ghost cells of the fully updated _c0
    //---------------------------------------------
    bc_transport(_c0);

  }

  //******************************************************************
  /*!
   * \brief Decide how many Hermite modes to actually evolve: any mode p
   *        whose density-cell coefficient c0[p][0][.] is (numerically)
   *        zero everywhere in x, together with both of its neighbors
   *        p-1 and p+1, is flagged inactive (_crit[p] = -2) and skipped
   *        by solve_transport(); _nhb_max is set to one past the highest
   *        mode that is still active. Modes p = 0,1,2 are always kept.
   *        Called once from initialise(); see the comment in
   *        solve_transport() for why it is not called every step.
   */

  void adaptive()
  {
    _nul = 0;
    double tol = 1.E-32;
    double residual2;

    // per-mode residual = max over cells of |c0[p][0][.]|
    for (int p = 3; p <= _nhb_max; p++) {
      residual2 = 0.;
      for (int k = 0; k < _nx; k++) {
	residual2 = max(residual2,fabs(_c0[p][0][k]));
      }

      if (residual2 > tol) {
	_crit0[p] = 2;
      }
      else {
	_nul++;
	_crit0[p] = -2;
      }
    }

    // a mode is only dropped if it and both its neighbors are all below
    // tolerance, to avoid truncating in the middle of a still-active band
    int nn = 3;
    for (int p = 3; p < _Np-1; p++) {

      if ( (_crit0[p-1] < 0)&&(_crit0[p] < 0)&&(_crit0[p+1] < 0) ) {
	_crit[p]   = -2;
      }
      else {
	_crit[p]   = +2;
	nn   = p+1;   // track the highest surviving mode + 1
      }
    }

    _nhb_max = nn;
  }


  //******************************************************************
  /*!
   * \brief Compute and print/save macroscopic diagnostics (mass,
   *        momentum, energy, field norms) at time tn, and -- every call,
   *        since diagnostic() is only ever invoked at the requested
   *        output frequency -- reconstruct and save the full
   *        distribution function f(x,v), the field/moments, and the
   *        Hermite-mode spectrum to disk. Output files (all indexed by
   *        the diagnostic call count "num"):
   *          e.out       (appended each call) tn, mass/momentum/energy
   *                      drift since t=0, kinetic & potential energy,
   *                      phi jump, alpha, weighted/physical L2 norms
   *          enorm.out   (appended each call) tn, log||E||_2, log||E||_inf,
   *                      log of the first 4 spatial Fourier modes of E
   *          f.<num>     f(x,v) reconstructed on the (x,v) grid, one
   *                      block of nv+1 rows per DG quadrature sub-point
   *          m.<num>     per-cell (x, phi, E, rho, J, kinetic energy)
   *          b.<num>     Hermite-mode "spectrum" c0[p][0][x] vs (x,p),
   *                      for the lower 2/3 of the active modes
   */

  void diagnostic(double tn,int num)
  {
    cout <<"number of modes below tol. = " << _nul << " et nhb_max = "<<_nhb_max<<"\n";
    double dx = (_xmax - _xmin)/_nx;
    double dv = (_vmax - _vmin)/_Np;
    double xi,vj,vj_rel,tp;
    int im1;
    double phi_jump = 0.;

    // ||f||_2 weighted by the (non-normalized) basis mass matrix ai[m],
    // summed over every active Hermite mode and DG coefficient -- a
    // cheap global sanity/conservation check independent of the
    // per-cell moments computed below
    //----------------------------
    double l2     = 0.;
    double myl2w0 = 0.;
    for (int p = 0; p <= _nhb_max; p++) {
      for (int i = 0; i < _nx; i++) {
	for (int m = 0; m <= _mp; m++){
	  myl2w0 += _c0[p][m][i]*_c0[p][m][i]/ai[m];
	}}}

    myl2w0 *= _alpha*dx;
    myl2w0  = sqrt(myl2w0);

    // per-cell macroscopic moments, read directly off the low-order
    // Hermite coefficients (mode p is proportional to the p-th velocity
    // moment of f for a Hermite expansion):
    for (int i = 0; i < _nx; i++) {
      _tmp_diag1[i] = 0.;
      _tmp_diag2[i] = 0.;
      _tmp_diag3[i] = 0.;
      _tmp_diag4[i] = 0.;

      // density = mode p=0
      _tmp_diag1[i] = _c0[0][0][i]; // mass;

      // momentum = mode p=1 (rescaled by _vs0)
      _tmp_diag2[i] = _vs0*_c0[1][0][i]; // momentum;

      // kinetic energy: combination of modes p=0 and p=2
      _tmp_diag3[i] = 0.5*_vs0*_vs0*( sqrt(2.)*_c0[2][0][i] + _c0[0][0][i] ); // kinetic energy

      // potential energy density: weighted L2 norm of E on this cell
      _tmp_diag4[i] = 0.;
      for (int m = 0; m <= _mp; m++){
	_tmp_diag4[i] += _E[m][i]*_E[m][i]/ai[m]; //potential energy
      }

      // L_inf norm of E on this cell, sampled at the DG quadrature points
      _tmp_diag5[i] = 0.;
      for (int m = 0; m <= _mp; m++){
	ak[m] = _E[m][i];
      }
      for (int m = 0; m <= _mp; m++){
	tp = _msh->eval(ak,xp[_mp][m]);
	_tmp_diag5[i] = DMAX(_tmp_diag5[i],fabs(tp));
      }

      // DG inter-cell jump of phi at the i-1/2 interface, weighted by the
      // penalty coefficient beta -- used below as a (small) correction
      // to the potential energy, consistent with the penalty term added
      // to the Poisson system in PoissonLDG_1D::getA()
      // jump of \phi: \beta*sum_j[\phi]^2_j+1/2
      for (int m = 0; m <= _mp; m++){
	ak[m] = _phi[m][i];
      }
      tp = _msh->eval_m(ak);
      for (int m = 0; m <= _mp; m++){
	im1 = (i-1+_nx)%_nx;
	ak[m] = _phi[m][im1];
      }
      tp -= _msh->eval_p(ak);
      
      phi_jump += _pois->penalty()*tp*tp; 
      
    }
    
    // integrate the per-cell moments computed above over the whole
    // domain to get the total mass/momentum/energy at this time
    //------------------------------------------------
    double m0,m1,m2,e2,e8,mass0,mom0,engy0,fmsin,fmcos;

    m0 = 0.;
    m1 = 0.;
    m2 = 0.;
    e2 = 0.;
    e8 = 0.;

    for (int i = 0; i < _nx; i++) {
      m0 += _tmp_diag1[i];
      m1 += _tmp_diag2[i];
      m2 += _tmp_diag3[i];
      e2 += _tmp_diag4[i];
      e8  = DMAX(e8,_tmp_diag5[i]);
    }

    m0 *= dx/(_total_mass*(_xmax-_xmin)); // normalized mass, which is 1
    m1 *= dx;
    m2 *= dx;
    e2 *= dx;

    // amplitude (in dB, log10) of the first 4 spatial Fourier harmonics
    // of E(x), sin/cos coefficients computed by direct quadrature; this
    // is what enorm.out reports and is typically used to measure the
    // Landau damping / instability growth rate of the dominant mode
    for (int nn = 0; nn <= 3; nn++){
      fmsin = 0.;
      fmcos = 0.;	
      for (int i = 0; i < _nx; i++) {	
	for (int m = 0; m <= _mp; m++){
	  ak[m] = _E[m][i];
	}
	
	for (int m = 0; m <= _mp; m++){
	  xi = _xmin + (i+0.5+xp[_mp][m])*dx;
	  fmsin += wt[_mp][m]*_msh->eval(ak,xp[_mp][m])*sin((nn+1)*xi);
	  fmcos += wt[_mp][m]*_msh->eval(ak,xp[_mp][m])*cos((nn+1)*xi);
	}
      }
      _Fm[nn] = log(sqrt(fmsin*fmsin+fmcos*fmcos)*dx)/log(10.);
    }
    
    // mass0/mom0/engy0 are the reference values to subtract off below --
    // taken from the previous diagnostic() call (_mass/_mom/_engy) for
    // tn > 0, or from the current (initial) values at tn = 0, so that
    // the very first e.out line always reports exactly zero drift and
    // every later line reports the drift accumulated since t=0.
    if (tn > 0 ) {
      engy0 = _engy;
      mom0  = _mom;
      mass0 = _mass;
    }
    else {
      engy0  = ( m2 + 0.5*(e2 + phi_jump)*_lambda2 );
      mom0  = m1;
      mass0 = m0;
    }

    _engy   = ( m2 + 0.5*(e2 + phi_jump)*_lambda2 );
    _mom    = m1;
    _mass   = m0;
    
    ofstream getE("e.out",ios::app);
    getE.precision(12);
    ofstream getEfield("enorm.out",ios::app);
    cout.precision(8);
    
    // num%1 is always 0, so this block (the expensive part: reconstructing
    // and writing the full f(x,v), m.* and b.* files) currently runs on
    // every diagnostic() call; the modulo is left in place as the hook to
    // reintroduce a "save the full field every Nth diagnostic only" option
    if (num%10 == 0) {
      ostringstream ost0;
      ost0 << num/10;

      // save  rho(t,x), J(t,x), E(t,x) and f(t,x,v)
      //----------------------------------------------

      string fname1("f.");
      string fname2("m.");
      fname1 += ost0.str();
      fname2 += ost0.str();
      ofstream getm(fname2.c_str(),ios::out);
      ofstream getf(fname1.c_str(),ios::out);
      double maxw0, maxw1;

      // Reconstruct f(x,v) = sum_p c0[p][m][.] * H_p(v) * pn(x,m) at the
      // DG quadrature points in x, for every grid point in v: same
      // Hermite 3-term recursion as initialise(), evaluated this time
      // against the actual solution c0 instead of a target profile.
      // p = 0
      //%%%%%%%%%%%%%%%%%%%%%%%%
      // for the velocity variable
      //----------------------------
      for (int j = 0; j <= _Np; j++) {
	_hp_1[j] = 1;
	_hp_2[j] = 0.;
      }

      // for the space variable :
      //----------------------------
      for (int i = 0; i < _nx; i++) {
	for (int m = 0; m <= _mp; m++){
	  ak[m] = _c0[0][m][i];
	}

	for (int j = 0; j <= _Np; j++) {
	  for (int m = 0; m <= _mp; m++){
	    _tmp_diag[m][i][j] = _msh->eval(ak,xp[_mp][m]);
	  }
	}
      }

      // p = 1,2,.. : accumulate each Hermite mode's contribution
      //%%%%%%%%%%%%%%%%%%%%%%%%
      for (int p = 1; p <= max(_nhb_max,2); p++) {
	// for the velocity variable
	//----------------------------
	for (int j = 0; j <= _Np; j++) {
	  vj_rel = _vmin + j*dv;

	  _hp[j] = (vj_rel*_hp_1[j] - sqrt(p-1.)*_hp_2[j])/sqrt(p);
	}
	// save the distribution function
	for (int i = 0; i < _nx; i++) {
	  for (int m = 0; m <= _mp; m++){
	    ak[m] = _c0[p][m][i];
	  }
	  for (int j = 0; j <= _Np; j++) {
	    for (int m = 0; m <= _mp; m++){
	      _tmp_diag[m][i][j] += _hp[j]*_msh->eval(ak,xp[_mp][m]);
	    }
	  }
	}

	// shift the recursion window for the next mode p+1
	for (int j = 0; j <= _Np; j++) {
	  _hp_2[j] = _hp_1[j];
	  _hp_1[j] = _hp[j];
	}
      }

      // write f.<num>: each line is (x, v, f(x,v), reference Maxwellian);
      // _tmp_diag currently holds f expanded in the *rescaled* Hermite
      // basis, so it is multiplied back by the physical Maxwellian weight
      // maxw0 to recover f itself (maxw1 is only a reference curve).
      // Also accumulate l2 = the physical-space L2 norm of f, for e.out.
      l2 = 0.;
      for (int i = 0; i < _nx; i++) {
	for (int m = 0; m <= _mp; m++){
	  xi = _xmin + (i+0.5+xp[_mp][m])*dx;
	  for (int j = 0; j <= _Np; j++) {
	    vj = (_vmin + j*dv)*_vs0;
	    maxw0 = exp(-0.5*vj*vj/(_vs0*_vs0))/sqrt(2*_mypi*_vs0*_vs0);
	    maxw1 = exp(-0.5*vj*vj)/sqrt(2*_mypi);
	   
	    getf << xi <<" "<< vj <<" "<<_tmp_diag[m][i][j]*maxw0<<" "<<maxw1 <<"\n";
	    l2 += _tmp_diag[m][i][j]*maxw0*_tmp_diag[m][i][j]*maxw0;
	  }
	  getf<<"\n";
	}

	l2 *= dx*dv;
	l2 = sqrt(l2);
	
	
	// (x, E, \rho, J, Ke)
	getm << _xmin+i*dx <<" "<<_phi[0][i]<<" "<<_E[0][i]<<" "<<_tmp_diag1[i]-1<<" "<<_tmp_diag2[i]<<" "<<0.5*_tmp_diag3[i]<<"\n";
      }
      getf.close();
      getm.close();

      // b.<num>: the Hermite-mode "spectrum" -- density-cell coefficient
      // c0[p][0][.] as a function of (x,p) for the lower 2/3 of the
      // active modes, useful to visualize where energy accumulates
      // across the velocity-space spectrum (e.g. filament formation)
      string fname3("b.");
      fname3 += ost0.str();
      ofstream getb(fname3.c_str(),ios::out);

      for (int i = 0; i < _nx; i++) {
	xi = _xmin + (i+0.5)*dx;
	for (int p = 0; p <= 2*_nhb_max/3; p++) {
	  getb << xi <<" "<< p <<" "<< _c0[p][0][i] <<"\n";
	}
	getb <<"\n";
      }
      
      getb.close();
    }

    // append this time step's line to enorm.out and e.out (see the
    // column layout documented in this function's header comment)
    getEfield <<tn<<" "<< log(sqrt(e2))<<" " << log(e8)<<" "<<_Fm[0]<<" "<<_Fm[1]<<" "<<_Fm[2]<<" "<<_Fm[3]<<"\n";

    getE<<tn<<" "<< _mass-mass0<<" "<< _mom-mom0 <<" "<<m2<<" "<<0.5*e2<<" "<<0.5*phi_jump<<" "<<_engy - engy0<<" "<<_alpha<<" "<<myl2w0<<" "<<l2<<"\n";

    cout<<"tn = "<<tn<<", alpha = " << _alpha<<", l2w = "<<myl2w0<<"\n"; 
    cout<<"tn = "<<tn<<", mass = "<< _mass-mass0 <<", momentum = "<< _mom-mom0 <<", energy = "<< _engy - engy0 <<"\n";
    
    
   
    getE.close();
    getEfield.close();

  }

private:

  //******************************************************************
  /*!
    \brief Private variables. Grouped below by role: mesh and run
    parameters, Vlasov solution state, field state, diagnostics scratch
    and Hermite recursion scratch.
  */

  Mesh*          _msh;
  PoissonLDG_1D* _pois;

  double _mass,_mom,_engy;

  double _vs0;   // velocity-space rescaling factor, = 1/_alpha (see solve_transport)

  int _nx;       // number of DG cells in x

  int _nhb_max;  // highest active Hermite mode (see adaptive())

  int _Np;       // total number of Hermite modes (p = 0.._Np-1)

  double _xmin;
  double _xmax;

  double _vmin;
  double _vmax;

  double _total_mass;   // uniform neutralizing background charge density
  double _lambda2;      // quasineutral parameter squared (Poisson scaling)
  double _delta;        // initial perturbation amplitude

  // to solve the Vlasov equation: _crit[p] > 0 marks mode p active (see
  // adaptive()); _c0 holds the coefficients c[p][m][k] at the start of a
  // time step, _c1 is the intermediate RK stage
  int *_crit0;
  int *_crit;

  int _nul;               // number of Hermite modes currently pruned by adaptive()
  double ***_c1,***_c0;

  // electric field, potential and charge density
  double **_E, **_phi;
  double **_E0, **_E1,**_phi0,**_phi1,**_den;
  double *_Fm;

  // arrays for diagnostics
  // --> project the PDF on a phase space mesh
  double ***_tmp_diag;
  double *_tmp_diag1,*_tmp_diag2,*_tmp_diag3,*_tmp_diag4,*_tmp_diag5;

  // --> Hermite polynomials
  double *_hp,*_hp_1,*_hp_2;
  double _alpha;

  // polydegree of DG scheme, mo = mp + 1
  int _mp;
  double *ak,*ak1,*ak_1;

};

#endif
