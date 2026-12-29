#ifndef VARIABLES_VP2D_HPP_
#define VARIABLES_VP2D_HPP_
 
//******************************************************************
/*!
 * \file Variables_VP2D.hpp
 * \brief Class for Vlasov-Poisson System variables \f$\phi$\f
 * \author Francis FILBET
 * \version 0.1
 * \date 27/01/2012
 */
//******************************************************************

#include "Mesh.hpp"
#include "PoissonDirichlet_2D.hpp"
#include "PoissonPeriodicDirichlet_2D.hpp"
#include "Parameter.hpp"
#include "Physics.hpp"

/*! \class Variables_PIC_VP2D
 * \brief Vlasov-Poisson Equation variables \f$\phi\f$ for potential 
 * and \f$ \rho \f$ for charge density
 *  
 */

class  Variables_PIC_VP2D {
  
public:
  
  //************************************************************************************************************
  /*!
   * \brief Constructor
   * \param msh link on the mesh
   *
   */
  //************************************************************************************************************
  
  Variables_PIC_VP2D(Mesh* msh, PoissonDirichlet_2D* Efield, Physics* phys) 
    : _msh(msh), _Efield(Efield), _phys(phys) {
    
    _num = 0;
    nx = _msh->nx(); 
    ny = _msh->ny();

    int nvx = _msh->nvx();
    int nvy = _msh->nvy();

    X   = _msh->X();   
    Y   = _msh->Y();    

    dy  = Y[1]-Y[0];
    dx  = X[1]-X[0];

    points = _msh->points();

    int id;
    MPI_Comm_rank (MPI_COMM_WORLD,&id);
    if ( id == 0 ) {
      cout << "-------------------------------------------------------------------------------------\n";
      cout << "                                                                                     \n";
      cout << " - Mathematical Model  : VLASOV-POISSON SYSTEM                                       \n";
          
    }

    // allocate local arrays
    
    _rho      = dmatrix(0,nx-1,0,ny-1);
    _rho_eq   = dmatrix(0,nx-1,0,ny-1);
    _rho_tot  = dmatrix(0,nx-1,0,ny-1);

    for(int ix = 0; ix < nx; ix++) {
      for(int iy = 0; iy < ny; iy++) {
	_rho[ix][iy]     = 0.;
	_rho_eq[ix][iy]  = 0.;
	_rho_tot[ix][iy] = 0.;
      }}
    
    _Jx       = dmatrix(0,nx-1,0,ny-1);
    _Jy       = dmatrix(0,nx-1,0,ny-1);
       
    _phi    = dmatrix(-md-2,nx+md+2,-md-2,ny+md+2);
    _phi0   = dmatrix(-md-2,nx+md+2,-md-2,ny+md+2);
    // phi n est calcule qu aux points interieurs et fantomes : on met 0 ailleurs
    for (int i = -md-2; i <= nx+md+2; i++)
      for (int j = -md-2; j <= ny+md+2; j++) {
	_phi[i][j]  = 0.;
	_phi0[i][j] = 0.;
      }
     
    Np = _msh->nvx()*_msh->nvy()*nx*ny;    
    
    _Wp     = dvector(0,Np-1); 
    
    _Xp     = dvector(0,Np-1);  
    _Yp     = dvector(0,Np-1); 
    _WXp    = dvector(0,Np-1);
    _WYp    = dvector(0,Np-1);
    _VXp    = dvector(0,Np-1);
    _VYp    = dvector(0,Np-1);
    _ep     = dvector(0,Np-1);

    _X1p    = dvector(0,Np-1);
    _Y1p    = dvector(0,Np-1);
    _WX1p    = dvector(0,Np-1);
    _WY1p    = dvector(0,Np-1);
    _H1p     = dvector(0,Np-1);
    _FX1p    = dvector(0,Np-1);
    _FY1p    = dvector(0,Np-1);

    _X2p    = dvector(0,Np-1);
    _Y2p    = dvector(0,Np-1);
    _WX2p    = dvector(0,Np-1);
    _WY2p    = dvector(0,Np-1);
    _H2p     = dvector(0,Np-1);
    _FX2p    = dvector(0,Np-1);  
    _FY2p    = dvector(0,Np-1); 

    _X3p    = dvector(0,Np-1);
    _Y3p    = dvector(0,Np-1);
    _WX3p    = dvector(0,Np-1);
    _WY3p    = dvector(0,Np-1);

    _X4p    = dvector(0,Np-1);
    _Y4p    = dvector(0,Np-1);
    _WX4p    = dvector(0,Np-1);
    _WY4p    = dvector(0,Np-1);
    
    _Xhp     = dvector(0,Np-1);  
    _Yhp     = dvector(0,Np-1); 
    _ehp     = dvector(0,Np-1);
    _WXhp    = dvector(0,Np-1);
    _WYhp    = dvector(0,Np-1);
    _VXhp    = dvector(0,Np-1);
    _VYhp    = dvector(0,Np-1);
    
   
    _X4p     = dvector(0,Np-1);  
    _Y4p     = dvector(0,Np-1); 
    _WX4p    = dvector(0,Np-1);
    _WY4p    = dvector(0,Np-1);
     
    // allocate the drift velocity on x_{i}
    _Ex    = dmatrix(-md,nx-1+md,-md,ny-1+md);
    _Ey    = dmatrix(-md,nx-1+md,-md,ny-1+md);
   
    for(int ix = -md; ix < nx+md; ix++) {
      for(int iy = -md; iy < ny+md; iy++) {
	_Ex[ix][iy]     = 0.;
	_Ey[ix][iy]     = 0.;
      }}    
    
    // Opening file for saving
    ofstream getEvol("e.out",ios::out);
    
  }
  
  //************************************************************************************************************
  /*!
   * \brief Accessor
   * Used temporaly
   */
  //************************************************************************************************************
  
  double** rho() { return _rho; }

  double** Jx() { return _Jx; }
  
  double** Jy() { return _Jy; }

  double** phi() { return _phi; }

  double** Ex() { return _Ex; }

  double** Ey() { return _Ey; }

   //************************************************************************************************************
  /*!
   * \brief Initialisation of F0(X,Y,Z,VZ)
   * \param[out] (x,y,z) particle positions
   * \param[out] (vx,vy,vz) particle velocity
   * \param[out] w particle weight
   * \param[out] rho charge density
   * \param[out] E electric field
   */
  //************************************************************************************************************

  void initialise(int mytest) 
  {  
    ofstream getE("e.out",ios::out); 
    // Initialise random number generator
    int seed = ( _phys->seed == 0 ) ? time (NULL) : _phys->seed;
    srand (seed);
    double U,V,UU,VV;
    double rr;
    int nvx = _msh->nvx();
    int nvy = _msh->nvy();

    // Initialisation - case 1 : Diocotron instability
    //--------------------------------------------
    if (mytest == 1) {
    double N0      = 200.;
    double T0      = 0.5;
    double R0      = 6.;
    double R1      = 7.;
    int    m0      = 7.;
    double perturb = 0.001;
    
    for (int l = 0; l < Np; l++) {  	      	
      UU = double (rand ()) / double (RAND_MAX);
      VV = double (rand ()) / double (RAND_MAX);
         
      U = double (rand ()) / double (RAND_MAX);
      V = double (rand ()) / double (RAND_MAX);
        
      _Xp[l]  = (R0+(R1-R0)*UU)*( cos(2*_pi*(VV + perturb*cos(m0*2*_pi*VV)) ) )  ; 
      _Yp[l]  = (R0+(R1-R0)*UU)*( sin(2*_pi*(VV + perturb*cos(m0*2*_pi*VV)) ) )  ;
      _VXp[l] = sqrt(-2*T0*log(U))*cos(2*_pi*V);
      _VYp[l] = sqrt(-2*T0*log(U))*sin(2*_pi*V);

      _ep[l]  = 0.5*(_VXp[l]*_VXp[l] + _VYp[l]*_VYp[l]);
      _WXp[l] = _VXp[l];
      _WYp[l] = _VYp[l];

      _Wp[l]  = N0*( 2.*_pi*sqrt(pow(_Xp[l],2)+pow(_Yp[l],2))*(R1-R0)/(R1*R1-R0*R0) ) /(_pi*Np);
    }
    
    for (int ix = 0; ix < nx; ix++) {
      for (int iy = 0; iy < ny; iy++) {
	_rho_eq[ix][iy] = 0.;
      }}
    }
    
    // Initialisation - case 2 : interaction of vortices
    //---------------------------------------------
    if (mytest == 2) {
    double N0      = 20.;
    double T0      = 1.;
    double M0      = 1.;
    
    for (int l = 0; l < Np/2; l++) {  	      	
      UU = double (rand ()) / double (RAND_MAX);
      VV = double (rand ()) / double (RAND_MAX);
      U = double (rand ()) / double (RAND_MAX);
      V = double (rand ()) / double (RAND_MAX);
      
      _Xp[l]  = +1.50 + sqrt(-2*M0*log(UU))*cos(2*_pi*VV);
      _Yp[l]  = -1.50 + sqrt(-2*M0*log(UU))*sin(2*_pi*VV);
      
      _VXp[l] = sqrt(-2*T0*log(U))*cos(2*_pi*V);
      _VYp[l] = sqrt(-2*T0*log(U))*sin(2*_pi*V);

      _ep[l]  = 0.5*(_VXp[l]*_VXp[l] + _VYp[l]*_VYp[l]);

      _WXp[l] = _VXp[l];
      _WYp[l] = _VYp[l];
      
      _Wp[l]  = 0.5*_pi*N0*0.5*_pi/Np;
    }
    
    for (int l = Np/2; l < Np; l++) {  	      	
      UU = double (rand ()) / double (RAND_MAX);
      VV = double (rand ()) / double (RAND_MAX);
      U = double (rand ()) / double (RAND_MAX);
      V = double (rand ()) / double (RAND_MAX);
      _Xp[l]  = -1.50 + sqrt(-2*M0*log(UU))*cos(2*_pi*VV);
      _Yp[l]  = +1.50 + sqrt(-2*M0*log(UU))*sin(2*_pi*VV);
      
      _VXp[l] = sqrt(-2*T0*log(U))*cos(2*_pi*V);
      _VYp[l] = sqrt(-2*T0*log(U))*sin(2*_pi*V);

      _ep[l]  = 0.5*(_VXp[l]*_VXp[l] + _VYp[l]*_VYp[l]);

      _WXp[l] = _VXp[l];
      _WYp[l] = _VYp[l];
      
      _Wp[l]  = 0.5*_pi*N0*0.5*_pi/Np;
    }
    for (int ix = 0; ix < nx; ix++) {
      for (int iy = 0; iy < ny; iy++) {
	_rho_eq[ix][iy] = 0.;
      }}    
    }
    
    // Apply boundary conditions on particles and compute E
    //---------------------------------------------------------
    
    bc(_Xp,_Yp,_VXp,_VYp,_ep,_Wp);
    
    computeE(_Xp,_Yp,_VXp,_VYp,_Wp);
  }

  //************************************************************************************************************
  /*!
   * \brief Compute the density and data rho(X,Y)
   * \param[in] (x,y) particle positions
   * \param[in] (vx,vy) particle velocity
   * \param[in] w particle weight
   */
  //************************************************************************************************************

  void density(double *Xp,double *Yp,double *VXp, double *VYp, double *Wp) 
  { 
    double ss1,ss2;
    int ix,iy;
    
    for (int ix = 0; ix < nx; ix++) {
      for (int iy = 0; iy < ny; iy++) {
	_rho[ix][iy] = 0.;
	_Jx[ix][iy]  = 0.;
	_Jy[ix][iy]  = 0.;
      }}

    int ix1,iy1;
    
    for (int l = 0; l < Np; l++) {
      ix = int((Xp[l]-X[0])/dx);
      iy = int((Yp[l]-Y[0])/dy);

      if ( points[ix][iy] == 1 ) {
	
	ss1 = (Xp[l]-X[ix])/dx;
	ss2 = (Yp[l]-Y[iy])/dy;
	
	ix1 = (ix+1)%(nx-1);
	iy1 = (iy+1)%(ny-1);
	
	_rho[ix][iy]     +=  Wp[l]*(1 - fabs(ss1))*(1- fabs(ss2))/(dx*dy);
	_rho[ix+1][iy]   +=  Wp[l]*fabs(ss1)      *(1- fabs(ss2))/(dx*dy);
	_rho[ix][iy1]    +=  Wp[l]*(1 - fabs(ss1))*fabs(ss2)/(dx*dy);
	_rho[ix1][iy1]   +=  Wp[l]*fabs(ss1)*fabs(ss2)/(dx*dy);
	
	_Jx[ix][iy]     +=  VXp[l]*Wp[l]*(1 - fabs(ss1))*(1- fabs(ss2))/(dx*dy);
	_Jx[ix1][iy]    +=  VXp[l]*Wp[l]*fabs(ss1)      *(1- fabs(ss2))/(dx*dy);
	_Jx[ix][iy1]    +=  VXp[l]*Wp[l]*(1 - fabs(ss1))*fabs(ss2)/(dx*dy);
	_Jx[ix1][iy1]   +=  VXp[l]*Wp[l]*fabs(ss1)*fabs(ss2)/(dx*dy);
	
	_Jy[ix][iy]     +=  VYp[l]*Wp[l]*(1 - fabs(ss1))*(1- fabs(ss2))/(dx*dy);
	_Jy[ix1][iy]    +=  VYp[l]*Wp[l]*fabs(ss1)      *(1- fabs(ss2))/(dx*dy);
	_Jy[ix][iy1]    +=  VYp[l]*Wp[l]*(1 - fabs(ss1))*fabs(ss2)/(dx*dy);
	_Jy[ix1][iy1]   +=  VYp[l]*Wp[l]*fabs(ss1)*fabs(ss2)/(dx*dy);
      }}
    
    // Boundary conditions at x = Lx, y = Ly
    //------------------------------------------------------
    for (int ix = 0; ix < nx-1; ix++) {
      _rho[ix][ny-1] = _rho[ix][0];
    }
    
    for (int iy = 0; iy < ny-1; iy++) {
      _rho[nx-1][iy] = _rho[0][iy];
    }
    _rho[nx-1][ny-1] = _rho[0][0];
    // End of boundary conditions at x = Lx, y = Ly 
    
  }
  
  //************************************************************************************************************
   /*!
   * \brief Compute the charge, and approximate the Poisson equation in 3D
   * \param[in] (x,y) particle positions
   * \param[in] (vx,vy) particle velocity
   * \param[in] w particle weight
   * \param[out] E electric field
   */
  //************************************************************************************************************
  
  void computeE(double *Xp,double *Yp,double *VXp,double *VYp,double *Wp)
  {
    // compute the density
    density(Xp,Yp,VXp,VYp,Wp);
    
    // Computation of the total density (multi-species)
    for (int ix = 0; ix < nx; ix++) {
      for (int iy = 0; iy < ny; iy++) {
	_rho_tot[ix][iy]  = _rho[ix][iy] - _rho_eq[ix][iy]; 
      }}
  
    // Numerical resolution of the Poisson equation
    _Efield->poisson_2D(_rho_tot,_phi);
    
    // compute the electric field
    for(int ix = -md; ix < nx+md; ix++ ) {
      for (int iy = -md; iy < ny+md; iy++) {

	if ( points[ix][iy] == 1 ) {
	  
	  // Nonlinear Vlasov equation
	  //----------------------------------------------------------
	  _Ex[ix][iy]   = -(_phi[ix+1][iy]-_phi[ix-1][iy])/(2.0*dx);
	  _Ey[ix][iy]   = -(_phi[ix][iy+1]-_phi[ix][iy-1])/(2.0*dy);
	}}}
  }
    
  //************************************************************************************************************
  /*!
   * \brief Numerical approximation of the characteristics curves F(X,Y,VX,VY)
   * \param[in] tn time 
   * \param[in] dt time step 
   * \param[out] (x,y) particle positions
   * \param[out] (vx,vy) particle velocity
   * \param[out] w particle weight
   */
  //************************************************************************************************************

  void solve(double tn, double dt)
  {
    double Exm1,Ex0,Exp1,Exp2,Eym1,Ey0,Eyp1,Eyp2;
    double Ex,Ey,Bz,dxlBz,dylBz;
    double hx = 1.E-4;
    double hy = 1.E-4;
    double rho0,phi0;
 
    int ixp,iyp;
    double om,x_bis,y_bis;    
    
    double epsilon = _phys->epsilon;
            
    //---------------------------------------------------------------------------------------------------
    //---------------------------------------------------------------------------------------------------
    //  IMEX SCHEME
    //---------------------------------------------------------------------------------------------------
    //---------------------------------------------------------------------------------------------------
    double gamma0 =  1.-1./sqrt(2.);
    double dt1    = gamma0*dt/epsilon;
    double dt2    = (1-gamma0)*dt/epsilon;
    double dt0    = dt/(2.*gamma0*epsilon);

    // First step    
    //-------------------------------------------
    bc(_Xp,_Yp,_VXp,_VYp,_ep,_Wp);
    computeE(_Xp,_Yp,_VXp,_VYp,_Wp);

    for (int l = 0; l < Np; l++) {
      
      ixp = floor((_Xp[l]-X[0])/dx);
      iyp = floor((_Yp[l]-Y[0])/dy);
      
      if ( points[ixp][iyp] == 1 ) {

	x_bis = (_Xp[l]-X[ixp])/dx;
	y_bis = (_Yp[l]-Y[iyp])/dy;
	
	Exm1 = LagP3(y_bis,_Ex[ixp-1][iyp-1],_Ex[ixp-1][iyp],_Ex[ixp-1][iyp+1],_Ex[ixp-1][iyp+2]);
	Ex0  = LagP3(y_bis,_Ex[ixp][iyp-1],  _Ex[ixp][iyp],  _Ex[ixp][iyp+1],  _Ex[ixp][iyp+2]);  
	Exp1 = LagP3(y_bis,_Ex[ixp+1][iyp-1],_Ex[ixp+1][iyp],_Ex[ixp+1][iyp+1],_Ex[ixp+1][iyp+2]);   
	Exp2 = LagP3(y_bis,_Ex[ixp+2][iyp-1],_Ex[ixp+2][iyp],_Ex[ixp+2][iyp+1],_Ex[ixp+2][iyp+2]); 

	Ex   = LagP3(x_bis,Exm1,Ex0,Exp1,Exp2);
	
	Eym1 = LagP3(y_bis,_Ey[ixp-1][iyp-1],_Ey[ixp-1][iyp],_Ey[ixp-1][iyp+1],_Ey[ixp-1][iyp+2]);
	Ey0  = LagP3(y_bis,_Ey[ixp][iyp-1],  _Ey[ixp][iyp],  _Ey[ixp][iyp+1],  _Ey[ixp][iyp+2]);  
	Eyp1 = LagP3(y_bis,_Ey[ixp+1][iyp-1],_Ey[ixp+1][iyp],_Ey[ixp+1][iyp+1],_Ey[ixp+1][iyp+2]);   
	Eyp2 = LagP3(y_bis,_Ey[ixp+2][iyp-1],_Ey[ixp+2][iyp],_Ey[ixp+2][iyp+1],_Ey[ixp+2][iyp+2]); 

	Ey  = LagP3(x_bis,Eym1,Ey0,Eyp1,Eyp2);
	
	Bz   = B_z(tn,_Xp[l],_Yp[l])/epsilon;
	dxlBz = ( B_z(tn,_Xp[l]+hx,_Yp[l]) - B_z(tn,_Xp[l]-hx,_Yp[l]) )/(2*hx*B_z(tn,_Xp[l],_Yp[l]));
	dylBz = ( B_z(tn,_Xp[l],_Yp[l]+hy) - B_z(tn,_Xp[l],_Yp[l]-hy) )/(2*hy*B_z(tn,_Xp[l],_Yp[l]));

	// Update the position in phase space      
	om = dt1*Bz;
	rho0 = 0.5*(_WXp[l]*_WXp[l] + _WYp[l]*_WYp[l]);
	phi0 = max(_ep[l]-rho0,0.)/(_ep[l] + rho0);

	_WX1p[l] = ( _WXp[l] + dt1*( Ex-phi0*_ep[l]*dxlBz + Bz*(_WYp[l] + dt1*(Ey-phi0*_ep[l]*dylBz)) ) )/(1+om*om);
	_WY1p[l] = ( _WYp[l] + dt1*( Ey-phi0*_ep[l]*dylBz - Bz*(_WXp[l] + dt1*(Ex-phi0*_ep[l]*dxlBz)) ) )/(1+om*om);

	_H1p[l]  = Ex*_WX1p[l] + Ey*_WY1p[l];
	_FX1p[l] = Ex-phi0*_ep[l]*dxlBz + Bz*_WY1p[l];
	_FY1p[l] = Ey-phi0*_ep[l]*dylBz - Bz*_WX1p[l];

	
	_Xhp[l]  = _Xp[l]  + dt0*_WX1p[l];
	_Yhp[l]  = _Yp[l]  + dt0*_WY1p[l];

	_ehp[l]  = _ep[l]  + dt0*_H1p[l];

	_WXhp[l] = _WXp[l] + dt0*_FX1p[l];
	_WYhp[l] = _WYp[l] + dt0*_FY1p[l];

	_VXhp[l] = sqrt(2*fabs(_ehp[l]))*_WXhp[l]/(1.E-32+sqrt(_WXhp[l]*_WXhp[l]+_WYhp[l]*_WYhp[l]));
	_VYhp[l] = sqrt(2*fabs(_ehp[l]))*_WYhp[l]/(1.E-32+sqrt(_WXhp[l]*_WXhp[l]+_WYhp[l]*_WYhp[l]));
	
      }
      else {
	_WX1p[l] = 0.; 
	_WY1p[l] = 0.;;
	_H1p[l]  = 0.;
	_FX1p[l] = 0.;
	_FY1p[l] = 0.;

	_WXhp[l] = _WXp[l]; 
	_WYhp[l] = _WYp[l];

	_Xhp[l]  = _Xp[l];
	_Yhp[l]  = _Yp[l];

	_ehp[l]  = _ep[l];

	_VXhp[l] = _VXp[l]; 
	_VYhp[l] = _VYp[l];
      }
    }
    
    // Second step    
    //-------------------------------------------
    
    double R1,R2;

    bc(_Xhp,_Yhp,_VXhp,_VYhp,_ehp,_Wp);
    computeE(_Xhp,_Yhp,_VXhp,_VYhp,_Wp);
    
    for (int l = 0; l < Np; l++) {
      
      ixp = floor((_Xhp[l]-X[0])/dx);
      iyp = floor((_Yhp[l]-Y[0])/dy);
      
      if ( points[ixp][iyp] == 1 ) {

	x_bis = (_Xhp[l]-X[ixp])/dx;
	y_bis = (_Yhp[l]-Y[iyp])/dy;
	
	Exm1 = LagP3(y_bis,_Ex[ixp-1][iyp-1],_Ex[ixp-1][iyp],_Ex[ixp-1][iyp+1],_Ex[ixp-1][iyp+2]);
	Ex0  = LagP3(y_bis,_Ex[ixp][iyp-1],  _Ex[ixp][iyp],  _Ex[ixp][iyp+1],  _Ex[ixp][iyp+2]);  
	Exp1 = LagP3(y_bis,_Ex[ixp+1][iyp-1],_Ex[ixp+1][iyp],_Ex[ixp+1][iyp+1],_Ex[ixp+1][iyp+2]);   
	Exp2 = LagP3(y_bis,_Ex[ixp+2][iyp-1],_Ex[ixp+2][iyp],_Ex[ixp+2][iyp+1],_Ex[ixp+2][iyp+2]); 

	Ex   = LagP3(x_bis,Exm1,Ex0,Exp1,Exp2);
	
	Eym1 = LagP3(y_bis,_Ey[ixp-1][iyp-1],_Ey[ixp-1][iyp],_Ey[ixp-1][iyp+1],_Ey[ixp-1][iyp+2]);
	Ey0  = LagP3(y_bis,_Ey[ixp][iyp-1],  _Ey[ixp][iyp],  _Ey[ixp][iyp+1],  _Ey[ixp][iyp+2]);  
	Eyp1 = LagP3(y_bis,_Ey[ixp+1][iyp-1],_Ey[ixp+1][iyp],_Ey[ixp+1][iyp+1],_Ey[ixp+1][iyp+2]);   
	Eyp2 = LagP3(y_bis,_Ey[ixp+2][iyp-1],_Ey[ixp+2][iyp],_Ey[ixp+2][iyp+1],_Ey[ixp+2][iyp+2]); 

	Ey   = LagP3(x_bis,Eym1,Ey0,Eyp1,Eyp2);
	
	Bz = B_z(tn+dt0,_Xhp[l],_Yhp[l])/epsilon;
	dxlBz = ( B_z(tn+dt0,_Xhp[l]+hx,_Yhp[l]) - B_z(tn+dt0,_Xhp[l]-hx,_Yhp[l]) )/(2*hx*B_z(tn+dt0,_Xhp[l],_Yhp[l]));
	dylBz = ( B_z(tn+dt0,_Xhp[l],_Yhp[l]+hy) - B_z(tn+dt0,_Xhp[l],_Yhp[l]-hy) )/(2*hy*B_z(tn+dt0,_Xhp[l],_Yhp[l]));

	// Update the position in phase space      
	om = dt1*Bz;
	rho0 = 0.5*(_WXhp[l]*_WXhp[l] + _WYhp[l]*_WYhp[l]);
	phi0 = max(_ehp[l]-rho0,0.)/(_ehp[l] + rho0);

	R1 = _WXp[l] + dt2*_FX1p[l];
	R2 = _WYp[l] + dt2*_FY1p[l];

	_WX2p[l] = ( R1 + dt1*( Ex-phi0*_ehp[l]*dxlBz  + Bz*(R2 + dt1*(Ey-phi0*_ehp[l]*dylBz)) ) )/(1+om*om);
	_WY2p[l] = ( R2 + dt1*( Ey-phi0*_ehp[l]*dylBz  - Bz*(R1 + dt1*(Ex-phi0*_ehp[l]*dxlBz)) ) )/(1+om*om);

	_H2p[l]  = Ex*_WX2p[l] + Ey*_WY2p[l];

	_FX2p[l] = Ex-phi0*_ehp[l]*dxlBz + Bz*_WY2p[l];
	_FY2p[l] = Ey-phi0*_ehp[l]*dylBz - Bz*_WX2p[l];
      }
      else {
	_WX2p[l] = 0.; 
	_WY2p[l] = 0.;
	_FX2p[l] = 0.;
	_FY2p[l] = 0.;
	_H2p[l]  = 0.;
      }
    }

    // Update the solution
    for (int l = 0; l < Np; l++) {
      _WXp[l] = _WXp[l] + dt2*_FX1p[l] + dt1*_FX2p[l];
      _WYp[l] = _WYp[l] + dt2*_FY1p[l] + dt1*_FY2p[l];
      _Xp[l]  = _Xp[l]  + dt2*_WX1p[l] + dt1*_WX2p[l];
      _Yp[l]  = _Yp[l]  + dt2*_WY1p[l] + dt1*_WY2p[l];
      _ep[l]  = _ep[l]  + dt2*_H1p[l]  + dt1*_H2p[l] ;

      _VXp[l] = sqrt(2*fabs(_ep[l]))*_WXp[l]/(sqrt(_WXp[l]*_WXp[l]+_WYp[l]*_WYp[l]));
      _VYp[l] = sqrt(2*fabs(_ep[l]))*_WYp[l]/(sqrt(_WXp[l]*_WXp[l]+_WYp[l]*_WYp[l]));
      }
    
    /*
    //------------------------------------------------------------------------------------------------
    //------------------------------------------------------------------------------------------------
    //  RUNGE-KUTTA ORDER 4
    //------------------------------------------------------------------------------------------------
    //------------------------------------------------------------------------------------------------
    // First step    
    //-------------------------------------------
     
    bc(_Xp,_Yp,_VXp,_VYp,_ep,_Wp); 
    computeE(_Xp,_Yp,_VXp,_VYp,_Wp);
 
    for (int l = 0; l < Np; l++) {
      
      ixp = floor((_Xp[l]-X[0])/dx);
      iyp = floor((_Yp[l]-Y[0])/dy);
      
      if ( points[ixp][iyp] == 1 ) {

	x_bis = (_Xp[l]-X[ixp])/dx;
	y_bis = (_Yp[l]-Y[iyp])/dy;
	
	Exm1 = LagP3(y_bis,_Ex[ixp-1][iyp-1],_Ex[ixp-1][iyp],_Ex[ixp-1][iyp+1],_Ex[ixp-1][iyp+2]);
	Ex0  = LagP3(y_bis,_Ex[ixp][iyp-1],  _Ex[ixp][iyp],  _Ex[ixp][iyp+1],  _Ex[ixp][iyp+2]);  
	Exp1 = LagP3(y_bis,_Ex[ixp+1][iyp-1],_Ex[ixp+1][iyp],_Ex[ixp+1][iyp+1],_Ex[ixp+1][iyp+2]);   
	Exp2 = LagP3(y_bis,_Ex[ixp+2][iyp-1],_Ex[ixp+2][iyp],_Ex[ixp+2][iyp+1],_Ex[ixp+2][iyp+2]); 
	Ex   = LagP3(x_bis,Exm1,Ex0,Exp1,Exp2);
	
	Eym1 = LagP3(y_bis,_Ey[ixp-1][iyp-1],_Ey[ixp-1][iyp],_Ey[ixp-1][iyp+1],_Ey[ixp-1][iyp+2]);
	Ey0  = LagP3(y_bis,_Ey[ixp][iyp-1],  _Ey[ixp][iyp],  _Ey[ixp][iyp+1],  _Ey[ixp][iyp+2]);  
	Eyp1 = LagP3(y_bis,_Ey[ixp+1][iyp-1],_Ey[ixp+1][iyp],_Ey[ixp+1][iyp+1],_Ey[ixp+1][iyp+2]);   
	Eyp2 = LagP3(y_bis,_Ey[ixp+2][iyp-1],_Ey[ixp+2][iyp],_Ey[ixp+2][iyp+1],_Ey[ixp+2][iyp+2]); 
	Ey  = LagP3(x_bis,Eym1,Ey0,Eyp1,Eyp2);

	Bz = B_z(tn,_Xp[l],_Yp[l])/epsilon;

	// Update the position in phase space      
	_WX1p[l] = ( _VXp[l] + 0.5*dt*( Ex + (_VYp[l])*Bz)/epsilon );
	_WY1p[l] = ( _VYp[l] + 0.5*dt*( Ey - (_VXp[l])*Bz)/epsilon );
	_X1p[l]  = ( _Xp[l]  + 0.5*dt * _VXp[l]/epsilon );
	_Y1p[l]  = ( _Yp[l]  + 0.5*dt * _VYp[l]/epsilon );
      }
      else {
	_WX1p[l] = _VXp[l]; 
	_WY1p[l] = _VYp[l];
	_X1p[l]  = _Xp[l];
	_Y1p[l]  = _Yp[l];
      }
    }
    
    // Second step    
    //--------------------------------------
   
    bc(_X1p,_Y1p,_WX1p,_WY1p,_ep,_Wp);
    computeE(_X1p,_Y1p,_WX1p,_WY1p,_Wp);
   
    for (int l = 0; l < Np; l++) {

      ixp = floor((_X1p[l]-X[0])/dx);
      iyp = floor((_Y1p[l]-Y[0])/dy);

      if ( points[ixp][iyp] == 1 ) {
	
	x_bis = (_X1p[l]-X[ixp])/dx;
	y_bis = (_Y1p[l]-Y[iyp])/dy;
	
	Exm1 = LagP3(y_bis,_Ex[ixp-1][iyp-1],_Ex[ixp-1][iyp],_Ex[ixp-1][iyp+1],_Ex[ixp-1][iyp+2]);
	Ex0  = LagP3(y_bis,_Ex[ixp][iyp-1],  _Ex[ixp][iyp],  _Ex[ixp][iyp+1],  _Ex[ixp][iyp+2]);  
	Exp1 = LagP3(y_bis,_Ex[ixp+1][iyp-1],_Ex[ixp+1][iyp],_Ex[ixp+1][iyp+1],_Ex[ixp+1][iyp+2]);   
	Exp2 = LagP3(y_bis,_Ex[ixp+2][iyp-1],_Ex[ixp+2][iyp],_Ex[ixp+2][iyp+1],_Ex[ixp+2][iyp+2]); 
	Ex  = LagP3(x_bis,Exm1,Ex0,Exp1,Exp2);
	
	Eym1 = LagP3(y_bis,_Ey[ixp-1][iyp-1],_Ey[ixp-1][iyp],_Ey[ixp-1][iyp+1],_Ey[ixp-1][iyp+2]);
	Ey0  = LagP3(y_bis,_Ey[ixp][iyp-1],  _Ey[ixp][iyp],  _Ey[ixp][iyp+1],  _Ey[ixp][iyp+2]);  
	Eyp1 = LagP3(y_bis,_Ey[ixp+1][iyp-1],_Ey[ixp+1][iyp],_Ey[ixp+1][iyp+1],_Ey[ixp+1][iyp+2]);   
	Eyp2 = LagP3(y_bis,_Ey[ixp+2][iyp-1],_Ey[ixp+2][iyp],_Ey[ixp+2][iyp+1],_Ey[ixp+2][iyp+2]); 
	Ey  = LagP3(x_bis,Eym1,Ey0,Eyp1,Eyp2);
	
	Bz = B_z(tn+0.5*dt,_X1p[l],_Y1p[l])/epsilon;
 
	_WX2p[l] = (_VXp[l] + 0.5*dt*(Ex + (_WY1p[l])*Bz)/epsilon );
	_WY2p[l] = (_VYp[l] + 0.5*dt*(Ey - (_WX1p[l])*Bz)/epsilon );
	_X2p[l]  = (_Xp[l]  + 0.5*dt * (_WX1p[l])/epsilon ) ;
	_Y2p[l]  = (_Yp[l]  + 0.5*dt * (_WY1p[l])/epsilon ) ; 
      }
      else {
	_WX2p[l] = _VXp[l]; 
	_WY2p[l] = _VYp[l];
	_X2p[l]  = _Xp[l];
	_Y2p[l]  = _Yp[l];
      }}
    
    // Third step    
    //--------------------------------------
   
    bc(_X2p,_Y2p,_WX2p,_WY2p,_ep,_Wp);
    computeE(_X2p,_Y2p,_WX2p,_WY2p,_Wp);
   
    for (int l = 0; l < Np; l++) {
      
      ixp = floor((_X2p[l]-X[0])/dx);
      iyp = floor((_Y2p[l]-Y[0])/dy);
      
      if ( points[ixp][iyp] == 1 ) {
	
	x_bis = (_X2p[l]-X[ixp])/dx;
	y_bis = (_Y2p[l]-Y[iyp])/dy;
	
	Exm1 = LagP3(y_bis,_Ex[ixp-1][iyp-1],_Ex[ixp-1][iyp],_Ex[ixp-1][iyp+1],_Ex[ixp-1][iyp+2]);
	Ex0  = LagP3(y_bis,_Ex[ixp][iyp-1],  _Ex[ixp][iyp],  _Ex[ixp][iyp+1],  _Ex[ixp][iyp+2]);  
	Exp1 = LagP3(y_bis,_Ex[ixp+1][iyp-1],_Ex[ixp+1][iyp],_Ex[ixp+1][iyp+1],_Ex[ixp+1][iyp+2]);   
	Exp2 = LagP3(y_bis,_Ex[ixp+2][iyp-1],_Ex[ixp+2][iyp],_Ex[ixp+2][iyp+1],_Ex[ixp+2][iyp+2]); 
	Ex  = LagP3(x_bis,Exm1,Ex0,Exp1,Exp2);
	
	Eym1 = LagP3(y_bis,_Ey[ixp-1][iyp-1],_Ey[ixp-1][iyp],_Ey[ixp-1][iyp+1],_Ey[ixp-1][iyp+2]);
	Ey0  = LagP3(y_bis,_Ey[ixp][iyp-1],  _Ey[ixp][iyp],  _Ey[ixp][iyp+1],  _Ey[ixp][iyp+2]);  
	Eyp1 = LagP3(y_bis,_Ey[ixp+1][iyp-1],_Ey[ixp+1][iyp],_Ey[ixp+1][iyp+1],_Ey[ixp+1][iyp+2]);   
	Eyp2 = LagP3(y_bis,_Ey[ixp+2][iyp-1],_Ey[ixp+2][iyp],_Ey[ixp+2][iyp+1],_Ey[ixp+2][iyp+2]); 
	Ey  = LagP3(x_bis,Eym1,Ey0,Eyp1,Eyp2);
	
	Bz = B_z(tn+dt,_X2p[l],_Y2p[l])/epsilon;
	
	_WX3p[l] = (_VXp[l] + dt*(Ex + (_WY2p[l])*Bz)/epsilon );
	_WY3p[l] = (_VYp[l] + dt*(Ey - (_WX2p[l])*Bz)/epsilon );
	_X3p[l]  = (_Xp[l]  + dt * (_WX2p[l])/epsilon ) ;
	_Y3p[l]  = (_Yp[l]  + dt * (_WY2p[l])/epsilon ) ; 
      }
      else {
	_WX3p[l] = _VXp[l]; 
	_WY3p[l] = _VYp[l];
	_X3p[l]  = _Xp[l];
	_Y3p[l]  = _Yp[l];
      }}
    
    // Fourth step    
    //--------------------------------------
  
    bc(_X3p,_Y3p,_WX3p,_WY3p,_ep,_Wp);
    computeE(_X3p,_Y3p,_WX3p,_WY3p,_Wp);
  
    for (int l = 0; l < Np; l++) {
      
      ixp = floor((_X3p[l]-X[0])/dx);
      iyp = floor((_Y3p[l]-Y[0])/dy);
      
      if ( points[ixp][iyp] == 1 ) {
	
	x_bis = (_X3p[l]-X[ixp])/dx;
	y_bis = (_Y3p[l]-Y[iyp])/dy;
	
	Exm1 = LagP3(y_bis,_Ex[ixp-1][iyp-1],_Ex[ixp-1][iyp],_Ex[ixp-1][iyp+1],_Ex[ixp-1][iyp+2]);
	Ex0  = LagP3(y_bis,_Ex[ixp][iyp-1],  _Ex[ixp][iyp],  _Ex[ixp][iyp+1],  _Ex[ixp][iyp+2]);  
	Exp1 = LagP3(y_bis,_Ex[ixp+1][iyp-1],_Ex[ixp+1][iyp],_Ex[ixp+1][iyp+1],_Ex[ixp+1][iyp+2]);   
	Exp2 = LagP3(y_bis,_Ex[ixp+2][iyp-1],_Ex[ixp+2][iyp],_Ex[ixp+2][iyp+1],_Ex[ixp+2][iyp+2]); 
	Ex  = LagP3(x_bis,Exm1,Ex0,Exp1,Exp2);
	
	Eym1 = LagP3(y_bis,_Ey[ixp-1][iyp-1],_Ey[ixp-1][iyp],_Ey[ixp-1][iyp+1],_Ey[ixp-1][iyp+2]);
	Ey0  = LagP3(y_bis,_Ey[ixp][iyp-1],  _Ey[ixp][iyp],  _Ey[ixp][iyp+1],  _Ey[ixp][iyp+2]);  
	Eyp1 = LagP3(y_bis,_Ey[ixp+1][iyp-1],_Ey[ixp+1][iyp],_Ey[ixp+1][iyp+1],_Ey[ixp+1][iyp+2]);   
	Eyp2 = LagP3(y_bis,_Ey[ixp+2][iyp-1],_Ey[ixp+2][iyp],_Ey[ixp+2][iyp+1],_Ey[ixp+2][iyp+2]); 
	Ey  = LagP3(x_bis,Eym1,Ey0,Eyp1,Eyp2);

	Bz = B_z(tn+dt,_X3p[l],_Y3p[l])/epsilon;
	
	_WX4p[l] = (_VXp[l] + dt*(Ex + (_WY3p[l])*Bz)/epsilon );
	_WY4p[l] = (_VYp[l] + dt*(Ey - (_WX3p[l])*Bz)/epsilon );
	_X4p[l]  = (_Xp[l]  + dt * (_WX3p[l])/epsilon ) ;
	_Y4p[l]  = (_Yp[l]  + dt * (_WY3p[l])/epsilon ) ; 
      }
      else {
	_WX4p[l] = _VXp[l]; 
	_WY4p[l] = _VYp[l];
	_X4p[l]  = _Xp[l];
	_Y4p[l]  = _Yp[l];
      }}
    
    // Update the solution
    for (int l = 0; l < Np; l++) {
      _VXp[l] = (-3*_VXp[l] + 2*_WX1p[l] + 4*_WX2p[l] + 2*_WX3p[l] + _WX4p[l])/6.;
      _VYp[l] = (-3*_VYp[l] + 2*_WY1p[l] + 4*_WY2p[l] + 2*_WY3p[l] + _WY4p[l])/6.;
      _Xp[l]  = (-3*_Xp[l]  + 2*_X1p[l]  + 4*_X2p[l]  + 2*_X3p[l]  + _X4p[l] )/6.;
      _Yp[l]  = (-3*_Yp[l]  + 2*_Y1p[l]  + 4*_Y2p[l]  + 2*_Y3p[l]  + _Y4p[l] )/6.; 
      _ep[l]  = 0.5*(_VXp[l]*_VXp[l]+_VYp[l]*_VYp[l]);
    }
    */    
  }

  //************************************************************************************************************
  /*!
   * \brief Boundary conditions
   * \param[in] (x,y,z) particle positions
   * \param[in] (vx,vy,vz) particle velocity
   * \param[in] w particle weight
   */
  //************************************************************************************************************
  
  void bc(double *Xp,double *Yp, double *VXp,double *VYp, double *ep,double *Wp)
  {
    
    double Lx = X[nx-1]-X[0];
    double Ly = Y[ny-1]-Y[0];
    
    for (int l = 0; l < Np; l++) {
      while ( Xp[l] < X[0])    { Xp[l] += Lx; }
      
      while ( Xp[l] >= X[nx-1]) { Xp[l] -= Lx; }

      while ( Yp[l] < Y[0])    { Yp[l] += Ly; }
      
      while ( Yp[l] >= Y[ny-1]) { Yp[l] -= Ly; }
    }
  
  }

  //******************************************************************
  /*!
   * \brief Diagnostic : Save the data in a file and check the resolution
   * \param tn time
   * \paramdt time step
   * \param num iteration number
   */

  void diagnostic(double dt, double tn) 
  {
    double EPSI = 1.E-12;
    ostringstream ost0(" ");
    ost0 << _num;  
    string fname0("p.");
    fname0 += ost0.str();
    ofstream getp(fname0.c_str(),ios::out); 

    double mass0 = 0.;    
    double m1x0  = 0.;
    double m1y0  = 0.;
    double ekin0 = 0.;
    double mu0   = 0.;
    
    for (int l = 0; l < Np; l++) {
      mass0  += _Wp[l];

      m1x0   += _VXp[l]*_Wp[l];
      m1y0   += _VYp[l]*_Wp[l];

      ekin0  +=  0.5*(_VXp[l]*_VXp[l] + _VYp[l]*_VYp[l])*_Wp[l];
      mu0    +=  _ep[l]*_Wp[l]/B_z(tn,_Xp[l],_Yp[l]);
      
      getp << _Xp[l]<<" "<< _Yp[l]<<" "<< _VXp[l]<<" "<< _VYp[l]<<" "<< _ep[l]<<" "<<_Wp[l] <<"\n";
    }
    getp.close();
   
    double mass_tot = 0.;
    double mass = 0.;
    double m1x  = 0.;
    double m1y  = 0.;
    double ee0  = 0.;
    double ee1  = 0.;
    double ee2  = 0.;
    double maxi = 0.;


    for (int ix = 0; ix < nx-1; ix++) {
      for (int iy = 0; iy < ny-1; iy++) {
	mass_tot += _rho_tot[ix][iy];
	mass += _rho[ix][iy];  
	m1x  += _Jx[ix][iy];
	m1y  += _Jy[ix][iy];
	ee0  += _Ex[ix][iy]*_Ex[ix][iy]+_Ey[ix][iy]*_Ey[ix][iy];
	ee1  += _rho[ix][iy]*_phi[ix][iy];
	ee2  += pow(_phi[ix][iy],2);

	maxi = max(fabs(_Ex[ix][iy]),maxi);
	maxi = max(fabs(_Ey[ix][iy]),maxi);
      }
    }
    
    mass *= dx*dy;
    mass_tot *= dx*dy;
    m1x  *= dx*dy;
    m1y  *= dx*dy;
    ee0  *= 0.5*dx*dy;
    ee1  *= 0.5*dx*dy;
    ee2  *= dx*dy;

    cout <<"Particle diagnostics : \n";
    cout <<"tn = "<<tn<<", mass = "<<mass0<<", m1 =  "<<m1x0+m1y0<<", ekin =  "<<ekin0<<"\n";
    cout <<"Macroscopic diagnostics : \n";
    cout <<"tn = "<<tn<<", total mass = "<<mass_tot<<", mass = "<<mass<<", epot = "<<ee0<<"\n";
    cout <<"tot. energy =  "<<ee0+ekin0<<"\n";

           
    ofstream getE("e.out",ios::app); 
     
    getE<<tn<<" "<<mass0<<" "<<m1x0<<" "<<m1y0<<" "<<ekin0<<" "<<ee0<<" "<<mu0<<" "<<ee0+ekin0<<" "<<ee1+ekin0<<" "<<ee2<<"\n";
    
    char vtkname[12];
    sprintf(vtkname ,"rho%04d.vtk",_num);
    Write_VTK_Structured_Grid(X, Y, _rho, nx, ny, vtkname);
    char vtkname2[12];
    sprintf(vtkname2 ,"phi%04d.vtk",_num);
    Write_VTK_Structured_Grid(X, Y, _phi, nx, ny, vtkname2);

    _num++;
  }
  
private:

  double B_z(double tn,double x,double y)
  {
    return 1.;///sqrt(100-(x*x+y*y));//+0.01*cos(7.0*atan2(y,x));
  }   

  //******************************************************************
  /*!
   * \brief VTK output
   */
  
  void Write_VTK_Structured_Grid(double *x, double *y,double **A, int ni, int nj,const char *filename) 
  {
    FILE *out;
    out = fopen(filename,"w");

    // With Visit
    //----------------------------------------
    fprintf(out,"# vtk DataFile Version 3.0\n");
    fprintf(out,"Insert Any Information Here.\n");
    fprintf(out,"ASCII\n");
    fprintf(out,"DATASET STRUCTURED_GRID\n");
    fprintf(out,"DIMENSIONS %d %d %d\n",ni,nj,1);
    fprintf(out,"POINTS %d double\n",ni*nj);
    
    for(int j = 0; j < nj; j++) {
      for(int i = 0; i < ni; i++) {
	fprintf(out,"%f %f %f\n",x[i],y[j],0.0);
      }}

    fprintf(out,"POINT_DATA %d\n",ni*nj);
    fprintf(out,"SCALARS density double 1\n");
    fprintf(out,"LOOKUP_TABLE default\n");
    
    for(int j = 0; j < nj; j++) {
      for(int i = 0; i < ni; i++) {
	if ( points[i][j] == 1 )
	  fprintf(out,"%f\n",A[i][j]);
	else
	  fprintf(out,"%f\n", -1.0E12);
      }}
    
    /*
    // With Gnuplot
    //------------------------------
    for(int j = 0; j < nj; j+=1) {
      for(int i = 0; i < ni; i+=1) {
	if ( points[i][j] == 1 ) {
	  fprintf(out,"%f %f %f\n",x[i],y[j],A[i][j]);
	}
	else {
	  fprintf(out,"%f %f %f\n",x[i],y[j],-1.E12);
	}
      }
      fprintf(out,"\n");
    }
    */
    
  fclose(out);
  }
  
  //******************************************************************
  /*!
   * \brief interpolation with Lagrange basis
   * \param[in] x points to compute
   * \param[in] f0,f1,f2,f3 values on the mesh points
   * \return interpolated value of the function in x
   *
   */
  
  double LagP3(double x, double f0, double f1,double f2, double f3) 
  {
    //return  x*(x-1)*(2-x)*f0/6. - (x-1)*(x+1)*(2-x)*f1/2. + 0.5*x*(x+1)*(2-x)*f2 + (x-1)*(x)*(x+1)*f3/6.;
    return  (1-x)*f1 + x*f2;
  
  }
  

  //******************************************************************
  
  // Mesh in space and velocity
  
  Mesh* _msh;
  
  int _num;

  int nx;
  int ny;
  int Np;
    
  double* X;
  double* Y;

  double dx;
  double dy;
  int** points;

  // Poisson equation
  PoissonDirichlet_2D *_Efield;
  // Physical parameters
  Physics* _phys;
  //PoissonPeriodicDirichlet_2D *_Efield;

  
  // Array 
  double *_Xp;
  double *_Yp;
  double *_VXp;
  double *_VYp;
  double *_WXp;
  double *_WYp;
  double *_ep;

  double *_X1p;
  double *_Y1p;
  double *_WX1p;
  double *_WY1p;
  double *_FX1p;
  double *_FY1p;
  double *_H1p;
  
  double *_X2p;
  double *_Y2p;
  double *_WX2p;
  double *_WY2p;
  double *_FX2p;
  double *_FY2p;
  double *_H2p;

  
   
  double *_Xhp;
  double *_Yhp;
  double *_ehp;
  double *_WXhp;
  double *_WYhp;
  double *_VXhp;
  double *_VYhp;

  double *_X3p;
  double *_Y3p;
  double *_WX3p;
  double *_WY3p;
   
  double *_X4p;
  double *_Y4p;
  double *_WX4p;
  double *_WY4p;

  double *_Wp;

  double **_Ex;
  double **_Ey;

  double **_rho;
  double **_rho_tot;
  double **_rho_eq;

  double **_Jx;
  double **_Jy;

  double **_phi;
  double **_phi0;
      
};

#endif

