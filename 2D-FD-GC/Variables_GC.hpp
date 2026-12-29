#ifndef VARIABLES_GC_HPP_
#define VARIABLES_GC_HPP_
 
//******************************************************************
/*!
 * \file Variables_GC.hpp
 * \brief Class for Guiding Centre Equation variables \f$\phi$\f
 * \author Francis FILBET
 * \version 0.1
 * \date 27/01/2012
 */
//******************************************************************

#include <stdlib.h>
#include <stdio.h>

#include "Mesh.hpp"
#include "PoissonDirichlet_2D.hpp"
#include "Poisson_nonlinear_2D.hpp"
#include "Parameter.hpp" 
#include "DShape.hpp" 

/*! \class Variables_GC
 * \brief Guiding Centre Equation variables \f$\phi\f$ for potential 
 * and \f$ \rho \f$ for charge density
 *  
 */

class  Variables_GC {

public:

  //******************************************************************
  /*!
   * \brief Constructor
   * \param msh link on the mesh
   *
   */
  Variables_GC(Mesh* msh, PoissonDirichlet_2D* Efield) 
    : _msh(msh), _Efield(Efield) {
   
    _num = 0;
    nx   = _msh->nx(); 
    ny   = _msh->ny();

    X = _msh->X(); 
    Y = _msh->Y();
    
    dx = X[1]-X[0];
    dy = Y[1]-Y[0];
    
    points = _msh->points();

    int id;
    MPI_Comm_rank (MPI_COMM_WORLD,&id);
    if ( id == 0 ) {
      cout << "-------------------------------------------------------------------------------------\n";
      cout << "                                                                                     \n";
      cout << " - Mathematical Models : GUIDING CENTRE MODELS                                       \n";
    }
    // allocate the density
    _rho       = dmatrix(-md,nx-1+md,-md,ny-1+md);
    _rho_eq    = dmatrix(-md,nx-1+md,-md,ny-1+md);
    _rho0      = dmatrix(-md,nx-1+md,-md,ny-1+md);
    // allocate the potential on xi
    _phi       = dmatrix(-md,nx+md,-md,ny+md);
    _rhs       = dmatrix(-md,nx-1+md,-md,ny-1+md);
    // allocate the drift velocity on x_{i}
    _Ux   = dmatrix(-md,nx-1+md,-md,ny-1+md);
    _Uy   = dmatrix(-md,nx-1+md,-md,ny-1+md);
    
    _dxUx = dmatrix(-md,nx-1+md,-md,ny-1+md);
    _dxUy = dmatrix(-md,nx-1+md,-md,ny-1+md);
    _dyUx = dmatrix(-md,nx-1+md,-md,ny-1+md);
    _dyUy = dmatrix(-md,nx-1+md,-md,ny-1+md);
    
#pragma omp parallel for num_threads(numberofthreads)
    for(int ix = -md; ix < nx+md; ix++) {
      for(int iy = -md; iy < ny+md; iy++) {
	_Ux[ix][iy]   = 0.;
	_Uy[ix][iy]   = 0.;
	_dxUx[ix][iy] = 0.;
	_dyUx[ix][iy] = 0.;
	_dxUy[ix][iy] = 0.;
	_dyUy[ix][iy] = 0.;
      }}
    // density, potential and source are only computed in the domain : 0 elsewhere
    for(int ix = -md; ix < nx+md; ix++) {
      for(int iy = -md; iy < ny+md; iy++) {
	_rho[ix][iy]    = 0.;
	_rho_eq[ix][iy] = 0.;
	_rho0[ix][iy]   = 0.;
	_rhs[ix][iy]    = 0.;
      }}
    for(int ix = -md; ix <= nx+md; ix++) {
      for(int iy = -md; iy <= ny+md; iy++) {
	_phi[ix][iy] = 0.;
      }}
   
    // Opening file for saving
    ofstream getEvol("Evolution.out",ios::out);
  }
 
  //******************************************************************
  /*!
   * \brief Destructor
   * \param 
   *
   */
  ~Variables_GC()
  {
    free_dmatrix(_rho,-md,-md);
    free_dmatrix(_rho_eq,-md,-md);
    free_dmatrix(_rho0,-md,-md);
    free_dmatrix(_phi,-md,-md);
    free_dmatrix(_rhs,-md,-md);
    free_dmatrix(_Ux,-md,-md);
    free_dmatrix(_Uy,-md,-md);
    free_dmatrix(_dxUx,-md,-md);
    free_dmatrix(_dyUx,-md,-md);
    free_dmatrix(_dxUy,-md,-md);
    free_dmatrix(_dyUy,-md,-md);
  
  }

  //******************************************************************
  /*!
   * \brief Accessor
   * Used temporaly
   */

  double** rho() { return _rho; }

  double** phi() { return _phi; }

  double** Ux() { return _Ux; }
  
  double** Uy() { return _Uy; }
  
  double** dxUx() { return _dxUx; }
  
  double** dxUy() { return _dxUy; }
  
  double** dyUx() { return _dyUx; }
  
  double** dyUy() { return _dyUy; }
    
  //******************************************************************
  /*!
   * \brief Initialisation of density and data F0(V,U,X,Y)
   */

  void initialise(int k) 
  {  
    //--------------------------------------------------------------------------------------------------- 
    // HERE WE HAVE THE CHOICE BETWEEN :
    // - D shape domain : computation of a stable steady state
    // - Disk domain    : computation of the diocotron instability
    //--------------------------------------------------------------------------------------------------- 
    
    double EPSI = 1.E-12;   
    int id;
    MPI_Comm_rank (MPI_COMM_WORLD,&id);     
    double x,y,xi1,xi2;
    double r,n_in;
    int nn;
    
    if (k== 1) {
      // for a D shape
      //--------------------------------------------------------------------------------------------------------------------
     
      if ( id == 0 ) {
	cout<<"                       : Initialization for stability of a D shape geometry.          \n";
	cout<<"-------------------------------------------------------------------------------------\n";
      }
      double epsilon = 0.01;
      double r0 = 5.;
      double r2,d2,d1;
      
      DShape* ddd = new DShape();
      
#pragma omp parallel for num_threads(numberofthreads)
      for (int ix = -md; ix < nx+md; ix++) { 
	x = X[ix]; 	      	
	for (int iy = -md; iy < ny+md; iy++)  { 
	  y = Y[iy]; 	
	  r2 = sqrt(x*x+y*y);
	  _rho0[ix][iy] = 0.;
      }}
      
      //Poisson_nonlinear_2D Enl(_msh);
      //Enl.poisson_nonlinear_2D(_rho0,_phi);
      
#pragma omp parallel for private (x,y,xi1,xi2) num_threads(numberofthreads)
      for (int ix = -md; ix < nx+md; ix++) {  	      	
	x = X[ix];
	for (int iy = -md; iy < ny+md; iy++)  {  	
	  y = Y[iy];
	  _rho0[ix][iy]   = 0.;
	  _rho[ix][iy]    = 0.;
	  _rho_eq[ix][iy] = 0.;
	  r = sqrt(x*x+y*y);

	  _rho_eq[ix][iy] = exp(-0.125*r*r);
	  _rho[ix][iy]   = (1.+epsilon*cos(7.0*atan2(y,x)))*_rho_eq[ix][iy];	
	    
	    
	  // perturbation of a steady state solution
	  //--------------------------------------------
	  //_rho[ix][iy]    =  (1.+epsilon*cos(7.0*atan2(y,x)))*Enl.G(_phi[ix][iy]);
	  //_rho_eq[ix][iy] =  Enl.G(_phi[ix][iy]);
	}}
    }
    else { if (k == 0) {
	
	// for a disk shape	
	//-------------------------------------------------------------------------------------------------------------------------------
	if ( id == 0 ) {
	  cout<<"                       : Initialization of the diocotron instability for a disk.     \n";
	  cout<<"-------------------------------------------------------------------------------------\n";
	}
	double epsilon = 1.E-2;
	
#pragma omp parallel for private (x,y,r) num_threads(numberofthreads)    
	for (int ix = -md; ix < nx+md; ix++) {  	      	
	  x = X[ix];
	  for (int iy = -md; iy < ny+md; iy++)  {  	
	    y = Y[iy];

	    // smooth inital data : - \Delta \phi = \rho  and \nabla^\perp phi .  \nabla rho = 0    
	    // (diocotron instability of Yang and Filbet, J. Comput. Phys. 279 (2014))
	    //------------------------------------------------------------------------------------
	    _rho0[ix][iy]   = 0.;
	    _rho[ix][iy]    = 0.;
	    _rho_eq[ix][iy] = 0.;
	    r = sqrt(x*x+y*y);

	    if ( r<=8 && r>=5 ) {
	      _rho_eq[ix][iy] = exp(-4.*(r-6.5)*(r-6.5));
	      _rho[ix][iy]   = (1.+epsilon*cos(7.0*atan2(y,x)))*_rho_eq[ix][iy];	
	      
	    }	
	    /*
	    // discontinuous inital data
	    //--------------------------
	    
	    _rho0[ix][iy]   = 0.;
	    _rho[ix][iy]    = 0.;
	    _rho_eq[ix][iy] = 0.;
	    r = sqrt(x*x+y*y);
	    if ( r<=5 && r>=4 ) {
	      _rho[ix][iy]   = (1.+epsilon*cos(4.0*atan2(y,x)));
	      _rho_eq[ix][iy] =  1.;
	    }
	    */
	    
	  }}
      }
      else {
	if ( id == 0 ) {
	  cout<<"                     : No initialization.\n";
	}
	return; }
    }
  }
  
  //******************************************************************
  /*!
   * \brief Set the boundary condition
   * \param rho density
   */
  
  void bc(double**tab) 
  {
    int ix, iy;
    int ghost_num = _msh->ghost_num();
    
#pragma omp parallel for private (ix,iy) num_threads(numberofthreads)  
    for (int i_ghost = 0; i_ghost < ghost_num; i_ghost++) {
      ix = _msh->ix(i_ghost);
      iy = _msh->iy(i_ghost);
      // for D shape : look on G(phi)
      tab[ix][iy] = _rho_eq[ix][iy];
    }
    return; 
  }
  
  //******************************************************************
  /*!
   * \brief Compute the velocity of the Vlasov-Poisson system U(X,Y)
   * at grid points for semi-lagrangian method
   */
  
  void computeU_x(double **rho)
  {
    // solve the Poisson equation from rho  
    
#pragma omp parallel for num_threads(numberofthreads)        
    for(int ix = -md; ix < nx+md; ix++ ) {
      for (int iy = -md; iy < ny+md; iy++) {     
	_rhs[ix][iy] = rho[ix][iy] - _rho0[ix][iy];
      }}
    
    _Efield->poisson_2D(_rhs,_phi);

#pragma omp parallel for num_threads(numberofthreads)  
    for (int iy = -md; iy < ny+md; iy++) {     
      for(int ix = -md; ix < nx+md; ix++ ) {

	if ( points[ix][iy] == 1 ) {
	  // second order approximation
	  /*
	  _Ux[ix][iy]   = -(_phi[ix][iy+1]-_phi[ix][iy-1])/(2.0*dy);
	  _Uy[ix][iy]   = +(_phi[ix+1][iy]-_phi[ix-1][iy])/(2.0*dx);
	  
	  _dxUx[ix][iy] = -(_phi[ix+1][iy+1]-_phi[ix+1][iy-1]-_phi[ix-1][iy+1]+_phi[ix-1][iy-1])/(4*dx*dy);
	  _dyUx[ix][iy] = -(_phi[ix][iy+1]  -2.*_phi[ix][iy]                  +_phi[ix][iy-1]  )/(dy*dy);	
	  
	  _dyUy[ix][iy] = +(_phi[ix+1][iy+1]-_phi[ix+1][iy-1]-_phi[ix-1][iy+1]+_phi[ix-1][iy-1])/(4*dx*dy);
	  _dxUy[ix][iy] = +(_phi[ix+1][iy]  -2.0*_phi[ix][iy]                 +_phi[ix-1][iy]  )/(dx*dx);
	  */
	
	 // fourth order approximation
	_Ux[ix][iy]  = -( _phi[ix][iy-2] + 8.*(_phi[ix][iy+1]-_phi[ix][iy-1]) - _phi[ix][iy+2]) /(12.*dy);
	_Uy[ix][iy]  = +( _phi[ix-2][iy] + 8.*(_phi[ix+1][iy]-_phi[ix-1][iy]) - _phi[ix+2][iy]) /(12.*dx);
	  
	_dxUx[ix][iy] = -(64.*(_phi[ix+1][iy+1]-_phi[ix+1][iy-1]-_phi[ix-1][iy+1]+_phi[ix-1][iy-1]) + 
			  8.*(-_phi[ix+2][iy+1]-_phi[ix+1][iy+2]-_phi[ix-1][iy-2]-_phi[ix-2][iy-1] +
			      _phi[ix-1][iy+2]+_phi[ix-2][iy+1]+_phi[ix+1][iy-2]+_phi[ix+2][iy-1]  ) +
			  _phi[ix+2][iy+2] - _phi[ix-2][iy+2] - _phi[ix+2][iy-2]+ _phi[ix-2][iy-2])/(144.*dx*dy);

	_dyUx[ix][iy] = -(-_phi[ix][iy-2] +16.*(_phi[ix][iy-1]+_phi[ix][iy+1])-30.*_phi[ix][iy]-_phi[ix][iy+2])/(12.*dy*dy);
	
	_dyUy[ix][iy] = +(64.*(_phi[ix+1][iy+1]-_phi[ix+1][iy-1]-_phi[ix-1][iy+1]+_phi[ix-1][iy-1]) + 
			  8.*(-_phi[ix+2][iy+1]-_phi[ix+1][iy+2]-_phi[ix-1][iy-2]-_phi[ix-2][iy-1] +
			      _phi[ix-1][iy+2]+_phi[ix-2][iy+1]+_phi[ix+1][iy-2]+_phi[ix+2][iy-1]  ) + 
			  _phi[ix+2][iy+2] - _phi[ix-2][iy+2] - _phi[ix+2][iy-2]+ _phi[ix-2][iy-2])/(144.*dx*dy);
	
	_dxUy[ix][iy] = +(-_phi[ix-2][iy] +16.*(_phi[ix-1][iy]+_phi[ix+1][iy])-30.*_phi[ix][iy]-_phi[ix+2][iy])/(12.*dx*dx);
     
	}
      }}
  }
  
  //******************************************************************
  /*!
   * \brief interpolation in 2d with Lagrange basis
   * \param[in] (xp,yp) points to compute
   * \param[in] V values on the mesh points
   * \return interpolated value of the function in x
   *
   */
  
  void interpol2D(double xp, double yp,double **V, double &Up,double &dxUp,double &dyUp) 
  {
    double Vpm1,Vp0,Vp1,Vp2;
    
    // locate foot point / (ixp,iyp) point bottom-left of the cell which contains the foot
    
    // - compute  basis in x direction / on [0,1]
    double x_bis; 
    if ( xp >= X[nx-1] ) { xp = X[nx-1]; }
    if ( xp < X[0] )     { xp = X[0];    }
    
    // - compute  basis in y direction / on [0,1]
    double y_bis;
    if ( yp >= Y[ny-1] ) { yp = Y[ny-1];  }
    if ( yp < Y[0] )     { yp = Y[0];     }
   
    int ixp = floor((xp-X[0])/dx);
    int iyp = floor((yp-Y[0])/dy);
   
    x_bis = (xp-X[ixp])/dx;
    y_bis = (yp-Y[iyp])/dy;
    
    // Lagrange interpolation
    Vpm1 = LagP3(y_bis,V[ixp-1][iyp-1],V[ixp-1][iyp],V[ixp-1][iyp+1],V[ixp-1][iyp+2]);
    Vp0  = LagP3(y_bis,V[ixp][iyp-1],  V[ixp][iyp],  V[ixp][iyp+1],  V[ixp][iyp+2]);  
    Vp1  = LagP3(y_bis,V[ixp+1][iyp-1],V[ixp+1][iyp],V[ixp+1][iyp+1],V[ixp+1][iyp+2]);   
    Vp2  = LagP3(y_bis,V[ixp+2][iyp-1],V[ixp+2][iyp],V[ixp+2][iyp+1],V[ixp+2][iyp+2]); 
    
    Up   = LagP3(x_bis,Vpm1,Vp0,Vp1,Vp2);
    dxUp = LagP3p(x_bis,Vpm1,Vp0,Vp1,Vp2);
    
    Vpm1 = LagP3p(y_bis,V[ixp-1][iyp-1],V[ixp-1][iyp],V[ixp-1][iyp+1],V[ixp-1][iyp+2]);
    Vp0  = LagP3p(y_bis,V[ixp][iyp-1],  V[ixp][iyp],  V[ixp][iyp+1],  V[ixp][iyp+2]);  
    Vp1  = LagP3p(y_bis,V[ixp+1][iyp-1],V[ixp+1][iyp],V[ixp+1][iyp+1],V[ixp+1][iyp+2]);   
    Vp2  = LagP3p(y_bis,V[ixp+2][iyp-1],V[ixp+2][iyp],V[ixp+2][iyp+1],V[ixp+2][iyp+2]); 
    dyUp = LagP3(x_bis,Vpm1,Vp0,Vp1,Vp2);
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
    double tmp1,x,y ;
    char vtkname[12];
    
    cout.precision(12);
    // Compute total mass
    double sol,mass       = 0.0;
    double erreur2 = 0.;
    double erreur1 = 0.;

    for (int ix = 0; ix < nx; ix++) {  	      	      
      x = X[ix];
      for (int iy = 0; iy < ny; iy++)  {
	y = Y[iy];

	if(points[ix][iy] == 1){
	  tmp1 = _rho[ix][iy];  	      		  
	  mass += tmp1;
	  sol = exp(-0.5*(pow(x+3*tn,2) + pow(y-2*tn,2)));
	  erreur2 = max(erreur2, fabs(sol-_rho[ix][iy]));
	  erreur1 += fabs(sol-_rho[ix][iy]);
	}
      }
    }
    
    mass *= dx*dy;
    erreur1 *= dx*dy;
    
    // Evolution
    ofstream getEvol("Evolution.out",ios::app);
    getEvol.precision(12);
    cout.precision(12);
    //compute energy
    double ee      = 0.;
    double e2      = 0.;
    double rho_max = -1.0e+8;
    double rho_min = +1.0e+8;
    double rho_4   = 0.0;
    double rho_2   = 0.0;
    double E_pol   = 0.0;
    double Ux,Uy;
    double m2      = 0.0;

    for (int ix = 0; ix < nx; ix++) {  	      	      
      for (int iy = 0; iy < ny; iy++)  {
	if(points[ix][iy] == 1){	  
	  
	  Ux   = -(_phi[ix][iy+1]-_phi[ix][iy-1])/(2.0*dy);
	  Uy   = +(_phi[ix+1][iy]-_phi[ix-1][iy])/(2.0*dx);
	  	 
	  e2    = max(e2,fabs(Ux));
	  e2    = max(e2,fabs(Uy));

	  ee    += Ux*Ux + Uy*Uy;
	  
	  E_pol += _phi[ix][iy] * _rho[ix][iy];	   	   

	  m2    += _rho[ix][iy]*(X[ix]*X[ix] + Y[iy]*Y[iy]);	  
	  rho_2 += pow(_rho[ix][iy], 2);
	  rho_4 += pow(_rho[ix][iy], 4);
	  
	  if(rho_max < _rho[ix][iy])
	    rho_max = _rho[ix][iy];
	  if(rho_min > _rho[ix][iy])
	    rho_min = _rho[ix][iy];
	}
      }
    }

    
    ee      *= dx*dy;
    rho_2   *= dx*dy;
    rho_2 = sqrt(rho_2);
    rho_4   *= dx*dy;
    rho_4 = sqrt(sqrt(rho_4));
    E_pol   *= 0.5*dx*dy;
    m2      *= dx*dy;
  
    getEvol<<tn<<" "<<mass<<" "<<m2<<" "<<E_pol<<" "<<rho_2<<" "<<rho_4<<" "<<sqrt(ee)<<" "<<e2<<" "<<rho_min<<endl;  
    cout   <<tn<<" "<<mass<<" "<<m2<<" "<<E_pol<<" "<<rho_2<<" "<<rho_4<<" "<<sqrt(ee)<<" "<<rho_max<<" "<<rho_min<<" "<<erreur2<<" "<<erreur1<<endl;
  
    // plot density
    sprintf(vtkname ,"rho%04d.vtk",_num);
    Write_VTK_Structured_Grid(X, Y, _rho, nx, ny, vtkname);
    
    sprintf(vtkname ,"phi%04d.vtk",_num);
    Write_VTK_Structured_Grid(X, Y, _phi, nx, ny, vtkname);

    sprintf(vtkname ,"vel%04d.vtk",_num);
    Write_VTK_Structured_Grid_velocity(X, Y, _phi, nx, ny, vtkname);

    _num++;
  }


private:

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
    return  x*(x-1)*(2-x)*f0/6. - (x-1)*(x+1)*(2-x)*f1/2. + 0.5*x*(x+1)*(2-x)*f2 + (x-1)*(x)*(x+1)*f3/6.;
  }
  
  double LagP3p(double x, double f0, double f1,double f2, double f3) 
  {
    return  (-3*x*x+6*x-2)*f0/6 + (3*x*x-1)*f3/6 + (3*x*x-4*x-1)*f1/2. + (-3*x*x+2*x+2)*f2/2.;
  }

  //******************************************************************
  /*!
   * \brief VTK output
   */
  void Write_VTK_Structured_Grid(double *x, double *y,double **A, int ni, int nj,const char *filename) 
  {
    FILE *out;
    out = fopen(filename,"w");

    // DIAGNOSTIC WITH VISIT : 
    //-----------------------------
    /*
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
    */ 
    
    // DIAGNOSTIC WITH GNUPLOT : 
    //-----------------------------
    double x0,y0;
    for(int j = 0; j < nj; j+=2) {
      y0 = y[j];
      for(int i = 0; i < ni; i+=2) {
	x0 = x[i];  
	if ( points[i][j] == 1 )
	  fprintf(out,"%f %f %f\n",x0,y0,A[i][j]);
	else 
	  fprintf(out,"%f %f %f\n",x0,y0,-1.E+12);
      }
      fprintf(out,"\n");
    }
    
    fclose(out);
  }
  
  void Write_VTK_Structured_Grid_velocity(double *x, double *y,double **A, int ni, int nj,const char *filename) 
  {
    FILE *out;
    out = fopen(filename,"w");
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
    fprintf(out,"VECTORS velocity double\n");
    
    double Ux, Uy;
    double dx = X[1]-X[0];
    double dy = Y[1]-Y[0];
    
    for(int j = 0; j < nj; j++) {
      for(int i = 0; i < ni; i++) {
	if ( points[i][j] == 1 ) {
	  Ux   = -(A[i][j+1]-A[i][j-1])/(2.0*dy);
	  Uy   = +(A[i+1][j]-A[i-1][j])/(2.0*dx);
	  fprintf(out,"%f %f %f\n",Ux, Uy, 0.0);
	}
	else
	  fprintf(out,"%f %f %f\n",1.E-12,1.E-12, 0.0);
      }}
    
    fclose(out);
  }
  
  //******************************************************************
  
  // Mesh in space and velocity
  Mesh* _msh;
  
  int _num;
  
  int nx;
  int ny;
  
  double* X;
  double* Y;
  
  double dx;
  double dy;
  
  int** points;
  
  // Poisson equation
  PoissonDirichlet_2D *_Efield;
  
  // Array 
  double **_rho;
  double ** _rho_eq;
  double **_rho0;
  double **_rhs;
  
  double **_phi;
  
  double **_Ux, **_Uy;
  
  double **_dxUx, **_dxUy;
  double **_dyUx, **_dyUy;
  
};

#endif

