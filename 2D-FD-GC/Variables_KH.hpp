#ifndef VARIABLES_KH_HPP_
#define VARIABLES_KH_HPP_
 
//******************************************************************
/*!
 * \file Variables_KH.hpp
 * \brief Class for Kelvin-Helmoltz instability variables \f$\phi$\f
 * \author Francis FILBET
 * \version 0.1
 * \date 27/01/2012
 */
//******************************************************************

#include <stdlib.h>
#include <stdio.h>

#include "Array.hpp"
#include "Mesh.hpp"
#include "PoissonPeriodicDirichlet_2D.hpp"

#include "Parameter.hpp"

/*! \class Variables_KH
 * \brief 2D incompressible Euler Equation variables \f$\phi\f$ for potential 
 * and \f$ \rho \f$ for charge density
 *  
 */

class  Variables_KH {

public:

  //******************************************************************
  /*!
   * \brief Constructor
   * \param msh link on the mesh
   *
   */
  Variables_KH(Mesh* msh, PoissonPeriodicDirichlet_2D* Efield) 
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
     cout << "\n";
     cout << " - Mathematical Models : 2D INCOMPRESSIBLE EULER SYSTEM                              \n";
     cout << "-------------------------------------------------------------------------------------\n";
    }
     
    // allocate the density
    _rho     = dmatrix(-md,nx-1+md,-md,ny-1+md);
    _rho_eq  = dmatrix(-md,nx-1+md,-md,ny-1+md);
    
    // allocate the potential on xi
    _phi    = dmatrix(-md-2,nx+md+2,-md-2,ny+md+2);
    _phi_eq = dmatrix(-md-2,nx+md+2,-md-2,ny+md+2);
    _Phi_ty = dvector(0,ny-1);
        
    // allocate the drift velocity on x_{i}
    _Ux   = dmatrix(-md,nx-1+md,-md,ny-1+md);
    _Uy   = dmatrix(-md,nx-1+md,-md,ny-1+md);
    
    _dxUx = dmatrix(-md,nx-1+md,-md,ny-1+md);
    _dxUy = dmatrix(-md,nx-1+md,-md,ny-1+md);
    _dyUx = dmatrix(-md,nx-1+md,-md,ny-1+md);
    _dyUy = dmatrix(-md,nx-1+md,-md,ny-1+md);
    
#pragma omp parallel for num_threads(numberofthreads)  
    for(int iy = 0; iy < ny; iy++) {
      _Phi_ty[iy] = 0.;
    }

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
   
    // Opening file for saving
    ofstream getEvol("Evolution.out",ios::out);
  }

//******************************************************************
  /*!
   * \brief Destructor
   * \param 
   *
   */
  ~Variables_KH()
  {
    
    free_dmatrix(_rho,-md,-md);
    free_dmatrix(_rho_eq,-md,-md);
    free_dmatrix(_phi,-md-2,-md-2);
    free_dmatrix(_Ux,-md,-md);
    free_dmatrix(_Uy,-md,-md);
    free_dmatrix(_dxUx,-md,-md);
    free_dmatrix(_dyUx,-md,-md);
    free_dmatrix(_dxUy,-md,-md);
    free_dmatrix(_dyUy,-md,-md);
    free_dvector(_Phi_ty,0);
   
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

  void initialise() 
  {       
    double x,y;
    // for periodic boundary conditions in a square  
    double Lx = X[nx-1]-X[0];
    double kx = 2*_pi/Lx;
    // compute the equlibrium 
#pragma omp parallel for private (x,y) num_threads(numberofthreads) 
   for (int ix = -md; ix < nx+md; ix++) {  	      	
      x = X[ix];
      for (int iy = 0; iy < ny; iy++)  {  	
	y = Y[iy];
	_rho_eq[ix][iy] = sin(y);
      }}  

    _Efield->poisson_2D(_rho_eq,_phi_eq);

    // compute the initial datum with the perturbation
#pragma omp parallel for private (x,y) num_threads(numberofthreads)    
    for (int ix = -md; ix < nx+md; ix++) {  	      	
      x = X[ix];
      for (int iy = 0; iy < ny; iy++)  {  	
	y = Y[iy];
	_rho[ix][iy] = sin(y) + 0.05*sin(0.5*y)*cos(kx*x);
	//_rho[ix][iy] = sin(y)*(1. + 0.5*sqrt(0.01)*cos(kx*x));
      }}  

  }
  
  //******************************************************************
  /*!
   * \brief Set the boundary condition
   * \param rho density
   */
  
  void bc(double**tab) 
  {
    // periodic in x
    for (int ix = 1; ix <= md; ix++) {   
#pragma omp parallel for num_threads(numberofthreads) 
      for (int iy = 0; iy < ny; iy++) {
	tab[-ix    ][iy ] = tab[nx-1-ix][iy];
	tab[nx-1+ix][iy]  = tab[ix     ][iy];
      }
      for (int iy = 1; iy <= md; iy++) {
	tab[-ix][-iy        ] = tab[nx-1-ix][ny-1-iy]; //0.;
	tab[-ix][ny-1+iy    ] = tab[nx-1-ix][iy     ]; //0.;
	tab[nx-1+ix][-iy    ] = tab[ix     ][ny-1-iy]; //0.;
	tab[nx-1+ix][ny-1+iy] = tab[ix     ][iy     ]; //0.;
      }
    }

    // 0 in y
    for (int iy = 1; iy <= md; iy++) {   
#pragma omp parallel for num_threads(numberofthreads) 
  for (int ix = 0; ix < nx; ix++) {
	tab[ix][-iy ]    = 0.;//tab[ix][ny-1-iy ]; //0.;
	tab[ix][ny-1+iy] = 0.;//tab[ix][iy      ]; //0.;
      }
      for (int ix = 1; ix <= md; ix++) {
	tab[-ix][-iy        ] = 0.;//tab[nx-1-ix][ny-1-iy]; //0.;
	tab[nx-1+ix][-iy    ] = 0.;//tab[ix][ny-1-iy     ]; //0.;
	tab[-ix][-iy        ] = 0.;//tab[nx-1-ix][ny-1-iy]; //0.;
	tab[nx-1+ix][ny-1+iy] = 0.;//tab[ix     ][iy     ]; //0.;
      }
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
    _Efield->poisson_2D(rho,_phi);

   
#pragma omp parallel for num_threads(numberofthreads) 
    for (int iy = -md; iy < ny+md; iy++) {     
      for(int ix = -md; ix < nx+md; ix++ ) {
	
	// second order approximation
	
	_Ux[ix][iy]   = -(_phi[ix][iy+1]-_phi[ix][iy-1])/(2.0*dy);
	_Uy[ix][iy]   = +(_phi[ix+1][iy]-_phi[ix-1][iy])/(2.0*dx);
	
	_dxUx[ix][iy] = -(_phi[ix+1][iy+1]-_phi[ix+1][iy-1]-_phi[ix-1][iy+1]+_phi[ix-1][iy-1])/(4*dx*dy);
	_dyUx[ix][iy] = -(_phi[ix][iy+1]  -2.*_phi[ix][iy]                  +_phi[ix][iy-1]  )/(dy*dy);	
	
	_dyUy[ix][iy] = +(_phi[ix+1][iy+1]-_phi[ix+1][iy-1]-_phi[ix-1][iy+1]+_phi[ix-1][iy-1])/(4*dx*dy);
	_dxUy[ix][iy] = +(_phi[ix+1][iy]  -2.0*_phi[ix][iy]                 +_phi[ix-1][iy]  )/(dx*dx);
	
	/*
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
	*/  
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
    while ( xp >= X[nx-1] ) { xp -= (X[nx-1]-X[0]); }
    while ( xp < X[0] )     { xp += (X[nx-1]-X[0]); }
    
    if ( yp >= Y[ny-1] ) { yp = Y[ny-1]; }
    if ( yp < Y[0] )     { yp = Y[0]; }
    
    int ixp = floor((xp-X[0])/dx);
    int iyp = floor((yp-Y[0])/dy);

    //compute  basis in x direction / on [0,1]
    double x_bis; 
   
    x_bis = (xp-X[ixp])/dx;
    
    //compute  basis in y direction / on [0,1]
    double y_bis;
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
  void compute_Phi(double dt,double tn)
  {
    double tot;
    for (int iy = 0; iy < ny; iy++)  {
      tot = 0.;
      for (int ix = 0; ix < nx; ix++) {  
	if(points[ix][iy] == 1){	 
       	  tot +=   -(_phi[ix][iy+1]-_phi[ix][iy-1])/(2.0*dy); 	
	}}
      _Phi_ty[iy] += tot*dt/nx;
    }
  }

  void diagnostic(double dt, double tn) 
  {
    double tmp1 ;
    char vtkname[12];
    
    cout.precision(12);
    // Compute total mass
    double mass       = 0.0;
    for (int ix = 0; ix < nx-1; ix++) {  	      	      
      for (int iy = 0; iy < ny-1; iy++)  {
	  tmp1 = _rho[ix][iy];  	      		  
	  mass += tmp1;
      }
    }
  
    mass *= dx*dy;

    double Ux,Uy;
    double tpp1, tpp2,tpp3,tpp4;
    
    tpp2 = 0.;
    tpp3 = 0.;
    tpp4 = 0.;
    
    for (int iy = 0; iy < ny; iy++)  {
      tpp1 = 0.;
      for (int ix = 0; ix < nx; ix++) {  
	if(points[ix][iy] == 1){	 
	  Ux   = -(_phi[ix][iy+1]-_phi[ix][iy-1])/(2.0*dy);     	      
	  tpp1 += Ux;
	}}
      
      for (int ix = 0; ix < nx; ix++) {  
	if(points[ix][iy] == 1){
	  Ux   = -(_phi[ix][iy+1]-_phi[ix][iy-1])/(2.0*dy);  
	  Uy   = +(_phi[ix+1][iy]-_phi[ix-1][iy])/(2.0*dx);
	  tpp2 += (Ux - tpp1/nx)* (Ux - tpp1/nx);
	  tpp3 += Uy*Uy;
	  
	}}
      tpp4 += pow(tpp1/nx - _Phi_ty[iy]/(tn+1.E-12),2);
    }
    
    tpp2 *= dx*dy;
    tpp3 *= dx*dy;
    tpp4 *= dy;
    
    tpp2 = sqrt(tpp2);
    tpp3 = sqrt(tpp3);
    tpp4 = sqrt(tpp4);
    
    //compute energy, etc
    double ee      = 0.;
    double rho_max = 0.0;
    double rho_min = 0.0;
    double rho_4   = 0.0;
    double rho_2   = 0.0;
    double E_pol   = 0.0;
   

    for (int ix = 0; ix < nx; ix++) {  	      	      
      for (int iy = 0; iy < ny; iy++)  {
	if(points[ix][iy] == 1){	  
	  
	  Ux   = -(_phi[ix][iy+1]-_phi[ix][iy-1])/(2.0*dy);
	  Uy   = +(_phi[ix+1][iy]-_phi[ix-1][iy])/(2.0*dx);
	  	  
	  ee    += Ux*Ux + Uy*Uy;
	  
	  E_pol += _phi[ix][iy] * _rho[ix][iy];	   	   
	  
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
    E_pol   *= dx*dy;

   
    // Save Evolution
    ofstream getEvol("Evolution.out",ios::app);
    getEvol.precision(12);
    cout.precision(12);
    
    getEvol<<tn<<" "<<mass<<" "<<0.5*E_pol<<" "<<0.5*ee<<" "<<rho_2<<" "<<rho_4<<" "<<rho_max<<" "<<rho_min<<" "<<tpp2<<" "<<tpp3<<" "<<tpp4<<endl;  
    
    cout   <<tn<<" "<<mass<<" "<<0.5*E_pol<<" "<<0.5*ee<<" "<<rho_2<<" "<<rho_4<<" "<<rho_max<<" "<<rho_min<<" "<<tpp2<<" "<<tpp3<<" "<<tpp4<<endl;
  
    // plot density
    sprintf(vtkname ,"rho%04d.vtk",_num);
    Write_VTK_Structured_Grid(X, Y, _rho, nx, ny, vtkname);
    
    sprintf(vtkname ,"phi%04d.vtk",_num);
    Write_VTK_Structured_Grid(X, Y, _phi, nx, ny, vtkname);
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
  void Write_VTK_Structured_Grid(double *x, double *y, 
				 double **A, int ni, int nj, 
				 const char *filename) {
    FILE *out;
    out = fopen(filename,"w");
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
    */
    
    for(int j = 0; j < nj; j++) {
      for(int i = 0; i < ni; i++) {
	if ( points[i][j] == 1 )
	  //fprintf(out,"%f\n",A[i][j]);
	  fprintf(out,"%f %f %f\n",x[i],y[j],A[i][j]);
	else
	  //fprintf(out,"%f\n",-1.E12);
	  fprintf(out,"%f %f %f\n",x[i],y[j],A[i][j]);
      }
      fprintf(out,"\n");
    }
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
  PoissonPeriodicDirichlet_2D* _Efield;
  // Array 
  double **_rho;
  double **_rho_eq;
  double **_phi;
  double **_phi_eq;
  double *_Phi_ty;

  double **_Ux, **_Uy;
 
  double **_dxUx, **_dxUy;
  double **_dyUx, **_dyUy;
  
};

#endif

