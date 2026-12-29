#ifndef RK4_Trnsprt2D_HPP_
#define RK4_Trnsprt2D_HPP_
 
//******************************************************************
/*!
 * \file RK4_Trnsprt2D.hpp
 * \brief Runge Kutta 4 solver for Transport Equation coupled with Poisson 
 * \author Francis FILBET
 * \version 0.1
 * \date 27/01/2012
 */
//******************************************************************

#include "Array.hpp"
#include "Mesh.hpp"

/*! \class RK4_Trnsprt2D
 * \brief Runge Kutta 4 solver for Transport Equation 
 * the argument template is the method for solving transport equation
 *  
 */

template<typename Discretisation, typename  Variable> class RK4_Trnsprt2D {

public:
  
  //******************************************************************
  /*!
   * \brief Constructor
   * \param msh link on the mesh
   *
   */
  RK4_Trnsprt2D(Mesh* msh) 
    : _msh(msh), _SpaceScheme(msh) {

    int id;
    MPI_Comm_rank (MPI_COMM_WORLD,&id);
    if ( id == 0 ) {
      cout << " - Numerical method    : FINITE DIFFERENCE SCHEME                                    \n";
      cout << "-------------------------------------------------------------------------------------\n";
      cout << " - Time discretization : RK4_Trnsprt2D SCHEME                                        \n";
      cout << "-------------------------------------------------------------------------------------\n";
      cout << "\n";
    }
    
    nx = msh->nx();
    ny = msh->ny();
    X = _msh->X(); 
    Y = _msh->Y();
    
    dx = X[1]-X[0];
    dy = Y[1]-Y[0];    

    points = _msh->points();
    
    psix = dmatrix(0, ny, -1, nx);
    psiy = dmatrix(0, nx, -1, ny);

    rho1 = dmatrix(-md, nx-1+md, -md, ny-1+md);

    // for flux limiter  
    psiO1x = dmatrix(0, ny, -1, nx);
    psiO1y = dmatrix(0, nx, -1, ny);
   
    psiTotx = dmatrix(0, ny, -1, nx);
    psiToty = dmatrix(0, nx, -1, ny);   

    gamma_min = dmatrix(0, nx, 0, ny); 
    gamma_max = dmatrix(0, nx, 0, ny);
    amax      = dmatrix3D(0, nx, 0, ny, 1,4);
    amin      = dmatrix3D(0, nx, 0, ny, 1,4);
    axy       = dmatrix3D(0, nx, 0, ny, 1,4);
    thetax    = dmatrix(0, ny, 0, nx); 
    thetay    = dmatrix(0, nx, 0, ny);
    ff        = dvector(1,4);
    isign     = ivector(1,4);
  }

  ~RK4_Trnsprt2D()
  {
    free_dmatrix(psix,0,-1);
    free_dmatrix(psiy,0,-1);
    free_dmatrix(rho1,-md,-md);

    free_dmatrix(psiO1x,0,-1);
    free_dmatrix(psiO1y,0,-1);
    free_dmatrix(psiTotx,0,-1);
    free_dmatrix(psiToty,0,-1);
    free_dmatrix(thetax,0,0);
    free_dmatrix(thetay,0,0);
    free_dmatrix(gamma_max,0,0);
    free_dmatrix(gamma_min,0,0);
    free_dmatrix3D(amax,0,nx,0,ny,1);
    free_dmatrix3D(amin,0,nx,0,ny,1);
    free_dmatrix3D(axy,0,nx,0,ny,1);
   
  } 

  //******************************************************************
  /*!
   * \brief Solve the Transport equations where the velocity depends on Poisson
   * \param dt time step
   * \param[in] Variable to get rho, U, phi
   *
   */

  void solve(double &dt, Variable* Var, double **rho) 
  { 
    
    //------Limitation procedure-------------------------------
    //double RHOmax = -1.E12;
    //double RHOmin = +1.E12;
    //---------------------------------------------------------


    Var->computeU_x(rho);

    //------Limitation procedure-------------------------------
    //_SpaceScheme.compute_transport_first_order(rho,Var->Ux(),Var->Uy(),psiO1x,psiO1y);
    //---------------------------------------------------------

    //---------------------------------------------------------
    // First step of RK4_Trnsprt2D 
    //---------------------------------------------------------   

    _SpaceScheme.compute_transport(rho,Var->Ux(),Var->Uy(),psix,psiy);

#pragma omp parallel for num_threads(numberofthreads)
    for(int iy = 0; iy < ny; iy++) {	
      psiTotx[iy][-1] = psix[iy][-1]; 
    }

#pragma omp parallel for num_threads(numberofthreads)
    for(int ix = 0; ix < nx; ix++) {
      psiToty[ix][-1] = psiy[ix][-1];
      for(int iy = 0; iy < ny; iy++) {		 		
	psiTotx[iy][ix] = psix[iy][ix];
	psiToty[ix][iy] = psiy[ix][iy];
	
	if(points[ix][iy] == 1)	{ 
	  //------Limitation procedure-------------------------------
	  //RHOmax = max(RHOmax,rho[ix][iy]);
	  //RHOmin = min(RHOmin,rho[ix][iy]);
	  //---------------------------------------------------------
	  
	  rho1[ix][iy] = rho[ix][iy] - 0.5*dt*( ( psiy[ix][iy] - psiy[ix][iy-1] )/dy +
						( psix[iy][ix] - psix[iy][ix-1] )/dx );
	}
      }}

    Var->bc(rho1);
    
    Var->computeU_x(rho1);
    
    //---------------------------------------------------------
    // Second step of RK4_Trnsprt2D 
    //---------------------------------------------------------   
    
    _SpaceScheme.compute_transport(rho1,Var->Ux(),Var->Uy(),psix,psiy);
    
#pragma omp parallel for num_threads(numberofthreads)
    for(int iy = 0; iy < ny; iy++) {	
      psiTotx[iy][-1] += 2*psix[iy][-1]; 
    }
#pragma omp parallel for num_threads(numberofthreads)
    for(int ix = 0; ix < nx; ix++) {
      psiToty[ix][-1] += 2*psiy[ix][-1];
      for(int iy = 0; iy < ny; iy++) {	
	
	  psiTotx[iy][ix] += 2*psix[iy][ix];
	  psiToty[ix][iy] += 2*psiy[ix][iy];
	  
	  if(points[ix][iy] == 1)	 {	
	    rho1[ix][iy] = rho[ix][iy] - 0.5*dt*( ( psiy[ix][iy] - psiy[ix][iy-1] )/dy +
						  ( psix[iy][ix] - psix[iy][ix-1] )/dx );
	  }
      }}
    
    Var->bc(rho1);
    
    Var->computeU_x(rho1);
    
    //---------------------------------------------------------
    // Third step of RK4_Trnsprt2D 
    //---------------------------------------------------------   
    
    _SpaceScheme.compute_transport(rho1,Var->Ux(),Var->Uy(),psix,psiy);

#pragma omp parallel for num_threads(numberofthreads)
    for(int iy = 0; iy < ny; iy++) {	
      psiTotx[iy][-1] += 2*psix[iy][-1]; 
    }
#pragma omp parallel for num_threads(numberofthreads)
    for(int ix = 0; ix < nx; ix++) {
      psiToty[ix][-1] += 2*psiy[ix][-1];
      for(int iy = 0; iy < ny; iy++) {		 		
	
	psiTotx[iy][ix] += 2*psix[iy][ix];
	psiToty[ix][iy] += 2*psiy[ix][iy];	
	
	if(points[ix][iy] == 1)	{ 
	  rho1[ix][iy] = rho[ix][iy] - dt*( ( psiy[ix][iy] - psiy[ix][iy-1] )/dy +
					    ( psix[iy][ix] - psix[iy][ix-1] )/dx );
	}
      }}
    
    Var->bc(rho1);
    
    Var->computeU_x(rho1);
    
    //---------------------------------------------------------
    // Fourth step of RK4_Trnsprt2D 
    //---------------------------------------------------------   
    
    _SpaceScheme.compute_transport(rho1,Var->Ux(),Var->Uy(),psix,psiy);
    
#pragma omp parallel for num_threads(numberofthreads)
    for(int iy = 0; iy < ny; iy++) {	
      psiTotx[iy][-1] += psix[iy][-1];
      psiTotx[iy][-1] /= 6.; 
    }
#pragma omp parallel for num_threads(numberofthreads)
    for(int ix = 0; ix < nx; ix++) {
      psiToty[ix][-1] += psiy[ix][-1];
      psiToty[ix][-1] /= 6.;
      
      for(int iy = 0; iy < ny; iy++) {		 		
	psiTotx[iy][ix] += psix[iy][ix];
	psiTotx[iy][ix] /= 6.;
	psiToty[ix][iy] += psiy[ix][iy];
	psiToty[ix][iy] /= 6.;
      }}
    
    /*
    //------Limitation procedure-------------------------------
    
    double ffsum;

#pragma omp parallel for num_threads(numberofthreads)
    for(int ix = 0; ix < nx; ix++) {
      for(int iy = 0; iy < ny; iy++) {		 		
	if(points[ix][iy] == 1)	{ 
	  gamma_max[ix][iy] = RHOmax -  (rho[ix][iy] - dt*( ( psiO1y[ix][iy] - psiO1y[ix][iy-1] )/dy +
							    ( psiO1x[iy][ix] - psiO1x[iy][ix-1] )/dx ) ); 
	  gamma_min[ix][iy] = RHOmin -  (rho[ix][iy] - dt*( ( psiO1y[ix][iy] - psiO1y[ix][iy-1] )/dy +
							    ( psiO1x[iy][ix] - psiO1x[iy][ix-1] )/dx ) ); 	  
	}}}
    
#pragma omp parallel for private(ff,isign,ffsum) num_threads(numberofthreads)
    for(int ix = 0; ix < nx; ix++) {
      for(int iy = 0; iy < ny; iy++) {		 		
	for (int k =1; k <= 4;k++) {	 
	  amin[ix][iy][k] = 1.;
	  amax[ix][iy][k] = 1.;
	}
	  
	ff[1] = +dt*(psiTotx[iy][ix-1] - psiO1x[iy][ix-1])/dx;
	ff[2] = -dt*(psiTotx[iy][ix]   - psiO1x[iy][ix])  /dx;
	ff[3] = +dt*(psiToty[ix][iy-1] - psiO1y[ix][iy-1])/dy;
	ff[4] = -dt*(psiToty[ix][iy]   - psiO1y[ix][iy])  /dy;
	
	for (int k = 1; k <= 4;k++) {	 
	  isign[k] = 0;
	  if (ff[k] > 0 ) isign[k] = 1;
	}
	  
	ffsum = isign[1]*ff[1];
	for (int k = 2; k <= 4;k++) {	 
	  ffsum += isign[k]*ff[k];
	}

	for (int k = 1; k <= 4; k++) {
	  if (isign[k] == 1 )
	    amax[ix][iy][k] = min(gamma_max[ix][iy]/(ffsum+1.E-12),1.);
	}
	  
	for (int k = 1; k <= 4;k++) {	 
	    isign[k] = 0;
	    if (ff[k] < 0 ) isign[k] = 1;
	  }
	  
	  ffsum = isign[1]*ff[1];
	  for (int k = 2; k <= 4;k++) {	 
	    ffsum += isign[k]*ff[k];
	  }

	  for (int k = 1; k <= 4; k++) {
	    if (isign[k] == 1 )
	      amin[ix][iy][k] = min(gamma_min[ix][iy]/(ffsum-1.E-12),1.);
	    
	    axy[ix][iy][k] = min(amax[ix][iy][k],amin[ix][iy][k]);
	  }
	  
      }}

#pragma omp parallel for num_threads(numberofthreads)
    for(int iy = 0; iy < ny; iy++) {	
      for(int ix = 0; ix < nx-1; ix++) {
      	thetax[iy][ix]  = min(axy[ix+1][iy][1],axy[ix][iy][2]);
	psiTotx[iy][ix] = thetax[iy][ix]*(psiTotx[iy][ix]-psiO1x[iy][ix]) + psiO1x[iy][ix];
      }}

#pragma omp parallel for num_threads(numberofthreads)
    for(int ix = 0; ix < nx; ix++) {
      for(int iy = 0; iy < ny-1; iy++) {		 		
	thetay[ix][iy]  = min(axy[ix][iy+1][3],axy[ix][iy][4]);
	psiToty[ix][iy] = thetay[ix][iy]*(psiToty[ix][iy]-psiO1y[ix][iy]) + psiO1y[ix][iy];
      }}

      //---------------------------------------------------------    

    */

#pragma omp parallel for num_threads(numberofthreads)
    for(int ix = 0; ix < nx; ix++) {
      for(int iy = 0; iy < ny; iy++) {		 		
	if(points[ix][iy] == 1)	{ 
	  rho[ix][iy] = rho[ix][iy] - dt*( ( psiToty[ix][iy] - psiToty[ix][iy-1] )/dy +
					   ( psiTotx[iy][ix] - psiTotx[iy][ix-1] )/dx ); 
	}}}
    
  }
  
private:
  
  //******************************************************************

  Mesh* _msh;
  
  Discretisation _SpaceScheme;
  
  // Internal array
  int nx,ny;
  double* X;
  double* Y;
  double dx,dy;
  int **points;

  double **psix,**psiy;
  double **rho1;

  // for flux limiter
  double **psiO1x,**psiO1y;

  double **psiTotx,**psiToty;

  double **gamma_min;
  double **gamma_max;
  double ***amax;
  double ***amin;
  double ***axy;
  double **thetax;
  double **thetay;
  double *ff;
  int *isign;
 

};

#endif
