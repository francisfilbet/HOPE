#ifndef SL_PEC2_HPP_
#define SL_PEC2_HPP_
 
//******************************************************************
/*!
 * \file SL_PEC2.hpp
 * \brief Class for semi-Lagrangien solver for transport equation 
 * \author Francis FILBET, Violaine Louvet
 * \version 0.1
 * \date 2-/02/2013
 */
//******************************************************************

#include "Mesh.hpp"

/*! \class SL_PEC2
 * \brief Semi Lagrangien process with backward
 *  characteristic for Transport equation using Runge-Kutta 2 scheme 
 *  
 */

template<typename Interpolation, typename  Variable> class SL_PEC2 {

public:

  //******************************************************************
  /*!
   * \brief Constructor
   * \param msh link on the mesh
   *
   */
  SL_PEC2(Mesh* msh, Variable* Vari,double **rho) 
    : _msh(msh),  _var(Vari), _itpl(msh) {
    
    nx = _msh->nx(); 
    ny = _msh->ny();
    
    X = _msh->X(); 
    Y = _msh->Y();    

    points = _msh->points();       
    
    _Xp      = dmatrix3D(0, nx-1, 0, ny-1, 0 ,1);
    
    _rho_new  = dmatrix(-md,nx-1+md,-md,ny-1+md);
        
    int id;
    MPI_Comm_rank (MPI_COMM_WORLD,&id);
    if ( id == 0 ) {
      cout << " - Numerical method    : SEMI LAGRANGIAN SCHEME                                      \n";
      cout << "-------------------------------------------------------------------------------------\n";
      cout << " - Time discretization : PEC2 SCHEME                                                 \n";
      cout << "-------------------------------------------------------------------------------------\n";
      cout << "\n";
    }
    
#pragma omp parallel for num_threads(numberofthreads)  
    for (int iy = 0; iy < ny; iy++) {     
      for(int ix = 0; ix < nx; ix++ ) {
	_Xp[ix][iy][0] = 0.;
	_Xp[ix][iy][1] = 0.;	
	_rho_new[ix][iy]  = rho[ix][iy]; 
      }
    }

  }

  //******************************************************************
  /*!
   * \brief Resolution of the Semi-Lagragian process
   * \param dt time step
   * \param[inout] rho charge density
   */
  void solve(double &dt,double**rho) {  
   
  
    // 1) Search the characteristic foot - Prediction stage
    
    double val = 1.;
    compute_characteristic(dt*0.5,rho,_Xp,val);    

    // 2) Interpole the function on the foot of the characteristic
    // on \f$\rho^* \f$
    _itpl.interpol(_Xp, rho, _rho_new);

    // 3) Search the characteristic foot - Correction stage
    val = 2.;
    compute_characteristic(dt*0.5,_rho_new,_Xp,val);    
    
    // 4) Interpole the function on the foot of the characteristic
    // on \f$\rho^n \f$
    _itpl.interpol(_Xp, rho, _rho_new);

    // 5) Update 

#pragma omp parallel for num_threads(numberofthreads)  
    for (int iy = 0; iy < ny; iy++) {     
      for(int ix = 0; ix < nx; ix++ ) {
	rho[ix][iy]   = _rho_new[ix][iy];    // update rho at time tn+dt
      }}
    
  }

private:
  
  //******************************************************************
  /*!
   * \brief search characteristic foot - predictor stage
   * \param[in] dt time step
   * \param[in] rho density at time tn
   * \param[out] Xp foot of the characteristic for each mesh point
   */
  
  void compute_characteristic(double dt,double **rho,double*** Xp, double val) {
    
    // mesh point X     = time tn+dt
    // set of points Xp = time tn-dt
  
    _var->computeU_x(rho);
    
    double d1x, d1y;
    double dij0, dij1;

    double **my_Ux   = _var->Ux();
    double **my_Uy   = _var->Uy();
   
    double **my_dxUx = _var->dxUx();
    double **my_dyUx = _var->dyUx();
    double **my_dxUy = _var->dxUy();
    double **my_dyUy = _var->dyUy();
    
    
#pragma omp parallel  for private(d1x, d1y, dij0, dij1)   num_threads(numberofthreads)     
    for(int ix = 0; ix < nx; ix++ ) {
      for (int iy = 0; iy < ny; iy++) {     
	
	if ( points[ix][iy] == 1 ) {
	  d1x = dt *  my_Ux[ix][iy]; 
	  d1y = dt *  my_Uy[ix][iy];

	  dij0 = d1x - dt * ( d1x*my_dxUx[ix][iy] + d1y*my_dyUx[ix][iy] ); 
	  dij1 = d1y - dt * ( d1y*my_dyUy[ix][iy] + d1x*my_dxUy[ix][iy] );
	  
	  Xp[ix][iy][0] = X[ix] - val*dij0;
	  Xp[ix][iy][1] = Y[iy] - val*dij1;
	}
      }
    }
    return; 
  }
  
  //******************************************************************
  Mesh* _msh;           // Pointer on mesh

  int nx;
  int ny;

  double* X;
  double* Y;
  int** points;

  Variable* _var;       // Object of the Variable defining the problem to solve 
  
  Interpolation _itpl;  // Method for interpolation
    
  double ***_Xp;        // Foot of the characteristic
 
  // Internal arrays

  double** _rho_new;

};

#endif

