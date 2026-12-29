#ifndef FD_2D_HPP_
#define FD_2D_HPP_
 
//******************************************************************
/*!
 * \file FD_2D.hpp
 * \brief Class for advection solver with DF in 2D
 * \author Francis FILBET
 * \version 0.1
 * \date 27/01/2012
 */
//******************************************************************

#include "Array.hpp"
#include "Mesh.hpp"
#include "FD_1D.hpp"

/*! \class FD_2D
 * \brief Finite Differences advection solver
 *  
 */

class FD_2D {

public:
  
  //******************************************************************
  /*!
   * \brief Constructor
   * \param msh link on the mesh
   *
   */
  FD_2D(Mesh* msh) 
  : _msh(msh), _fdx(), _fdy() 
  {
    nx = _msh->nx(); 
    ny = _msh->ny();
    
    // Internal arrays
    
    tmp1 = dmatrix(0,ny-1,-md,nx-1+md);
    tmp2 = dmatrix(0,ny-1,-md,nx-1+md);
    tmp3 = dmatrix(0,nx-1,-md,ny-1+md);
  }
  
  //******************************************************************
  /*!
   * \brief Destructor
   * \param msh link on the mesh
   *
   */
  ~FD_2D()
  {
    free_dmatrix(tmp1,0,-md);
    free_dmatrix(tmp2,0,-md);
    free_dmatrix(tmp3,0,-md);
  }

  //******************************************************************
  /*!
   * \brief Compute the FD using high order method
   * \param[inout] rho charge density
   * \param phi potential
   *
   * we compute the FD for the transport equation in the following form
   * \f$ \frac{\partial}{\partial x}(Uf) \f$
   * with \f$U = - \nabla \phi \f$
   *
   */
  void compute_transport(double**rho, double**Ux, double **Uy, double** psix,double** psiy) 
  {  
    // 1D contributions
#pragma omp parallel for num_threads(numberofthreads)  
    for (int iy = 0; iy < ny; iy++) {
      for (int ix = -md; ix < nx+md; ix++) { 
	tmp1[iy][ix] = Ux[ix][iy];
 	tmp2[iy][ix] = Ux[ix][iy]*rho[ix][iy];
      }
      
      _fdx.advection_1d_fifth_order(nx,tmp1[iy],tmp2[iy],psix[iy]);
    }

#pragma omp parallel for num_threads(numberofthreads)  
    for (int ix = 0; ix < nx; ix++) {   
      for (int iy = -md; iy < ny+md; iy++) {
     	tmp3[ix][iy] = Uy[ix][iy]*rho[ix][iy];
      }
      
      _fdy.advection_1d_fifth_order(ny,Uy[ix],tmp3[ix],psiy[ix]);
    }   	              
    
    return;  
  }
  
  //******************************************************************
  /*!
   * \brief Compute the FD using first order method
   * \param[inout] rho charge density
   * \param phi potential
   *
   * we compute the FD for the transport equation in the following form
   * \f$ \frac{\partial}{\partial x}(Uf) \f$
   * with \f$U = - \nabla \phi \f$
   *
   */
  void compute_transport_first_order(double**rho, double**Ux, double **Uy, double** psix,double** psiy) 
  {  
    
    // 1D contributions
#pragma omp parallel for num_threads(numberofthreads)    
    for (int iy = 0; iy < ny; iy++) {
      for (int ix = -md; ix < nx+md; ix++) { 
	tmp1[iy][ix] = Ux[ix][iy];
 	tmp2[iy][ix] = Ux[ix][iy]*rho[ix][iy];
      }
      
      _fdx.advection_1d_first_order(nx,tmp1[iy],tmp2[iy],psix[iy]);
    }

#pragma omp parallel for num_threads(numberofthreads)  
    for (int ix = 0; ix < nx; ix++) {   
      for (int iy = -md; iy < ny+md; iy++) {
     	tmp3[ix][iy] = Uy[ix][iy]*rho[ix][iy];
      }
      
      _fdy.advection_1d_first_order(ny,Uy[ix],tmp3[ix],psiy[ix]);
    }   	              
    
    return;  
  }
  
private:

  //******************************************************************
  Mesh* _msh;
  FD_1D _fdx; // 1d finite difference object in x
  FD_1D _fdy; // 1d finite difference object in y

  double **tmp1,**tmp2;
  double **tmp3;
  int nx,ny;

};

#endif
