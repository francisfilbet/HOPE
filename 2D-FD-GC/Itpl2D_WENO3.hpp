#ifndef ITPL2D_WENO3_HPP_
#define ITPL2D_WENO3_HPP_
 
//******************************************************************
/*!
 * \file Itpl2D_WENO3.hpp
 * \brief Classes for WENO3 interpolation in 1D and 2D
 * \author Violaine Louvet
 * \version 0.1
 * \date 28/01/2014
 */
//******************************************************************

#include "Array.hpp"
#include "Mesh.hpp"

namespace WENO3 {

const double treize_douze = 13./12.;
const double seize_trois  = 16./3.;
const double vgtcinq_douze = 25./12.;
const double treize_trois = 13./3.;
const double dixneuf_trois = 19./3.;
const double treize_six = 13./6.;
const double un_trois = 1./3.;


//******************************************************************
/*! \class Itpl2D_WENO3
 * \brief WENO3 interpolation in 2D
 *  
 */

class Itpl2D_WENO3 {

public:

  //******************************************************************
  /*! Constructor
   */
  Itpl2D_WENO3(Mesh* msh) {

    int id;
    MPI_Comm_rank (MPI_COMM_WORLD,&id);
    if ( id == 0 ) {
      cout << " - Interpolation       : LAGRANGE POLYNOMIAL  2D                                     \n";
      cout << "-------------------------------------------------------------------------------------\n";
    }
    
    nx = msh->nx(); 
    ny = msh->ny();
    
    X = msh->X(); 
    Y = msh->Y();
    
    points = msh->points();
    dx = X[1]-X[0];
    dy = Y[1]-Y[0];
    

  }

  //******************************************************************
  /*! Destructor
   */

  ~Itpl2D_WENO3()
  {}

  //******************************************************************
  /*!
   * \brief Interpolation
   * \param[in] msh 2D Mesh
   * \param[in] Xp points where the interpolation must be computed
   * \param[in] f0 values on the mesh points
   * \param[out] fXp values on the wanted points
   *
   */
  void interpol(double*** Xp, double** f0, double** fXp) {
    
    double  xp, yp, x_bis, y_bis;
    int ixp, iyp;  
    double fxm1, fx0, fx1, fx2;

#pragma omp parallel for private (ixp,iyp,xp,yp,x_bis,y_bis,fxm1,fx0,fx1,fx2) num_threads(numberofthreads)  
    for (int iy = 0; iy < ny; iy++) {     
      for(int ix = 0; ix < nx; ix++ ) {
	if(points[ix][iy] == 1) {
	  xp = Xp[ix][iy][0];
	  yp = Xp[ix][iy][1];
	  //locate foot point / (ixp,iyp) point bottom-left of the cell which contains the foot
	  ixp = floor((xp-X[0])/dx);
	  iyp = floor((yp-Y[0])/dy);
	  
	  //compute  basis in x direction / on [0,1]
	  x_bis = (xp-X[ixp])/dx;
	  //compute  basis in y direction / on [0,1]
	  y_bis = (yp-Y[iyp])/dy;

	  // WENO3 weno interpolation
	  fxm1 = Lweno(y_bis, f0[ixp-1][iyp-1], f0[ixp-1][iyp], 
		       f0[ixp-1][iyp+1], f0[ixp-1][iyp+2]);
	  fx0 = Lweno(y_bis, f0[ixp][iyp-1], f0[ixp][iyp], 
		      f0[ixp][iyp+1], f0[ixp][iyp+2]);
	  fx1 = Lweno(y_bis, f0[ixp+1][iyp-1], f0[ixp+1][iyp], 
		      f0[ixp+1][iyp+1], f0[ixp+1][iyp+2]);
	  fx2 = Lweno(y_bis, f0[ixp+2][iyp-1], f0[ixp+2][iyp], 
		      f0[ixp+2][iyp+1], f0[ixp+2][iyp+2]);
	  fXp[ix][iy] = Lweno(x_bis, fxm1, fx0, fx1, fx2);
	}
      }
    }
  }

private : 
  
  //******************************************************************
  /*!
   * \brief Weno interpolation with WENO3 basis
   * \param[in] x points to compute
   * \param[in] f0,f1,f2,f3 values on the mesh points
   * \return interpolated value of the function in x
   *
   */
  double Lweno(double x, double f0, double f1, 
	       double f2, double f3) {
    
    double P2l, P2r;
    double betal, betar;
    double alphal, alphar;
    double wl, wr;
    double epsilon = 1.0e-6;
    
    P2l = 0.5*x*(x-1)*f0 - (x-1)*(x+1)*f1 + 0.5*x*(x+1)*f2;
    
    betal = treize_douze*f0*f0 + seize_trois*f1*f1 + vgtcinq_douze*f2*f2
      - treize_trois*f0*f1 + treize_six*f0*f2 - dixneuf_trois*f1*f2;
    
    P2r = 0.5*(x-2)*(x-1)*f1 - (x-2)*(x)*f2 + 0.5*(x-1)*(x)*f3;
    
    betar = treize_douze*f3*f3 + seize_trois*f2*f2 + vgtcinq_douze*f1*f1
      - treize_trois*f2*f3 + treize_six*f1*f3 - dixneuf_trois*f1*f2;
    
    alphal = (-x+2.0) * un_trois / ((epsilon+betal)*(epsilon+betal));
    alphar = (x+1.0)  * un_trois / ((epsilon+betar)*(epsilon+betar));
    
    wl = alphal/(alphal+alphar);
    wr = 1-wl;
    
    return P2l*wl + P2r*wr;
  }

  int nx;
  int ny;
  
  double* X;
  double* Y;
  
  int** points;
  double dx;
  double dy;

};

}

#endif
