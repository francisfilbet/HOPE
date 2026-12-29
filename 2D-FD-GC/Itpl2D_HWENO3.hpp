#ifndef ITPL2D_HWENO3_HPP_
#define ITPL2D_HWENO3_HPP_
 
//******************************************************************
/*!
 * \file Itpl2D_HWENO3.hpp
 * \brief Classes for HWENO3 interpolation in 1D and 2D
 * \author Violaine Louvet
 * \version 0.1
 * \date 28/01/2014
 */
//******************************************************************

#include "Array.hpp"
#include "Mesh.hpp"

namespace HWENO3 {

const double huit_douze = 8./12.;
const double un_douze = 1./12.;
const double dixhuit_douze = 18./12.;
const double treize_trois = 13./3.;



//******************************************************************
/*! \class Itpl2D_HWENO3
 * \brief HWENO3 interpolation in 2D
 *  
 */

class Itpl2D_HWENO3 {

public:

  //******************************************************************
  /*! Constructor
   */
  Itpl2D_HWENO3(Mesh* msh) {
    
    int id;
    MPI_Comm_rank (MPI_COMM_WORLD,&id);
    if ( id == 0 ) {
      cout << " - Interpolation       : HERMITE 3 POLYNOMIAL  2D                                    \n";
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
  ~Itpl2D_HWENO3()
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
  void interpol(double*** Xp, double** f0, double** fXp) 
  {
    
    double xp, yp, x_bis, y_bis;
    int ixp, iyp;  
    double fxm2, fxm1, fx0, fx1, fx2, fx3;

#pragma omp parallel for private (ixp,iyp,xp,yp,x_bis,y_bis,fxm2,fxm1,fx0,fx1,fx2,fx3) num_threads(numberofthreads)  
   for (int iy = 0; iy < ny; iy++) {     
      for(int ix = 0; ix < nx; ix++ ) {
	if(points[ix][iy] == 1) {

	  xp = Xp[ix][iy][0];
	  yp = Xp[ix][iy][1];

	  // locate foot point / (ixp,iyp) point bottom-left of the cell which contains the foot
	  ixp = floor((xp-X[0])/dx);
	  iyp = floor((yp-Y[0])/dy);
	  if ( (iyp+3 > ny+md)||(iyp-2 < -md) ) { cout<<"iyp = "<<iyp<<"\n"; }
	  if ( (ixp+3 > nx+md)||(ixp-2 < -md) ) { cout<<"ixp = "<<ixp<<"\n"; }


	  // compute  basis in x direction / on [0,1]
	  x_bis = (xp-X[ixp])/dx;
	  // compute  basis in y direction / on [0,1]
	  y_bis = (yp-Y[iyp])/dy;

	  // HWENO3 weno interpolation
	  fxm2 = Hweno(y_bis,f0[ixp-2][iyp-2],f0[ixp-2][iyp-1],f0[ixp-2][iyp],f0[ixp-2][iyp+1],f0[ixp-2][iyp+2],f0[ixp-2][iyp+3]);
	  fxm1 = Hweno(y_bis,f0[ixp-1][iyp-2],f0[ixp-1][iyp-1],f0[ixp-1][iyp],f0[ixp-1][iyp+1],f0[ixp-1][iyp+2],f0[ixp-1][iyp+3]);
	  fx0  = Hweno(y_bis,f0[ixp  ][iyp-2],f0[ixp  ][iyp-1],f0[ixp  ][iyp],f0[ixp  ][iyp+1],f0[ixp  ][iyp+2],f0[ixp  ][iyp+3]);
	  fx1  = Hweno(y_bis,f0[ixp+1][iyp-2],f0[ixp+1][iyp-1],f0[ixp+1][iyp],f0[ixp+1][iyp+1],f0[ixp+1][iyp+2],f0[ixp+1][iyp+3]);
	  fx2  = Hweno(y_bis,f0[ixp+2][iyp-2],f0[ixp+2][iyp-1],f0[ixp+2][iyp],f0[ixp+2][iyp+1],f0[ixp+2][iyp+2],f0[ixp+2][iyp+3]);
	  fx3  = Hweno(y_bis,f0[ixp+3][iyp-2],f0[ixp+3][iyp-1],f0[ixp+3][iyp],f0[ixp+3][iyp+1],f0[ixp+3][iyp+2],f0[ixp+3][iyp+3]);
	  fXp[ix][iy] = Hweno(x_bis, fxm2, fxm1, fx0, fx1, fx2, fx3);
	}
      }
    }
    
}

  private : 

  //******************************************************************
  /*!
   * \brief Weno interpolation with HWENO3 basis
   * \param[in] x points to compute
   * \param[in] f0,f1,f2,f3 values on the mesh points
   * \return interpolated value of the function in x
   *
   */
  double Hweno(double x, double fm2, double fm1,double f0, double f1, double f2, double f3) 
  {
   
    double P2l, P2r;
    double betal, betar;
    double alphal, alphar;
    double wl, wr;
    double dxfl0,  dxfr0, dxxf0, dxxf1;
    double epsilon = 1.0e-6;
    
    dxfl0 = huit_douze*(f1 - fm1) - un_douze*(f2 - fm2);
    dxfr0 = huit_douze*(f2 - f0) - un_douze*(f3 - fm1);
    
    dxxf0 = (f1-f0) - dxfl0 ;
    dxxf1 = dxfr0 - (f1-f0);
    
    P2l = f0 + (f1-f0)*x + dxxf0*x*(x-1);
    
    P2r = f0 + (f1-f0)*x + dxxf1*x*(x-1);
    
    betal = treize_trois*dxxf0*dxxf0 + (f1 - f0)*(f1 - f0);
    betar = treize_trois*dxxf1*dxxf1 + (f1 - f0)*(f1 - f0);
    
    alphal = (1.0 - x) / ((epsilon + betal)*(epsilon + betal));
    alphar = x / ((epsilon + betar)*(epsilon + betar));
    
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
