#ifndef ITPL2D_HWENO5_HPP_
#define ITPL2D_HWENO5_HPP_
 
//******************************************************************
/*!
 * \file Itpl2D_HWENO5.hpp
 * \brief Classes for HWENO5 interpolation in 1D and 2D
 * \author Violaine Louvet
 * \version 0.1
 * \date 28/01/2014
 */
//******************************************************************

#include "Array.hpp"
#include "Mesh.hpp"

namespace HWENO5 {

//******************************************************************
/*! \class Itpl2D_HWENO5
 * \brief HWENO5 interpolation in 2D
 *  
 */

class Itpl2D_HWENO5 {

public:

  //******************************************************************
  /*! Constructor
   */
  Itpl2D_HWENO5(Mesh* msh) {
    
    int id;
    MPI_Comm_rank (MPI_COMM_WORLD,&id);
    if ( id == 0 ) {
      cout << " - Interpolation       : HERMITE 5 POLYNOMIAL  2D                                    \n";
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
  ~Itpl2D_HWENO5()
  {}

  //******************************************************************
  /*!
   * \brief Interpolation 2D
   * \param[in] msh 2D Mesh
   * \param[in] Xp points where the interpolation must be computed
   * \param[in] f0 values on the mesh points
   * \param[out] fXp values on the wanted points
   *
   */
  void interpol(double*** Xp, double** f0, double** fXp) {
    
     double xp, yp, x_bis, y_bis;
    int ixp, iyp;  
    double fxm4, fxm3, fxm2, fxm1, fx0, fx1, fx2, fx3, fx4, fx5;

#pragma omp parallel for private (ixp,iyp,xp,yp,x_bis,y_bis,fxm4,fxm3,fxm2,fxm1,fx0,fx1,fx2,fx3,fx4,fx5) num_threads(numberofthreads)  
    for (int iy = 0; iy < ny; iy++) {     
      for(int ix = 0; ix < nx; ix++ ) {
	if(points[ix][iy] == 1) {
	  xp = Xp[ix][iy][0];
	  yp = Xp[ix][iy][1];
	  // locate foot point / (ixp,iyp) point bottom-left of the cell which contains the foot
	  ixp = floor((xp-X[0])/dx);
	  iyp = floor((yp-Y[0])/dy);
	  	  
	  // compute  basis in x direction / on [0,1]
	  x_bis = (xp-X[ixp])/dx;
	  // compute  basis in y direction / on [0,1]
	  y_bis = (yp-Y[iyp])/dy;

	  // HWENO5 weno interpolation

	  fxm4 = Hweno(y_bis, f0[ixp-4][iyp-4],f0[ixp-4][iyp-3], f0[ixp-4][iyp-2], 
		       f0[ixp-4][iyp-1], f0[ixp-4][iyp],   f0[ixp-4][iyp+1], 
		       f0[ixp-4][iyp+2], f0[ixp-4][iyp+3], f0[ixp-4][iyp+4], f0[ixp-4][iyp+5]);
	  
	  fxm3 = Hweno(y_bis, f0[ixp-3][iyp-4],f0[ixp-3][iyp-3], f0[ixp-3][iyp-2], 
		       f0[ixp-3][iyp-1], f0[ixp-3][iyp],   f0[ixp-3][iyp+1], 
		       f0[ixp-3][iyp+2], f0[ixp-3][iyp+3], f0[ixp-3][iyp+4], f0[ixp-3][iyp+5]);
	  
	  fxm2 = Hweno(y_bis, f0[ixp-2][iyp-4],f0[ixp-2][iyp-3], f0[ixp-2][iyp-2], f0[ixp-2][iyp-1], 
		       f0[ixp-2][iyp],   f0[ixp-2][iyp+1], f0[ixp-2][iyp+2], 
		       f0[ixp-2][iyp+3], f0[ixp-2][iyp+4], f0[ixp-2][iyp+5]);
	  
	  fxm1 = Hweno(y_bis, f0[ixp-1][iyp-4],f0[ixp-1][iyp-3], f0[ixp-1][iyp-2], f0[ixp-1][iyp-1], 
		       f0[ixp-1][iyp],   f0[ixp-1][iyp+1],   f0[ixp-1][iyp+2], 
		       f0[ixp-1][iyp+3], f0[ixp-1][iyp+4], f0[ixp-1][iyp+5]);
	  
	  fx0  = Hweno(y_bis, f0[ixp  ][iyp-4],f0[ixp  ][iyp-3], f0[ixp  ][iyp-2], f0[ixp  ][iyp-1], 
		       f0[ixp  ][iyp],   f0[ixp  ][iyp+1],   f0[ixp  ][iyp+2], 
		       f0[ixp  ][iyp+3], f0[ixp  ][iyp+4], f0[ixp  ][iyp+5]);
	  
	  fx1  = Hweno(y_bis, f0[ixp+1][iyp-4], f0[ixp+1][iyp-3], f0[ixp+1][iyp-2], f0[ixp+1][iyp-1], 
		       f0[ixp+1][iyp],   f0[ixp+1][iyp+1],   f0[ixp+1][iyp+2], 
		       f0[ixp+1][iyp+3], f0[ixp+1][iyp+4], f0[ixp+1][iyp+5]);
	  
	  fx2  = Hweno(y_bis, f0[ixp+2][iyp-4], f0[ixp+2][iyp-3], f0[ixp+2][iyp-2], f0[ixp+2][iyp-1], 
		       f0[ixp+2][iyp],   f0[ixp+2][iyp+1],   f0[ixp+2][iyp+2], 
		       f0[ixp+2][iyp+3], f0[ixp+2][iyp+4], f0[ixp+2][iyp+5]);
	  
	  fx3  = Hweno(y_bis, f0[ixp+3][iyp-4],f0[ixp+3][iyp-3], f0[ixp+3][iyp-2], f0[ixp+3][iyp-1], 
		       f0[ixp+3][iyp],   f0[ixp+3][iyp+1],   f0[ixp+3][iyp+2], 
		     f0[ixp+3][iyp+3], f0[ixp+3][iyp+4], f0[ixp+3][iyp+5]);
	  
	  fx4  = Hweno(y_bis, f0[ixp+4][iyp-4], f0[ixp+4][iyp-3], f0[ixp+4][iyp-2], f0[ixp+4][iyp-1], 
		       f0[ixp+4][iyp],   f0[ixp+4][iyp+1],   f0[ixp+4][iyp+2], 
		       f0[ixp+4][iyp+3], f0[ixp+4][iyp+4], f0[ixp+4][iyp+5]);
	
	  fx5  = Hweno(y_bis, f0[ixp+5][iyp-4], f0[ixp+5][iyp-3], f0[ixp+5][iyp-2], f0[ixp+5][iyp-1], 
		       f0[ixp+5][iyp],   f0[ixp+5][iyp+1],   f0[ixp+5][iyp+2], 
		       f0[ixp+5][iyp+3], f0[ixp+5][iyp+4], f0[ixp+5][iyp+5]);
	  
	  fXp[ix][iy] = Hweno(x_bis, fxm4, fxm3, fxm2, fxm1, fx0, fx1, fx2, fx3, fx4, fx5);
	}
      }
    }
  }
  
  private : 

  //******************************************************************
  /*!
   * \brief Weno interpolation with HWENO5 basis
   * \param[in] x points to compute
   * \param[in] f0,f1,f2,f3 values on the mesh points
   * \return interpolated value of the function in x
   *
   */
  double Hweno(double x, double fm4, double fm3, double fm2, double fm1,double f0, double f1, double f2, double f3, double f4, double f5) 
  {
    double pl, pc, pr;
    double cl, cc, cr;
    double betal, betac, betar;
    double alphal, alphac, alphar;
    double wl, wc, wr;
    double fm10, f01, f12;
    double dxfm1, dxf2;
    double fm1m10, fm101, f012, f122;
    double fm1m101, fm1012, f0122;
    double epsilon = 1.0e-6;
       
    // compute polynomials
    
    f12 = (f2-f1);
    f01 = (f1-f0);
    fm10 = (f0-fm1);
    dxfm1 = (-fm4 + 9.*fm3 - 45.0*fm2 + 45.0*f0 - 9.*f1 + f2)/60.;
    dxf2  = (-fm1 + 9.*f0  - 45.0*f1  + 45.0*f3 - 9.*f4 + f5)/60.;
    
    
    fm1m10 = (fm10-dxfm1);
    fm101  = (f01-fm10)/2.0;
    f012   = (f12-f01)/2.0;
    f122   = (dxf2-f12);
    
    fm1m101 = (fm101-fm1m10)/2.0;
    fm1012  = (f012-fm101)/3.0;
    f0122   = (f122-f012)/2.0;
    
    // compute polynomials
    
    pl = f0 + f01*x + fm101*x*(x-1) + fm1m101*(x+1)*x*(x-1);    
   
    pc = f0 + f01*x + fm101*x*(x-1) + fm1012*(x+1)*x*(x-1);
    
    pr = f0 + f01*x + f012*x*(x-1)  + f0122*x*(x-1)*(x-2);
    
    
    // compute coefficients
    cl = pow(x-2,2)/9.0;        
    
    cr = pow(x+1,2)/9.0;
    
    cc = 1.0 - cl -cr;
   
    // compute beta
   
    betal = (244.0/5.0)*pow(fm1m101,2) + (13.0/3.0)*pow(fm101,2) + pow(f01 , 2) + 13.0*fm1m101*fm101;
   
    
    betac = (13.0/3.0)*pow(fm101 , 2) + pow(f01 , 2) + 13.0*fm1012*fm101 + (244.0/5.0)*pow(fm1012, 2);
   
   
    betar = pow(f01 , 2) - 13.0*f0122*f012 + (244.0/5.0)*pow(f0122 , 2) + (13.0/3.0)*pow(f012 , 2);
   
    // compute alpha
    alphal = cl / pow(betal+epsilon , 2);
    alphac = cc / pow(betac+epsilon , 2);
    alphar = cr / pow(betar+epsilon , 2);
   
    // compute weights
    wl = alphal /(alphal+alphac+alphar);
    wc = alphac /(alphal+alphac+alphar);
    wr = alphar /(alphal+alphac+alphar);
    
    return wl*pl + wc*pc + wr*pr;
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
