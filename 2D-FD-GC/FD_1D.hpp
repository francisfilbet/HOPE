#ifndef FD_HPP_
#define FD_HPP_
 
//******************************************************************
/*!
 * \file FD.hpp
 * \brief Class for advection solver with DF
 * \author Francis FILBET
 * \version 0.1
 * \date 27/01/2012
 */
//******************************************************************

#include "Array.hpp"

/*! \class FD_1D
 * \brief 1D Finite Differences advection with 
 * HWeno reconstruction
 * Compute \f$ \frac{\partial}{\partial x}(Uf) \f$
 * with \f$U = - \nabla \phi \f$
 *  
 */

class FD_1D {

public:

  //******************************************************************
  /*!
   * \brief Constructor
   * \param msh link on the mesh
   *
   */
  FD_1D() 
  {
    int id;
    MPI_Comm_rank (MPI_COMM_WORLD,&id);

    /*if ( id == 0 ) {
      cout << " - Reconstruction      : UPWIND conservative scheme 1st to 5th order                \n";
      cout << "-------------------------------------------------------------------------------------\n";
    }*/
    
    epsilon0 = 1.E-8;
  }
  
  //******************************************************************
  /*!
   * \brief Compute \f$ \frac{\partial}{\partial x}(Uf) \f$ using first order FD
   * \param[in] n number of points
   * \param[in] v velocity in one direction
   * \param[in] rho charge density
   * \param[out] psi 
   *
   */
  
  void advection_1d_first_order(int n, double* v, double* rho, double* psi) 
  {
    for(int i = -1; i < n; i++ ) {
      if (v[i]+v[i+1] > 0) {
	psi[i] = rho[i];
      }
      else {
	psi[i] = rho[i+1];
      }
    }
  }
  
  //*****************************************************************************
  /*!
   * \brief Compute \f$ \frac{\partial}{\partial x}(Uf) \f$ using second order FD
   * \param[in] n number of points
   * \param[in] v velocity in one direction
   * \param[in] rho charge density
   * \param[out] psi 
   *
   */
  
  void advection_1d_second_order(int n, double* v, double* rho, double* psi) 
  {
    double theta,dhl,dhr;
    for(int i = -1; i < n; i++ ) {
      if (v[i]+v[i+1] > 0) {
	dhl = rho[i]   - rho[i-1];
	dhr = rho[i+1] - rho[i];
	theta = dhl/(dhr+epsilon0);
	psi[i] = rho[i] + 0.5*dhr*limiter(theta);
      }
      else {
	dhl = rho[i+1] - rho[i];
	dhr = rho[i+2] - rho[i];
	theta = dhl/(dhr+epsilon0);
	psi[i] = rho[i+1] - 0.5*dhr*limiter(theta);
      }
    }
  }
  
  //****************************************************************************
  /*!
   * \brief Compute \f$ \frac{\partial}{\partial x}(Uf) \f$ using third order FD
   * \param[in] n number of points
   * \param[in] v velocity in one direction
   * \param[in] rho charge density
   * \param[out] psi 
   *
   */
  
  void advection_1d_third_order(int n, double* v, double* rho, double* psi) 
  {
    double hh1,hh2,hh3,hh4;
    double t0,t1,t2,t3,tt1,tt2,tt3;
    double ss1,ss2,ss3;
    
    for ( int i = 0; i <= n; i++) {
      if (v[i]+v[i+1] > 0) { 
	hh1 =  rho[i-1] - rho[i];
	hh2 =  rho[i]   - rho[i-1];
	hh3 =  rho[i+1] - rho[i];
	hh4 =  rho[i+2] - rho[i+1];
      
	psi[i] = (-rho[i-1] + 7*(rho[i]+rho[i+1]) - rho[i+2] )/12.;
	
	t1 = hh1 - hh2 ;
	t2 = hh2 - hh3 ;
	t3 = hh3 - hh4 ;

	tt1 = 13.*t1*t1 + 3*pow(hh1-3*hh2,2);
	tt2 = 13.*t2*t2 + 3*pow(hh2+hh3,2);
	tt3 = 13.*t3*t3 + 3*pow(3*hh3-hh4,2);
      
	tt1 = pow(epsilon0 + tt1,2);
	tt2 = pow(epsilon0 + tt2,2);	
	tt3 = pow(epsilon0 + tt3,2);
	
	ss1 = tt2*tt3;
	ss2 = 6*tt1*tt3;
	ss3 = 3.*tt1*tt2;
	t0 = 1./(ss1+ss2+ss3);
	ss1 = ss1*t0;
	ss3 = ss3*t0;
	psi[i] = psi[i] +  ( ss1*(t2-t1) + (0.5*ss3-0.25)*(t3-t2) ) /3.;
      }
      else   { 
	hh1 =  -(rho[i+3] - rho[i+2]);
	hh2 =  -(rho[i+2] - rho[i+1]);
	hh3 =  -(rho[i+1] - rho[i]);
	hh4 =  -(rho[i]   - rho[i-1]);
	
	psi[i] = (-rho[i-1] + 7*(rho[i] + rho[i+1]) - rho[i+2] )/12.;
      
	t1 = hh1 - hh2 ;
	t2 = hh2 - hh3 ;
	t3 = hh3 - hh4 ;
	
	tt1 = 13.*t1*t1 + 3*pow(hh1-3*hh2,2);
	tt2 = 13.*t2*t2 + 3*pow(hh2+hh3,2);
	tt3 = 13.*t3*t3 + 3*pow(3*hh3-hh4,2);
      
	tt1 = pow(epsilon0 + tt1,2);
	tt2 = pow(epsilon0 + tt2,2);	
	tt3 = pow(epsilon0 + tt3,2);
      
	ss1 = tt2*tt3;
	ss2 = 6*tt1*tt3;
	ss3 = 3.*tt1*tt2;
	t0 = 1./(ss1+ss2+ss3);
	ss1 = ss1*t0;
	ss3 = ss3*t0;
	psi[i] = psi[i] +  ( ss1*(t2-t1) + (0.5*ss3-0.25)*(t3-t2) ) /3.;
      }
    }
  }  
  
  //****************************************************************************
  /*!
   * \brief Compute \f$ \frac{\partial}{\partial x}(Uf) \f$ using high order FD
   * \param[in] n number of points
   * \param[in] v velocity in one direction
   * \param[in] rho charge density
   * \param[out] psi 
   *
   */

  void advection_1d_fifth_order(int n, double* v, double* rho, double* psi) 
  {
    double dHl,dHr;
    for(int i = -1; i < n; i++ ) {
      if (v[i]+v[i+1] > 0) {
	dHl = (rho[i-4] - 8*(rho[i-3]+rho[i]  ) + 37*(rho[i-2] + rho[i-1]) + rho[i+1])/60;
	dHr = (rho[i-1] - 8*(rho[i]  +rho[i+3]) + 37*(rho[i+1] + rho[i+2]) + rho[i+4])/60;
	psi[i] = LeftFlux_HWENO(rho[i-1],rho[i],rho[i+1],dHl,dHr);
      }
      else {
	dHl    = (rho[i-3] - 8*(rho[i-2]+rho[i+1]  ) + 37*(rho[i-1] + rho[i]  ) + rho[i+2])/60;
	dHr    = (rho[i]   - 8*(rho[i+1]+rho[i+4]  ) + 37*(rho[i+2] + rho[i+3]) + rho[i+5])/60;
	psi[i] = RightFlux_HWENO(rho[i],rho[i+1],rho[i+2],dHl,dHr);
      }
    }
  }

 
private:
  
  inline double limiter(double theta)
  { 
    return (fabs(theta)+theta)/(fabs(1.+fabs(theta))+epsilon0); 
  }
  
  inline double LeftFlux_HWENO(double fm1, double f0, double f1, double dxHl, double dxHr)
  {
	  double hl, hc, hr;
	  double betal, betac, betar;
	  double alpha, alphal, alphac, alphar;
	  double cl, cr, cc;
	  double wl, wr, wc;
	  // compute three function
	  hl = 2.0*(f0 - fm1) + dxHl;
	  hc = (-fm1 + 5.0*f0 + 2.0*f1) / 6.0;
	  hr = (f0 + 5.0*f1 - 2.0*dxHr) / 4.0;

	  // compute linear weights
	  cl = 0.11111111111111111; // = 1/9;
	  cc = 0.44444444444444444; // = 4/9;
	  cr = 0.44444444444444444; // = 4/9;

	  // compute beta 
	  double tmp1, tmp2;

	  tmp1 = fm1 - f0;
	  tmp2 = -3.0*fm1 + f0 + 2.0*dxHl;
	  betal = (13.0*tmp1*tmp1 + 3.0 * (tmp1 - 4.0*tmp2)*(tmp1 - 4.0*tmp2)) / 16.0;

	  tmp1 = f1 - fm1;
	  tmp2 = fm1 - 2.0*f0 + f1;
	  betac = tmp1*tmp1 / 4.0 + 13.0*tmp2*tmp2 / 12.0;

	  tmp1 = f1 - f0;
	  tmp2 = -3.0*f1 + f0 + 2.0*dxHr;
	  betar = (13.0*tmp1*tmp1 + 3.0 * (tmp1 - 4.0*tmp2)*(tmp1 - 4.0*tmp2)) / 16.0;

	  // compute alpha
	  alphal = cl / pow(betal + epsilon0, 2);
	  alphac = cc / pow(betac + epsilon0, 2);
	  alphar = cr / pow(betar + epsilon0, 2);
	  alpha = alphal + alphac + alphar;

	  // compute weights
	  wl = alphal / alpha;
	  wc = alphac / alpha;
	  wr = alphar / alpha;

	  // compute left flux
	  return wl*hl + wc*hc + wr*hr;

	  //return cl*hl + cc*hc + cr*hr;
  }

  //******************************************************************
  /*!
  * \brief Compute right weno flux
  */

  inline double RightFlux_HWENO(double fm1, double f0, double f1, double dxHl, double dxHr)
  {
	  double hl, hc, hr;
	  double tmp1, tmp2;
	  double betal, betac, betar;
	  double alpha, alphal, alphac, alphar;
	  double cl, cr, cc;
	  double wl, wr, wc;

	  // compute three function
	  hl = (f0 + 5.0*fm1 - 2.0*dxHl) / 4.0;
	  hc = (2.0*fm1 + 5.0*f0 - f1) / 6.0;
	  hr = 2.0*(f0 - f1) + dxHr;

	  // compute linear weights
	  cr = 0.11111111111111111; // = 1/9;
	  cc = 0.44444444444444444; // = 4/9;
	  cl = 0.44444444444444444; // = 4/9;

	  // compute beta
	  tmp1 = fm1 - f0;
	  tmp2 = -3.0*fm1 + f0 + 2.0*dxHl;
	  betal = (13.0*tmp1*tmp1 + 3.0 * (tmp1 - 4.0*tmp2)*(tmp1 - 4.0*tmp2)) / 16.0;

	  tmp1 = fm1 - f1;
	  tmp2 = fm1 - 2.0*f0 + f1;
	  betac = tmp1*tmp1 / 4.0 + 13.0*tmp2*tmp2 / 12.0;

	  tmp1 = f1 - f0;
	  tmp2 = -3.0*f1 + f0 + 2.0*dxHr;
	  betar = (13.0*tmp1*tmp1 + 3.0 * (tmp1 - 4.0*tmp2)*(tmp1 - 4.0*tmp2)) / 16.0;

	  // compute alpha
	  alphal = cl / pow(betal + epsilon0, 2);
	  alphac = cc / pow(betac + epsilon0, 2);
	  alphar = cr / pow(betar + epsilon0, 2);
	  alpha = alphal + alphac + alphar;

	  // compute weights
	  wl = alphal / alpha;
	  wc = alphac / alpha;
	  wr = alphar / alpha;

	  // compute right flux
	  return wl*hl + wc*hc + wr*hr;
	  //return cl*hl + cc*hc + cr*hr;
  }
  
  
  // epsilon for weno method
  double epsilon0;
};

#endif
