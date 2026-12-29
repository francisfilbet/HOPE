#ifndef PARAMETER_HPP_
#define PARAMETER_HPP_
 
/*!
 * \file Parameter.hpp
 * \brief Extern parameters declaration
 * \author V. Louvet
 * \version 0.1
 */
#include "Config.hpp"

extern int numberofthreads;
const double rp   = 5.;//(0.1+14.5)/2.0;

//******************************************************************
  /*!
   * \brief For the initial conditions Drift-Kinetic
   * \param N
   * \param rmax
   * \param T
   */
  //******************************************************************
  void fun_Ti(int N, double rmax, double *T) 
  {
    double hr = rmax/(N-1);
    double Ki = 0.27586;
    double dri = 1.45;
    
    // compute temperature  
    for (int i = 0; i < N; i++) {
      T[i] = exp(-Ki*dri*tanh(( hr*i-rp)/dri));
    }
     
  }
  
  //******************************************************************
  /*!
   * \brief For the initial conditions Drift-Kinetic
   * \param N
   * \param rmax
   * \param N0
   */
  //******************************************************************
  void fun_N0(int N, double rmax, double *N0) 
  {
    double hr   = rmax/(N-1);
    double Kn  = 0.055;
    double drn = 2.9;
    
    double Cn = 0.0;
    for (int i = 0; i < N-1; i++) {
      Cn = Cn + exp(-Kn * drn *tanh((hr*i+hr/2.0-rp)/drn));
    }
    Cn = Cn*hr;
    //compute temperature  
    for (int i = 0; i < N; i++) {
      N0[i] = rmax/Cn*exp(-Kn*drn*tanh((hr*i-rp)/drn));
    }
  }
  
#endif
