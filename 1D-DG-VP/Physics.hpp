// Emacs will be in -*- Mode: c++ -*-
#ifndef PHYSICS_HPP_
#define PHYSICS_HPP_

#include "Config.hpp"

//******************************************************************
/*!
 * \file Physics.hpp
 * \brief Physical parameters read in physics.dat
 * (quasineutral parameter, amplitude of the perturbation, test case)
 */
//******************************************************************

/*! \class Physics
 * \brief Physical parameters of the simulation
 *
 */

class Physics {

public:

  //******************************************************************
  /*!
   * \brief Constructor
   * \param data contains the input data. Consider to be already open
   * and on the good position
   */
  Physics(ifstream& data)
  {
    string tmp;

    if ( !data ) {
      cout << " ERROR : the file physics.dat cannot be opened \n";
      exit(1);
    }

    // - quasineutral parameter lambda (Debye length scaling in Poisson's
    //   equation: -lambda^2 * d^2 phi/dx^2 = rho)
    do {  data >> tmp; cout << tmp<<" ";} while(tmp != ":");
    data >> lambda; cout << lambda << "\n";
    // - amplitude delta of the initial density perturbation
    do {  data >> tmp; cout << tmp<<" ";} while(tmp != ":");
    data >> delta; cout << delta << "\n";
    // - initial data : 0 = Landau damping, 1 = two-stream instability,
    //   2 = bump-on-tail instability
    do {  data >> tmp; cout << tmp<<" ";} while(tmp != ":");
    data >> test; cout << test << "\n";

    if ( !data || lambda <= 0. || test < 0 || test > 2 ) {
      cout << " ERROR : wrong parameters in physics.dat \n";
      exit(1);
    }
  }

  double lambda;
  double delta;
  int    test;

};

#endif
