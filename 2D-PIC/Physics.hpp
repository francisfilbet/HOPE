#ifndef PHYSICS_HPP_
#define PHYSICS_HPP_

#include "Config.hpp"

//******************************************************************
/*!
 * \file Physics.hpp
 * \brief Physical parameters read in physics.dat
 * (scaling parameter epsilon, geometry, test case, seed)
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
    int id;
    MPI_Comm_rank (MPI_COMM_WORLD,&id);

    if ( !data ) {
      if ( id == 0 ) cout << " ERROR : the file physics.dat cannot be opened \n";
      MPI_Abort(MPI_COMM_WORLD,1);
    }

    // - scaling parameter
    do {  data >> tmp; if ( id == 0 ) cout << tmp<<" ";} while(tmp != ":");
    data >> epsilon; if ( id == 0 ) cout << epsilon << "\n";
    // - geometry : 1 = disk (Xdisk.dat), 2 = D-shape (Xd.dat), 3 = square (Xsquare.dat)
    do {  data >> tmp; if ( id == 0 ) cout << tmp<<" ";} while(tmp != ":");
    data >> geometry; if ( id == 0 ) cout << geometry << "\n";
    // - initial data : 1 = diocotron instability, 2 = interaction of two vortices
    do {  data >> tmp; if ( id == 0 ) cout << tmp<<" ";} while(tmp != ":");
    data >> test; if ( id == 0 ) cout << test << "\n";
    // - seed of the random number generator : 0 = from the clock, otherwise fixed
    //   (same initial particles from one run to another)
    do {  data >> tmp; if ( id == 0 ) cout << tmp<<" ";} while(tmp != ":");
    data >> seed; if ( id == 0 ) cout << seed << "\n";

    if ( !data || epsilon <= 0. || geometry < 1 || geometry > 3 || test < 1 || test > 2 ) {
      if ( id == 0 ) cout << " ERROR : wrong parameters in physics.dat \n";
      MPI_Abort(MPI_COMM_WORLD,1);
    }
  }

  double epsilon;
  int    geometry;
  int    test;
  int    seed;

};

#endif
