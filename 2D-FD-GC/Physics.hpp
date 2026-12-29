#ifndef PHYSICS_HPP_
#define PHYSICS_HPP_

#include "Config.hpp"

//******************************************************************
/*!
 * \file Physics.hpp
 * \brief Test case read in physics.dat : geometry and initial data
 */
//******************************************************************

/*! \class Physics
 * \brief Geometry and initial data of the simulation
 *
 * physics.dat contains, in this order :
 *   Geometry     : 1 = disk (Xdisk.dat), 2 = D-shaped section (Xd.dat),
 *                  3 = square (Xsquare.dat), 4 = rectangle periodic in x (Xsquare.dat)
 *   Initial data : 1 = diocotron annulus, 2 = perturbed Gaussian,
 *                  3 = shear layer (Kelvin-Helmholtz)
 * Geometries 1 to 3 run the guiding-center model (Variables_GC) with initial data 1 or 2;
 * geometry 4 runs the Kelvin-Helmholtz instability (Variables_KH) with initial data 3.
 */

class Physics {

public:

  //******************************************************************
  /*!
   * \brief Constructor
   * \param data physics.dat, already open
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

    // - geometry
    do {  data >> tmp; if ( id == 0 ) cout << tmp<<" ";} while(tmp != ":");
    data >> geometry; if ( id == 0 ) cout << geometry << "\n";
    // - initial data
    do {  data >> tmp; if ( id == 0 ) cout << tmp<<" ";} while(tmp != ":");
    data >> test; if ( id == 0 ) cout << test << "\n";

    bool ok = data && geometry >= 1 && geometry <= 4 && test >= 1 && test <= 3;
    // the shear layer needs the periodic rectangle, and conversely
    if ( ok && ( (geometry == 4) != (test == 3) ) ) ok = false;
    if ( !ok ) {
      if ( id == 0 ) {
        cout << " ERROR : wrong parameters in physics.dat \n";
        cout << "         geometry 1, 2 or 3 with initial data 1 or 2, "
             << "or geometry 4 with initial data 3 \n";
      }
      MPI_Abort(MPI_COMM_WORLD,1);
    }
  }

  int geometry;   // 1 = disk, 2 = D-shape, 3 = square, 4 = periodic rectangle
  int test;       // 1 = diocotron, 2 = perturbed Gaussian, 3 = shear layer

};

#endif
