//******************************************************************
/*!
 * \file main.cpp
 * \brief Main program of 2D-FD-GC : guiding-center model and Kelvin-Helmholtz instability
 * \author Francis FILBET
 *
 * Reads data.dat (time step, final time, diagnostics) and physics.dat (geometry, initial data):
 *   Geometry 1 = disk (Xdisk.dat), 2 = D-shaped section (Xd.dat), 3 = square (Xsquare.dat)
 *            -> guiding-center model (Variables_GC, Dirichlet Poisson solver),
 *               initial data 1 = diocotron annulus, 2 = perturbed Gaussian
 *   Geometry 4 = rectangle periodic in x (Xsquare.dat)
 *            -> Kelvin-Helmholtz instability (Variables_KH, periodic Poisson solver),
 *               initial data 3 = shear layer
 * Replaces main_gc_disk, main_gc_D, main_gc_square and main_kh, with the same settings.
 */
//******************************************************************

using namespace std;

#include "Parameter.hpp"
#include "Physics.hpp"
#include "Variables_GC.hpp"
#include "Variables_KH.hpp"
#include "PoissonDirichlet_2D.hpp"
#include "PoissonPeriodicDirichlet_2D.hpp"
#include "Poisson_nonlinear_2D.hpp"
#include "Mesh.hpp"
#include "Disk.hpp"
#include "Square.hpp"
#include "DShape.hpp"
#include "RK4_Trnsprt2D.hpp"
#include "FD_2D.hpp"
#include "SL_PEC2.hpp"
#include "Itpl2D_HWENO3.hpp"
#include "Itpl2D_HWENO5.hpp"
#include "Itpl2D_WENO3.hpp"

// Number of ghost points (declared in GhostPoint2D.hpp) and of OpenMP threads (Parameter.hpp):
// set in main() according to the test case, as in the former main programs
int md = 5;
int numberofthreads = 1;

const double EPSI = 1.E-6;

//------------------------------------------------------
// Kelvin-Helmholtz instability in a rectangle periodic in x (former main_kh.cpp)
//------------------------------------------------------
void run_kh(int id, double steps_p_unit, double nb_units, double frequence)
{
  Square* rect = new Square();
  ifstream mdata;
  mdata.open("Xsquare.dat");
  Mesh msh(mdata,rect);
  mdata.close();

  double dt      = 1./(steps_p_unit);
  int  nb_iter   =  int(steps_p_unit*nb_units);
  double Time    = nb_iter*dt;
  frequence = int(frequence/dt)*dt;

  PoissonPeriodicDirichlet_2D pois(&msh);
  Variables_KH var(&msh,&pois);

  double tn = 0.;
  var.initialise();
  var.bc(var.rho());
  pois.poisson_2D(var.rho(),var.phi());
  if (id == 0) var.diagnostic(dt,tn);

  //-------------------------------------------
  // For Semi-Lagrangian resolution
  //SL_PEC2<HWENO5::Itpl2D_HWENO5,Variables_KH> sl(&msh,&var,var.rho());

  //-------------------------------------------
  // For Runge-Kutta + Finite Difference resolution
  RK4_Trnsprt2D<FD_2D,Variables_KH> rk(&msh);

  double tdiag = tn;
  while( tn < Time )  {
    //sl.solve(dt,var.rho());
    rk.solve(dt,&var,var.rho());
    var.compute_Phi(dt,tn);
    var.bc(var.rho());
    tn += dt;  tdiag += dt;
    if ( fabs(tdiag-frequence) <= EPSI ) {
      if (id == 0) var.diagnostic(dt,tn);
      tdiag = 0;
    }
  }
}

//------------------------------------------------------
// Guiding-center model in a disk, a D-shaped section or a square
// (former main_gc_disk.cpp, main_gc_D.cpp and main_gc_square.cpp)
//------------------------------------------------------
void run_gc(int id, const Physics& phys, double steps_p_unit, double nb_units, double frequence)
{
  Geometry* geo;
  ifstream mdata;
  if ( phys.geometry == 1 ) {
    geo = new Disk();
    mdata.open("Xdisk.dat");
  } else if ( phys.geometry == 2 ) {
    geo = new DShape();
    mdata.open("Xd.dat");
  } else {
    geo = new Square();
    mdata.open("Xsquare.dat");
  }
  Mesh msh(mdata,geo);
  mdata.close();

  double dt      = 1./(steps_p_unit);
  int  nb_iter   =  int(steps_p_unit*nb_units);
  double Time    = nb_iter*dt;
  frequence = int(frequence/dt)*dt;

  PoissonDirichlet_2D pois(&msh);
  Variables_GC var(&msh,&pois);

  // initial data : 1 = diocotron annulus (initialise(0)), 2 = perturbed Gaussian (initialise(1))
  var.initialise( phys.test == 1 ? 0 : 1 );
  var.bc(var.rho());
  var.computeU_x(var.rho());

  double tn = 0.;
  if (id == 0) var.diagnostic(dt,tn);

  //-------------------------------------------
  // For Semi-Lagrangian resolution
  //SL_PEC2<HWENO5::Itpl2D_HWENO5,Variables_GC> sl(&msh, &var, var.rho());

  //-------------------------------------------
  // For Runge-Kutta + Finite Difference resolution
  RK4_Trnsprt2D<FD_2D,Variables_GC> rk(&msh);

  double tdiag = tn;
  while( tn < Time )  {
    //sl.solve(dt,var.rho());
    rk.solve(dt,&var,var.rho());
    var.bc(var.rho());
    tn += dt;  tdiag += dt;
    if ( fabs(tdiag-frequence) <= EPSI ) {
      if (id == 0) var.diagnostic(dt,tn);
      tdiag = 0;
    }
  }
}

//------------------------------------------------------
// the main routine
//------------------------------------------------------
int main(int argc, char ** argv) {

  int id, p;
  MPI_Init ( &argc, &argv );
  MPI_Comm_rank (MPI_COMM_WORLD,&id);
  MPI_Comm_size (MPI_COMM_WORLD,&p);
  if ( id == 0 ) cout << "Parallel version with " << p << " MPI process" << endl;

  // - number of iterations per time unit, number of time units, frequency of diagnostics
  double steps_p_unit, nb_units, frequence;
  string tmp;
  ifstream data;
  data.open("data.dat");
  do {  data >> tmp; if ( id == 0 ) cout << tmp<<" ";} while(tmp != ":");
  data  >> steps_p_unit ; if ( id == 0 ) cout << steps_p_unit <<"\n";
  do {  data >> tmp; if ( id == 0 ) cout << tmp<<" ";} while(tmp != ":");
  data  >> nb_units; if ( id == 0 ) cout << nb_units << "\n";
  do {  data >> tmp; if ( id == 0 ) cout << tmp<<" ";} while(tmp != ":");
  data  >> frequence; if ( id == 0 ) cout <<  frequence << "\n";
  data.close();

  // - test case : geometry and initial data
  ifstream pdata;
  pdata.open("physics.dat");
  Physics phys(pdata);
  pdata.close();

  if ( phys.geometry == 4 ) {
    if ( id == 0 ) cout << " - Kelvin-Helmholtz instability, rectangle periodic in x \n";
    md = 25;  numberofthreads = 4;      // settings of the former main_kh
    run_kh(id, steps_p_unit, nb_units, frequence);
  } else {
    if ( id == 0 ) cout << " - Guiding-center model \n";
    md = 5;   numberofthreads = 1;      // settings of the former main_gc_*
    run_gc(id, phys, steps_p_unit, nb_units, frequence);
  }

  MPI_Finalize ( );
  if ( id == 0 ) cout << "The resolution is now finished."<<"\n";
  return 0;
}
