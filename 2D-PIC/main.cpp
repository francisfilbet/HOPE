//******************************************************************
/*!
 * \file main.cpp
 * \brief Main program for HOPE
 * \author Francis FILBET
 * \version 0.1
 * \date 27/01/2012
 */
//******************************************************************

using namespace std;

#include "Parameter.hpp"
#include "Physics.hpp"
#include "Variables_PIC_VP2D.hpp"
#include "PoissonPeriodicDirichlet_2D.hpp"
#include "PoissonDirichlet_2D.hpp"
#include "Mesh.hpp"
#include "Square.hpp"
#include "Disk.hpp"
#include "DShape.hpp"

// Number of ghost points, declared  in GhostPoint.hpp
int md = 5;
// Number of threads
int numberofthreads = 1;

//------------------------------------------------------
// the main routine
//------------------------------------------------------

int main(int argc, char ** argv) {
  
  // Gestion du parallelisme
  int id;
  int p;
  
  MPI_Init ( &argc, &argv );
  MPI_Comm_rank (MPI_COMM_WORLD,&id);
  MPI_Comm_size (MPI_COMM_WORLD,&p);
  
  if ( id == 0 ) {
    cout << "Parallel version with " << p << " MPI process" << endl;
  }
  
  double EPSI    = 1.E-6;
  
  //************************************************  
  if ( id == 0 ) {
    cout << "***************************************************** " <<"\n";
    cout << "*                                                   * " <<"\n";
    cout << "*  NUMERICAL RESOLUTION OF VLASOV-POISSON 2D        * " <<"\n";
    cout << "*                                                   * " <<"\n";
    cout << "***************************************************** " <<"\n";
  }

  double steps_p_unit;
  double nb_units,frequence;
  string tmp;
  
  ifstream data;  
  data.open("data.dat");
  // - number of iteration per period, number of period, 
  //   and frequency of diagnostic
  do {  data >> tmp; if ( id == 0 ) cout << tmp<<" ";} while(tmp != ":"); 
  data  >> steps_p_unit ; if ( id == 0 ) cout << steps_p_unit <<"\n";
  do {  data >> tmp; if ( id == 0 ) cout << tmp<<" ";} while(tmp != ":"); 
  data  >> nb_units; if ( id == 0 ) cout << nb_units << "\n";
  do {  data >> tmp; if ( id == 0 ) cout << tmp<<" ";} while(tmp != ":"); 
  data  >> frequence; if ( id == 0 ) cout <<  frequence << "\n";
    
  // Physical parameters : epsilon, geometry, initial data, seed
  ifstream pdata;
  pdata.open("physics.dat");
  Physics phys(pdata);
  pdata.close();

  // Geometry and Mesh initialization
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

  data.close();  
  mdata.close();

  // for time resolution
  //-----------------------
  double dt      = 1./(steps_p_unit);
  int  nb_iter   =  int(steps_p_unit*nb_units);
  double Time    = nb_iter*dt;
  frequence = int(frequence/dt)*dt;  
  
  //------------------------------------------------------------------------
  // Preparation for resolution of the Poisson equation with Dirichlet b.c.
  PoissonDirichlet_2D pois(&msh);
  // Unknowns variables, arrays allocation and initialisation
  Variables_PIC_VP2D var(&msh,&pois,&phys);
 
 // Intialise and Save
  double tn;
  tn = 0.;
  // Initialisation of density and boundary conditions
  // Test 1 = Diocotron instability
  // Test 2 = interaction of two vortices
  var.initialise(phys.test);
  
  // Save the data
  if (id == 0) {
     var.diagnostic(dt,tn); 
  }
  
  double tdiag  = tn; 
  
  while( tn < Time )  {
    
    // --------------------------------
    // PIC resolution
    var.solve(tn,dt);    
    
    tn += dt;  tdiag  += dt; 

    if ( fabs(tdiag-frequence) <= EPSI ) {
      // save the data in a file and check the resolution
      if (id == 0) {
	var.diagnostic(dt,tn);
      }
      tdiag=0;
    }
  }
  //
  //  Terminate MPI.
  //
  MPI_Finalize ( );
  cout << "The resolution is now finished."<<"\n";
  return 0;
} 


