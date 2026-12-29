// Emacs will be in -*- Mode: c++ -*-
//---------------------------------------------------------------//
//                                                               //
//         AUTHOR :Francis FILBET                                //
//         E-MAIL : francis.filbet@math.univ-toulouse.fr         //
//         ORGANISM : IMT, University of TOULOUSE                //
//         CREATION       :  04/11/18                            //
//         MODIFICATION   :  04/11/18                            //
//---------------------------------------------------------------//
//

#include "Parameter.hpp"
#include "Physics.hpp"
#include "Mesh.hpp"
#include "PoissonLDG_1D.hpp"
#include "Variables_DG_VP1D.hpp"

#define MAXDR  2147483648U

//------------------------------------------------------
// the main routine
//------------------------------------------------------

int main()
{
  // Definition of some useful constants
  //************************************************

  cout << "***************************************************** " <<"\n";
  cout << "*                                                   * " <<"\n";
  cout << "*  NUMERICAL RESOLUTION OF VLASOV-POISSON SYSTEM    * " <<"\n";
  cout << "*                                                   * " <<"\n";
  cout << "***************************************************** " <<"\n";

  int steps_p_unit;
  double nb_units,frequence;
  int nthreads;
  ifstream data;
  string tmp;

  data.open("data.dat");
  if ( !data ) {
    cout << " ERROR : the file data.dat cannot be opened \n";
    return 1;
  }
  // - number of iteration per period, number of period,
  //   and frequency of diagnostic
  do {  data >> tmp; cout << tmp<<" ";} while(tmp != ":");
  data  >> steps_p_unit ; cout << steps_p_unit <<"\n";
  do {  data >> tmp; cout << tmp<<" ";} while(tmp != ":");
  data  >> nb_units; cout << nb_units << "\n";
  do {  data >> tmp; cout << tmp<<" ";} while(tmp != ":");
  data  >> frequence; cout <<  frequence << "\n";
  // - number of OpenMP threads to use for the p-loops in
  //   solve_transport() (<= 0 means "leave it to the OpenMP runtime /
  //   OMP_NUM_THREADS", the default behavior)
  do {  data >> tmp; cout << tmp<<" ";} while(tmp != ":");
  data >> nthreads; cout << nthreads << "\n";
  data.close();

#ifdef _OPENMP
  if ( nthreads > 0 ) {
    omp_set_num_threads(nthreads);
  }
#endif

  // Physical parameters : quasineutral parameter, amplitude, initial data
  ifstream pdata;
  pdata.open("physics.dat");
  Physics phys(pdata);
  pdata.close();

  // Phase-space mesh and DG basis
  ifstream mdata;
  mdata.open("Xxv.dat");
  Mesh msh(mdata);
  mdata.close();

  double tn,tdiag;
  int num;
  double dt      = 1./(steps_p_unit);
  int  nb_iter   =  int(steps_p_unit*nb_units);
  double Time    = nb_iter*dt;

  // Poisson solver (assembled and factorized once) and unknowns
  PoissonLDG_1D pois(&msh,&phys);
  Variables_DG_VP1D var(&msh,&pois,&phys);

  cout<<"Intialise the distribution function. \n";
  // 0 Landau damping;
  // 1 two stream instability;
  // 2 bump on tail
  var.initialise(phys.test);

  frequence = int(frequence/dt)*dt;
  tdiag = 0.;
  tn = 0.;  num = 0;

  cout<<"Save intial data. \n";
  var.diagnostic(tn,num);

  num++;

  cout<<"Start the numerical resolution.\n";

  while( tn < Time )  {

    var.solve_transport(tn,dt);
    tn += dt;  tdiag  += dt;

    if ( fabs(tdiag-frequence) <= 1.E-6 ) {
      cout<<"tn = "<< tn <<"\n";
      var.diagnostic(tn,num);
      num++;
      tdiag=0.;
    }
  }

  cout << "The resolution is now finished."<<"\n";
  return 0;
}
