#ifndef POISSON_NONLINEAR_2D_HPP_
#define POISSON_NONLINEAR_2D_HPP_
#define JOB_INIT -1
#define JOB_END -2
#define USE_COMM_WORLD -987654
 
//******************************************************************
/*!
 * \file Poisson_nonlinear_2D.hpp
 * \brief Poisson_nonlinear_2D solver
 * \author Francis FILBET
 * \version 0.1
 * \date 19/05/2014
 */
//******************************************************************

#include "Array.hpp"
#include "Mesh.hpp"
#include "dmumps_c.h"

/*! \class Poisson_nonlinear_2D
 * \brief Poisson_nonlinear_2D solver
 *  
 */

class Poisson_nonlinear_2D {

public:

  //******************************************************************
  /*!
   * \brief Constructor
   * \param msh link on the mesh
   *
   */
  Poisson_nonlinear_2D(Mesh* msh) : _msh(msh) 
  {
    X = _msh->X(); 
    Y = _msh->Y();

    nx = _msh->nx(); 
    ny = _msh->ny();

    dx = X[1]-X[0];   
    dy = Y[1]-Y[0]; 
   
    points = _msh->points();
    
    _Nxy = 0;
    for (int i = 0; i < nx; i++) {
      for (int j = 0; j < ny; j++) {
	if ( points[i][j] == 1 ) _Nxy++;
      }}

    int id;
    MPI_Comm_rank (MPI_COMM_WORLD,&id);
    if ( id == 0 ) {
      cout << " - Construction of a nonlinear Poisson solver         " << endl;
      cout << "-------------------------------------------------------------------------------------\n";
    }
    
    
    _VecI = ivector(0, _Nxy-1);
    _VecJ = ivector(0, _Nxy-1);
    _IndexToMatrixLine = imatrix(0, nx-1, 0, ny-1);
 
   int k = 0;
  
    for (int i = 0; i < nx; i++) {
      for (int j = 0; j < ny; j++) {
	if( points[i][j] == 1 ) {
	  _VecI[k] = i;
	  _VecJ[k] = j;
	  _IndexToMatrixLine[i][j] = k;
	  k++;
	}
      }}

    //-----------------------------------------------------------------------------------
    // Matrix for potential
    //----------------------------------------------------------------------------------
    // Non zero and allocation
    Precompute_Matrix_Nnot0();
    _mumps_init = false;
  }

//******************************************************************
  /*!
   * \brief Destructor
   *
   */
  ~Poisson_nonlinear_2D()
  {
    free_ivector(_VecI,0);
    free_ivector(_VecJ,0);
    free_imatrix(_IndexToMatrixLine,0,0);

    // Terminate instance (the solver is often destroyed after MPI_Finalize)
    int finalized;
    MPI_Finalized(&finalized);
    if ( _mumps_init && !finalized ) {
      _id.job = JOB_END;
      dmumps_c(&_id);
    }

    cout << " - End of the nonlinear Poisson solver                " << endl;
    cout << "-------------------------------------------------------------------------------------\n";
  }

  //******************************************************************
  /*!
   * \brief Calculate the potential
   * \param rho0 density 
   * \param phi potential
   *
   */
  inline double G(double r)
  {
    return exp(-r);
    //double rhoin = 1.;
    //return rhoin*(1.-tanh(20*(r+0.2)));
  } 

  inline double Gprime(double r)
  {
    return -exp(-r);
    //double rhoin = 1.;
    //return -20.*rhoin*(1.-pow(tanh(20*(r+0.2)),2));
  } 

  inline double rhsG(double r)
  {
    // G(r) - Gprime(r)*r
    //return exp(-r)*(1+r) - 1.;
    return G(r) - Gprime(r)*r;
  } 

  void poisson_nonlinear_2D(double** srcG,double** phi) 
  {    
    GhostPoint2D* ghost_points = _msh->ghost_points();
    int ghost_num = _msh->ghost_num();
    
    double MAXF = 1.0;
        
    while ( MAXF > 1.0e-6 ) {
      
      Sparse_Matrix(srcG,phi);
      
      Right_Hand_Side(srcG,phi);
      
      // the pattern of the matrix does not depend on phi :
      // initialisation and analysis by MUMPS at the first iteration
      if ( !_mumps_init ) Init_MUMPS();

      // Factorize the matrix of the system (it depends on phi)
      _id.a   = _SAC;
      _id.job = 2;
      dmumps_c(&_id);
      Check_MUMPS();

      // solve the system
      _id.rhs = _RHS;
      _id.job = 3;
      dmumps_c(&_id);
      Check_MUMPS();

      // MUMPS returns the solution on the host only
      MPI_Bcast(_RHS, _Nxy, MPI_DOUBLE, 0, MPI_COMM_WORLD);
      for (int i = 0; i < _Nxy; i++) _phi1D[i] = _RHS[i];
      
      // 1D array to 2D array 
      for (int i = 0; i < _Nxy; i++) {
	phi[_VecI[i]][_VecJ[i]] = _phi1D[i];
      }

      Function_F(srcG,phi);

      MAXF = 0.0;
      for (int i = 0; i < _Nxy; i++){
	MAXF = max(MAXF,fabs(_F[i]));
      }
     
    }
    
    // boundary condition 
    int ix_ghost, iy_ghost, ix_extrapol, iy_extrapol;
    double phiw,phih,phi2h;
    // double x_ghost, y_ghost;
    double tmp;
    for (int i_ghost = 0; i_ghost < ghost_num; i_ghost++) {
      ix_ghost = ghost_points[i_ghost].ix;
      iy_ghost = ghost_points[i_ghost].iy;

      if ( points[ix_ghost][iy_ghost] == -1 ) {
	//compute phi_w
	// x_ghost = X[ghost_points[i_ghost].ix];
	// y_ghost = Y[ghost_points[i_ghost].iy];
	phiw = BC();
	// Si BC dépend de x,y : x_ghost, y_ghost 
	//compute phi_h
	tmp = 0.0;
	for (int j = 0; j < 9; j++) {
	  ix_extrapol = ghost_points[i_ghost].X(j);
	  iy_extrapol = ghost_points[i_ghost].Y(j);
	  tmp        += ghost_points[i_ghost].coeff_wph[j]*phi[ix_extrapol][iy_extrapol];
	}
	phih = tmp;
	//compute phi_2h
	tmp = 0.0;
	for (int j = 0; j < 9; j++) {
	  ix_extrapol = ghost_points[i_ghost].X(j);
	  iy_extrapol = ghost_points[i_ghost].Y(j);
	  tmp        += ghost_points[i_ghost].coeff_wp2h[j]*phi[ix_extrapol][iy_extrapol];
	}
	phi2h = tmp;
	// compute phi_g
	phi[ix_ghost][iy_ghost] = ghost_points[i_ghost].coeff_g[0]*phiw
	  + ghost_points[i_ghost].coeff_g[1]*phih
	  + ghost_points[i_ghost].coeff_g[2]*phi2h; 
      }}

    return;
  }

  //******************************************************************
  /*!
   * \brief Sparse Matrix, determine the matrix
   * \param phi potential
   */
  void Sparse_Matrix(double **src, double **phi) 
  {
    
    int **ghost_index          = _msh->ghost_index();
    GhostPoint2D* ghost_points = _msh->ghost_points();

    int ix, iy;
    int ix_extrapol, iy_extrapol;
    int k = 0;
    int **tmp_color;
    int i_ghost;
    double **tmp_matrix;

    tmp_matrix = dmatrix(-md, md, -md, md);  
    tmp_color  = imatrix(-md, md, -md, md);

    //initialize SAC
    for (int i = 0; i < _Nnot0; i++) {
      _SAC[i] = 0.0;
    }
  
    for (int i = 0; i < _Nxy; i++) {
      // initialize tmp_matrix
      for (int ii = -md; ii <= md; ii++) {
	for (int jj = -md; jj <= md; jj++) {
	  tmp_matrix[ii][jj] = 0.0;
	  tmp_color[ii][jj] = -1;
	}
      }
	
      ix = _VecI[i];
      iy = _VecJ[i];

      //------------------------------------------------------------
      // center point
      tmp_matrix[0][0] += +2.0/pow(dx,2.0) + 2.0/pow(dy,2.0) - Gprime(phi[ix][iy]);
      tmp_color[0][0] = i;
      //------------------------------------------------------------
      /// left point
      if ( points[ix-1][iy] == 1 ) {
	tmp_matrix[-1][0] -= 1.0/pow(dx,2.0);
	tmp_color[-1][0] = i;
      }
      else {
	i_ghost = ghost_index[ix-1][iy];
	for (int j = 0; j < 9; j++) {
	  ix_extrapol = ghost_points[i_ghost].X(j);
	  iy_extrapol = ghost_points[i_ghost].Y(j);
	  tmp_matrix[ix_extrapol-ix][iy_extrapol-iy] -= 
	    ( ghost_points[i_ghost].coeff_g[1]*ghost_points[i_ghost].coeff_wph[j] +
	      ghost_points[i_ghost].coeff_g[2]*ghost_points[i_ghost].coeff_wp2h[j] )/pow(dx,2.0);
	  
	  tmp_color[ix_extrapol-ix][iy_extrapol-iy] = i;
	}
      }
      
      // right point
      if( points[ix+1][iy] == 1 ) {	  
	tmp_matrix[1][0] -= 1.0/pow(dx,2.0);
	tmp_color[1][0]   = i;
      }
      else {
	i_ghost = ghost_index[ix+1][iy];
	for (int j = 0; j < 9; j++) {
	  ix_extrapol = ghost_points[i_ghost].X(j);
	  iy_extrapol = ghost_points[i_ghost].Y(j);	
	  tmp_matrix[ix_extrapol-ix][iy_extrapol-iy] -= 
	    ( ghost_points[i_ghost].coeff_g[1]*ghost_points[i_ghost].coeff_wph[j] + 
	      ghost_points[i_ghost].coeff_g[2]*ghost_points[i_ghost].coeff_wp2h[j]  )/pow(dx,2.0);
	 
	  tmp_color[ix_extrapol-ix][iy_extrapol-iy] = i;
	}
      }
      
      // bottom point
      if( points[ix][iy-1] == 1 ) {
	tmp_matrix[0][-1] -= 1.0/pow(dy,2.0);
	tmp_color[0][-1] = i;	  
      }
      else {
	i_ghost = ghost_index[ix][iy-1];
	for (int j = 0; j < 9; j++) {
	  ix_extrapol = ghost_points[i_ghost].X(j);
	  iy_extrapol = ghost_points[i_ghost].Y(j);
	  tmp_matrix[ix_extrapol-ix][iy_extrapol-iy] -= 
	    (  ghost_points[i_ghost].coeff_g[1]*ghost_points[i_ghost].coeff_wph[j] + 
	       ghost_points[i_ghost].coeff_g[2]*ghost_points[i_ghost].coeff_wp2h[j]  )/pow(dy,2.0);
	  tmp_color[ix_extrapol-ix][iy_extrapol-iy] = i;
	}
      }
      
      // top point
      if(points[ix][iy+1] == 1) {
	tmp_matrix[0][1] -= 1.0/pow(dy,2.0);
	tmp_color[0][1] = i;	  
      }
      else {
	i_ghost = ghost_index[ix][iy+1];
	for (int j=0; j<9; j++) {
	  ix_extrapol = ghost_points[i_ghost].X(j);
	  iy_extrapol = ghost_points[i_ghost].Y(j);
	  tmp_matrix[ix_extrapol-ix][iy_extrapol-iy] -= 
	    ( ghost_points[i_ghost].coeff_g[1]*ghost_points[i_ghost].coeff_wph[j] + 
	      ghost_points[i_ghost].coeff_g[2]*ghost_points[i_ghost].coeff_wp2h[j] )/pow(dy,2.0);
	  tmp_color[ix_extrapol-ix][iy_extrapol-iy] = i;
	}
      }
      // iline = IndexToMatrixLine[ix][iy];
      _ia[i] = k+1;
      for (int ii = -md; ii <= md; ii++) {
	for (int jj = -md; jj <= md; jj++) {
	  if(tmp_color[ii][jj] == i) {
	    _SAC[k] = tmp_matrix[ii][jj];
	    _ja[k] = _IndexToMatrixLine[ix+ii][iy+jj]+1;
	    k++;
	  }
	}
      }
    }
    _ia[_Nxy] = k+1;
    free_dmatrix(tmp_matrix, -md, -md);
    free_imatrix(tmp_color, -md, -md);
    return;
  }
 //******************************************************************
  /*!
   * \brief Determine the right-hand side
   * \param rho0 density 
   * \param phi potential
   *
   */
  void Right_Hand_Side(double** src, double **phi) 
  {
    int **ghost_index        = _msh->ghost_index();
    GhostPoint2D* ghost_points = _msh->ghost_points();

    int ix, iy;
 
    int i_ghost;
    //double x_wall, y_wall;
        
    for (int k = 0; k <_Nxy; k++) {
      ix = _VecI[k];
      iy = _VecJ[k];
      _RHS[k] =  rhsG(phi[ix][iy]) - src[ix][iy];
    }
    return;
  }
   //******************************************************************
  /*!
   * \brief Determine the right-hand side
   * \param rho0 density 
   * \param phi potential
   *
   */
  void Function_F(double **src, double **phi) 
  {
    int **ghost_index          = _msh->ghost_index();
    GhostPoint2D* ghost_points = _msh->ghost_points();

    int ix, iy, ix_extrapol, iy_extrapol;
    int i_ghost;

    //double x_wall, y_wall;
       
    for (int k = 0; k < _Nxy; k++) {
      ix = _VecI[k];
      iy = _VecJ[k];
      //------------------------------------------------------------
      // center point
      _F[k] = (+2.0/pow(dx,2.0) + 2.0/pow(dy,2.0)) * phi[ix][iy] - ( G(phi[ix][iy]) - src[ix][iy] );
      
      //------------------------------------------------------------
      // left point
      if ( points[ix-1][iy] == 1 ) {
	_F[k] -= 1.0/pow(dx,2.0) * phi[ix-1][iy];
      }
      else {
	i_ghost = ghost_index[ix-1][iy];
	for (int j = 0; j < 9; j++) {
	  ix_extrapol = ghost_points[i_ghost].X(j);
	  iy_extrapol = ghost_points[i_ghost].Y(j);
	  _F[k] -=  ( ghost_points[i_ghost].coeff_g[1]*ghost_points[i_ghost].coeff_wph[j]
		      + ghost_points[i_ghost].coeff_g[2]*ghost_points[i_ghost].coeff_wp2h[j] )/pow(dx,2.0) * phi[ix_extrapol][iy_extrapol];	

	}
	_F[k] -= ghost_points[i_ghost].coeff_g[0]*BC();
      }
      // right point
      if(points[ix+1][iy] == 1) {	  
	_F[k] -= 1.0/pow(dx,2.0) * phi[ix+1][iy];
      }
      else {
	i_ghost = ghost_index[ix+1][iy];
	for (int j = 0; j < 9; j++) {
	  ix_extrapol = ghost_points[i_ghost].X(j);
	  iy_extrapol = ghost_points[i_ghost].Y(j);	
	  _F[k] -= ( ghost_points[i_ghost].coeff_g[1]*ghost_points[i_ghost].coeff_wph[j]
		     + ghost_points[i_ghost].coeff_g[2]*ghost_points[i_ghost].coeff_wp2h[j] )/pow(dx,2.0) * phi[ix_extrapol][iy_extrapol];	
	
	}
	_F[k] -= ghost_points[i_ghost].coeff_g[0]*BC();
      }
      // bottom point
      if(points[ix][iy-1] == 1) {
	_F[k] -= 1.0/pow(dy,2.0) * phi[ix][iy-1];
      }
      else {
	i_ghost = ghost_index[ix][iy-1];
	for (int j=0; j<9; j++) {
	  ix_extrapol = ghost_points[i_ghost].X(j);
	  iy_extrapol = ghost_points[i_ghost].Y(j);
	  _F[k] -= ( ghost_points[i_ghost].coeff_g[1]*ghost_points[i_ghost].coeff_wph[j]
		     + ghost_points[i_ghost].coeff_g[2]*ghost_points[i_ghost].coeff_wp2h[j] )/pow(dy,2.0) * phi[ix_extrapol][iy_extrapol];
	  
	}
	_F[k] -= ghost_points[i_ghost].coeff_g[0]*BC();
      }
      
      // top point
      if(points[ix][iy+1] == 1) {
	 _F[k] -= 1.0/pow(dy,2.0) * phi[ix][iy+1];
      }
      else {
	i_ghost = ghost_index[ix][iy+1];
	for (int j = 0; j < 9; j++) {
	  ix_extrapol = ghost_points[i_ghost].X(j);
	  iy_extrapol = ghost_points[i_ghost].Y(j);
	  _F[k] -= ( ghost_points[i_ghost].coeff_g[1]*ghost_points[i_ghost].coeff_wph[j]
		     + ghost_points[i_ghost].coeff_g[2]*ghost_points[i_ghost].coeff_wp2h[j] )/pow(dy,2.0) * phi[ix_extrapol][iy_extrapol];
	
	}
	_F[k] -= ghost_points[i_ghost].coeff_g[0]*BC();
      }
    }
    return;
  }

private:

  //******************************************************************
  /*!
   * \brief Determine the non-zero in matrix
   * \param 
   *
   */
  void Precompute_Matrix_Nnot0() {

    int **ghost_index        = _msh->ghost_index();
    GhostPoint2D* ghost_points = _msh->ghost_points();
   
    int ix, iy;
    int ix_extrapol, iy_extrapol;
    int **Colors;
    int i_ghost;
  
    // initialize Colors
    Colors = imatrix(-md, nx+md, -md, ny+md);
  
    for (int ii = 0; ii < nx; ii++) 
      for (int jj = 0; jj < ny; jj++)
	Colors[ii][jj] = -1;
    
    _Nnot0 = 0;
    for (int i = 0; i < _Nxy; i++) {
      ix = _VecI[i];
      iy = _VecJ[i];
      // center point
      if ( Colors[ix][iy] != i ) {
	_Nnot0 = _Nnot0+1;      
	Colors[ix][iy] = i;
      }
      
      // left point
      if(points[ix-1][iy] == 1) {
	if(Colors[ix-1][iy] != i) {
	  _Nnot0 = _Nnot0+1;
	  Colors[ix-1][iy] = i;
	}	  
      }
      else {
	i_ghost = ghost_index[ix-1][iy];
	for (int j=0; j<9; j++) {
	  ix_extrapol = ghost_points[i_ghost].X(j);
	  iy_extrapol = ghost_points[i_ghost].Y(j);
	  if(Colors[ix_extrapol][iy_extrapol] != i) {
	    _Nnot0 = _Nnot0+1;
	    Colors[ix_extrapol][iy_extrapol] = i;
	  }}}

      // right point
      if(points[ix+1][iy] == 1) {
	if(Colors[ix+1][iy] != i) {
	  _Nnot0 = _Nnot0+1;
	  Colors[ix+1][iy] = i;
	}}
      else {
	i_ghost = ghost_index[ix+1][iy];
	for (int j=0; j<9; j++) {
	  ix_extrapol = ghost_points[i_ghost].X(j);
	  iy_extrapol = ghost_points[i_ghost].Y(j);
	  if(Colors[ix_extrapol][iy_extrapol] != i) {
	    _Nnot0 = _Nnot0+1;
	    Colors[ix_extrapol][iy_extrapol] = i;
	  }}}
      
      // bottom point
      if(points[ix][iy-1] == 1) {
	if(Colors[ix][iy-1] != i) {
	  _Nnot0 = _Nnot0+1;
	  Colors[ix][iy-1] = i;
	}	  
      }
      else {
	i_ghost = ghost_index[ix][iy-1];
	for (int j = 0; j < 9; j++) {
	  ix_extrapol = ghost_points[i_ghost].X(j);
	  iy_extrapol = ghost_points[i_ghost].Y(j);
	  if(Colors[ix_extrapol][iy_extrapol] != i) {
	    _Nnot0 = _Nnot0+1;
	    Colors[ix_extrapol][iy_extrapol] = i;
	  }}}

      // top point
      if(points[ix][iy+1] == 1) {
	if(Colors[ix][iy+1] != i) {
	  _Nnot0 = _Nnot0+1;
	  Colors[ix][iy+1] = i;
	}	  
      }
      else {
	i_ghost = ghost_index[ix][iy+1];
	for (int j=0; j<9; j++) {
	  ix_extrapol = ghost_points[i_ghost].X(j);
	  iy_extrapol = ghost_points[i_ghost].Y(j);
	  if(Colors[ix_extrapol][iy_extrapol] != i) {
	    _Nnot0 = _Nnot0+1;
	    Colors[ix_extrapol][iy_extrapol] = i;
	  }}}}

    free_imatrix(Colors,-md,-md);

    // Allocations
    _SAC   = dvector(0, _Nnot0-1);
    _ia    = ivector(0, _Nxy);  
    _ja    = ivector(0, _Nnot0-1);
    irn    = ivector(0, _Nnot0-1);
    jcn    = ivector(0, _Nnot0-1);
    _RHS   = dvector(0, _Nxy-1);
    _F     = dvector(0, _Nxy-1);
    _phi1D = dvector(0, _Nxy-1);
    
    for (int i = 0; i < _Nxy; i++) 
      _phi1D[i] = 0.0;
    
    return;
  }

  //******************************************************************
  /*!
   * \brief Precompute matrix
   *
   */
  void Init_MUMPS() 
  {
    #define ICNTL(I) icntl[(I)-1] // macro s.t. indices match documentation 

    // Compute irn,jcn for MUMPS
    for (int i = 0; i < _Nxy; i++ ) {
      for(int j =_ia[i]-1; j < _ia[i+1]-1; j++){
	irn[j] = i+1;
	jcn[j] = _ja[j];
      }}

    // Initialise _id to solve the systems 
    _id.comm_fortran = USE_COMM_WORLD;
    _id.par = 1;
    _id.sym = 0;
    _id.job = JOB_INIT;

    dmumps_c(&_id);
      
    _id.ICNTL(1) = -1;
    _id.ICNTL(2) = -1;
    _id.ICNTL(3) = -1;
    _id.ICNTL(4) = +0;
     
    _id.n   = _Nxy;
    _id.nnz = _Nnot0;
    _id.irn = irn;
    _id.jcn = jcn;
    _id.a   = _SAC;
    
    // Analyze the system 
    _id.job = 1;
    dmumps_c(&_id);
    Check_MUMPS();

    _mumps_init = true;
  }

  void Check_MUMPS() 
  {
    if ( _id.infog[0] < 0 ) {
      printf(" (PROC %d) ERROR RETURN: \tINFOG(1)= %d\n\t\t\t\tINFOG(2)= %d\n",0, _id.infog[0], _id.infog[1]);
      MPI_Abort(MPI_COMM_WORLD, 1);
    }
  }

  //******************************************************************
  /*!
   * \brief Boundary condition for Poisson in 2d
   * \param x,y coordinates. Dans notre cas, Dirichlet donc 
   * on ne met pas de paramÃ¨tre pour eviter les warnings lors
   * de la compilation.
   */
  double BC() 
  {
    return   0.0;
  }
  
  //******************************************************************
  
  Mesh* _msh;
  
  double *X;
  double *Y;

  int nx;
  int ny;

  double dx;
  double dy;

  int **points;
  
  int _Nxy;
  int *_VecI, *_VecJ;
  int **_IndexToMatrixLine;

  int _Nnot0;
  double *_SAC;
  int *_ia;
  int *_ja; 
  double *_RHS;
  double *_phi1D;
  double *_F;

  MUMPS_INT* irn;
  MUMPS_INT* jcn;

  DMUMPS_STRUC_C _id;
  bool _mumps_init;
};

#endif
