#ifndef POISSONDIRICHLET_2D_HPP_
#define POISSONDIRICHLET_2D_HPP_
#define JOB_INIT -1
#define JOB_END -2
#define USE_COMM_WORLD -987654

//******************************************************************
/*!
 * \file PoissonDirichlet_2D.hpp
 * \brief Poisson 2D solver (MUMPS, same structure as PoissonDirichlet_3D_torus)
 * \author Francis FILBET
 * \version 0.2
 * \date 27/01/2012
 */
//******************************************************************

#include "Array.hpp"
#include "Mesh.hpp"
#include "dmumps_c.h"

/*! \class PoissonDirichlet_2D
 * \brief PoissonDirichlet_2D solver
 *
 */

class PoissonDirichlet_2D
{

public:

  //******************************************************************
  /*!
   * \brief Constructor
   * \param msh link on the mesh
   *
   */
  PoissonDirichlet_2D(Mesh* msh) : _msh(msh)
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

    _VecI = ivector(0, _Nxy-1);
    _VecJ = ivector(0, _Nxy-1);

    _IndexToMatrixLine = imatrix(0,nx-1,0,ny-1);

    int id;
    MPI_Comm_rank (MPI_COMM_WORLD,&id);

    if ( id == 0 ) {
      cout << " - Construction of a linear Poisson solver            " << endl;
      cout << "-------------------------------------------------------------------------------------\n";
    }

    int k = 0;
    for (int i = 0; i < nx; i++) {
      for (int j = 0; j < ny; j++) {
	if ( points[i][j] == 1 ) {
	  _VecI[k] = i;
	  _VecJ[k] = j;
	  _IndexToMatrixLine[i][j] = k;
	  k++;
	}
      }}

    // Non zero, allocation and factorization (MUMPS)
    Precompute_Matrix_Nnot0();
  }

  //******************************************************************
  /*!
   * \brief Destructor
   *
   */
  ~PoissonDirichlet_2D()
  {
    free_ivector(_VecI,0);
    free_ivector(_VecJ,0);
    free_imatrix(_IndexToMatrixLine,0,0);

    // Terminate instance (the solver is often destroyed after MPI_Finalize)
    int finalized;
    MPI_Finalized(&finalized);
    if ( !finalized ) {
      _id.job = JOB_END;
      dmumps_c(&_id);
    }
  }

  //******************************************************************
  /*!
   * \brief Calculate the potential
   * \param source =  density - given source term
   * \param phi potential
   *
   */
  void poisson_2D(double** source, double** phi)
  {
    Right_Hand_Side(source,_RHS);

    // solve the system
    _id.rhs = _RHS;
    _id.job = 3;
    dmumps_c(&_id);

    // MUMPS returns the solution on the host only
    MPI_Bcast(_RHS, _Nxy, MPI_DOUBLE, 0, MPI_COMM_WORLD);

    for (int i = 0; i < _Nxy; i++) {
      phi[_VecI[i]][_VecJ[i]] = _RHS[i]; }
    bc_phi(phi);
  }

private:

  //******************************************************************
  /*!
   * \brief extend Phi to zero and boundary conditions
   *
   */

  void bc_phi(double** phi)
  {
    GhostPoint2D* ghost_points = _msh->ghost_points();
    int ghost_num              = _msh->ghost_num();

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
	// Si BC depend de x,y : x_ghost, y_ghost a decommenter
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
      }
    }

    // complete phi outside the domain
    for ( int i = 0; i < nx; i++ ) {
      for( int j = 0; j < ny; j++) {
	if ( points[i][j] != 1 && points[i][j] != -1 ) {
	  phi[i][j] = 0.;
	}
      }}
  }

  //******************************************************************
  /*!
   * \brief Determine the non-zero in matrix, compute the matrix,
   *  analyse and factorize it with MUMPS
   *
   */
  void Precompute_Matrix_Nnot0() {

    int **ghost_index = _msh->ghost_index();
    GhostPoint2D* ghost_points = _msh->ghost_points();

    int ix, iy;
    int ix_extrapol, iy_extrapol;
    int **Colors;
    int i_ghost;

    // Initialize
    //-------------------------------------------------

    // Initialise Colors and _Nnot0

    Colors = imatrix(-md, nx+md, -md, ny+md);

    for (int ii = 0; ii < nx; ii++)
      for (int jj = 0; jj < ny; jj++)
	Colors[ii][jj] = -1;

    _Nnot0 = 0;
    for (int i = 0; i < _Nxy; i++) {
      ix = _VecI[i];
      iy = _VecJ[i];
      //center point
      if ( Colors[ix][iy] != i ) {
	_Nnot0            = _Nnot0+1;
	Colors[ix][iy] = i;
      }

      // left point
      if ( points[ix-1][iy] == 1 ) {
	if ( Colors[ix-1][iy] != i ) {
	  _Nnot0              = _Nnot0+1;
	  Colors[ix-1][iy] = i;
	}}
      else {
	i_ghost = ghost_index[ix-1][iy];
	for (int j = 0; j < 9; j++) {
	  ix_extrapol = ghost_points[i_ghost].X(j);
	  iy_extrapol = ghost_points[i_ghost].Y(j);
	  if ( Colors[ix_extrapol][iy_extrapol] != i )
	    {
	      _Nnot0                              = _Nnot0+1;
	      Colors[ix_extrapol][iy_extrapol] = i;
	    }
	}}

      // right point
      if ( points[ix+1][iy] == 1 ) {
	if ( Colors[ix+1][iy] != i )
	  {
	    _Nnot0              = _Nnot0+1;
	    Colors[ix+1][iy] = i;
	  }
      }
      else {
	i_ghost = ghost_index[ix+1][iy];
	for (int j = 0; j < 9; j++) {
	  ix_extrapol = ghost_points[i_ghost].X(j);
	  iy_extrapol = ghost_points[i_ghost].Y(j);
	  if ( Colors[ix_extrapol][iy_extrapol] != i )
	    {
	      _Nnot0                              = _Nnot0+1;
	      Colors[ix_extrapol][iy_extrapol] = i;
	    }
	}}

      // bottom point
      if ( points[ix][iy-1] == 1 ) {
	if ( Colors[ix][iy-1] != i ) {
	  _Nnot0              = _Nnot0+1;
	  Colors[ix][iy-1]    = i;
	}}
      else {
	i_ghost = ghost_index[ix][iy-1];
	for (int j = 0; j < 9; j++) {
	  ix_extrapol = ghost_points[i_ghost].X(j);
	  iy_extrapol = ghost_points[i_ghost].Y(j);
	  if ( Colors[ix_extrapol][iy_extrapol] != i )
	    {
	      _Nnot0                              = _Nnot0+1;
	      Colors[ix_extrapol][iy_extrapol]    = i;
	    }
	}}

      // top point
      if ( points[ix][iy+1] == 1 ) {
	if ( Colors[ix][iy+1] != i )
	  {
	    _Nnot0              = _Nnot0+1;
	    Colors[ix][iy+1]    = i;
	  }}
      else {
	i_ghost = ghost_index[ix][iy+1];
	for (int j = 0; j < 9; j++) {
	  ix_extrapol = ghost_points[i_ghost].X(j);
	  iy_extrapol = ghost_points[i_ghost].Y(j);
	  if ( Colors[ix_extrapol][iy_extrapol] != i )
	    {
	      _Nnot0                              = _Nnot0+1;
	      Colors[ix_extrapol][iy_extrapol]    = i;
	    }
	}}}

    free_imatrix(Colors,-md,-md);

    // Allocations of Arrays for MUMPS
    //----------------------------------------------------------------

    _SAC   = dvector(0, _Nnot0-1);
    _ia    = ivector(0, _Nxy);
    _ja    = ivector(0, _Nnot0-1);

    irn   = ivector(0,_Nnot0-1);
    jcn   = ivector(0,_Nnot0-1);
    _RHS  = dvector(0, _Nxy-1);

    for (int i = 0; i < _Nxy; i++ ) {
      _RHS[i] = 0.0; }

    // Fill and factorize not zero lines and columns number for MUMPS
    //----------------------------------------------------------------------

    #define ICNTL(I) icntl[(I)-1] // macro s.t. indices match documentation

    // Compute (_ia,_ja) and _SAC
    Sparse_Matrix();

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

    if ( _id.infog[0] < 0 ) {
      printf(" (PROC %d) ERROR RETURN: \tINFOG(1)= %d\n\t\t\t\tINFOG(2)= %d\n",0, _id.infog[0], _id.infog[1]);
      MPI_Abort(MPI_COMM_WORLD, 1);
    }

    // Factorize the matrix of the system
    _id.job = 2;
    dmumps_c(&_id);

    if ( _id.infog[0] < 0 ) {
      printf(" (PROC %d) ERROR RETURN: \tINFOG(1)= %d\n\t\t\t\tINFOG(2)= %d\n",0, _id.infog[0], _id.infog[1]);
      MPI_Abort(MPI_COMM_WORLD, 1);
    }
  }

  //******************************************************************
  /*!
   * \brief Sparse Matrix, determine the matrix
   *
   */
  void Sparse_Matrix()
  {
    int **ghost_index = _msh->ghost_index();
    GhostPoint2D* ghost_points = _msh->ghost_points();

    int ix, iy;
    int ix_extrapol, iy_extrapol;
    int i_ghost;
    double **tmp_matrix;
    int    **tmp_color;

    tmp_matrix = dmatrix(-md, md, -md, md);
    tmp_color = imatrix(-md, md, -md, md);

    // Initialize SAC
    //------------------------------------
    for (int i = 0; i < _Nnot0; i++) {
      _SAC[i] = 0.0;
    }

    int l = 0;
    for (int i = 0; i < _Nxy; i++) {

      // initialize tmp_matrix
      for (int ii = -md; ii <= md; ii++) {
	for (int jj = -md; jj <= md; jj++) {
	  tmp_matrix[ii][jj] = 0.0;
	  tmp_color[ii][jj]  = -1;
	}}
      // compute indexes
      ix = _VecI[i];
      iy = _VecJ[i];
      // center point
      tmp_matrix[0][0] += + 2.0/pow(dx,2.0) + 2.0/pow(dy,2.0);
      tmp_color[0][0]   = i;
      /// left point
      if ( points[ix-1][iy] == 1 ) {
	tmp_matrix[-1][0] -= 1.0/pow(dx,2.0);
	tmp_color[-1][0]   = i;
      }
      else {
	i_ghost = ghost_index[ix-1][iy];
	for (int j = 0; j < 9; j++) {
	  ix_extrapol = ghost_points[i_ghost].X(j);
	  iy_extrapol = ghost_points[i_ghost].Y(j);
	  tmp_matrix[ix_extrapol-ix][iy_extrapol-iy] -=
	    ( ghost_points[i_ghost].coeff_g[1]*ghost_points[i_ghost].coeff_wph[j] +
	      ghost_points[i_ghost].coeff_g[2]*ghost_points[i_ghost].coeff_wp2h[j] )/pow(dx,2.0);
	  tmp_color[ix_extrapol-ix][iy_extrapol-iy]   = i;
	}}

      // right point
      if ( points[ix+1][iy] == 1 ) {
	tmp_matrix[1][0] -= 1.0/pow(dx,2.0);
	tmp_color[1][0]   = i;
      }
      else {
	i_ghost = ghost_index[ix+1][iy];
	for (int j=0; j<9; j++) {
	  ix_extrapol = ghost_points[i_ghost].X(j);
	  iy_extrapol = ghost_points[i_ghost].Y(j);
	  tmp_matrix[ix_extrapol-ix][iy_extrapol-iy] -=
	    ( ghost_points[i_ghost].coeff_g[1] * ghost_points[i_ghost].coeff_wph[j] +
	      ghost_points[i_ghost].coeff_g[2] * ghost_points[i_ghost].coeff_wp2h[j] )/pow(dx,2.0);
	  tmp_color[ix_extrapol-ix][iy_extrapol-iy]   = i;
	}}

      // bottom point
      if(points[ix][iy-1] == 1) {
	tmp_matrix[0][-1] -= 1.0/pow(dy,2.0);
	tmp_color[0][-1] = i;
      }
      else {
	i_ghost = ghost_index[ix][iy-1];
	for (int j=0; j<9; j++) {
	  ix_extrapol = ghost_points[i_ghost].X(j);
	  iy_extrapol = ghost_points[i_ghost].Y(j);
	  tmp_matrix[ix_extrapol-ix][iy_extrapol-iy] -=
	    ( ghost_points[i_ghost].coeff_g[1] * ghost_points[i_ghost].coeff_wph[j] +
	      ghost_points[i_ghost].coeff_g[2] * ghost_points[i_ghost].coeff_wp2h[j] )/pow(dy,2.0);
	  tmp_color[ix_extrapol-ix][iy_extrapol-iy]   = i;
	}}

      // top point
      if( points[ix][iy+1] == 1 ) {
	tmp_matrix[0][1] -= 1.0/pow(dy,2.0);
	tmp_color[0][1]   = i;
      }
      else {
	i_ghost = ghost_index[ix][iy+1];
	for (int j = 0; j < 9; j++) {
	  ix_extrapol = ghost_points[i_ghost].X(j);
	  iy_extrapol = ghost_points[i_ghost].Y(j);

	  tmp_matrix[ix_extrapol-ix][iy_extrapol-iy] -=
	    ( ghost_points[i_ghost].coeff_g[1] * ghost_points[i_ghost].coeff_wph[j] +
	      ghost_points[i_ghost].coeff_g[2] * ghost_points[i_ghost].coeff_wp2h[j] )/pow(dy,2.0);
	  tmp_color[ix_extrapol-ix][iy_extrapol-iy]   = i;
	}}

      _ia[i] = l+1;
      for (int ii = -md; ii <= md; ii++) {
	for (int jj = -md; jj <= md; jj++) {
	  if ( tmp_color[ii][jj] == i ) {
	    _SAC[l] = tmp_matrix[ii][jj];
	    _ja[l]  = _IndexToMatrixLine[ix+ii][iy+jj]+1;
	    l++;
	  }}}
    }
    _ia[_Nxy] = l+1;
    free_dmatrix(tmp_matrix, -md, -md);
    free_imatrix(tmp_color,  -md, -md);
  }

  //******************************************************************
  /*!
   * \brief Determine the right-hand side _RHS
   * \param source0 =  density - given source term
   *
   */

  void Right_Hand_Side(double **source0, double *RHS)
  {
    int **ghost_index = _msh->ghost_index();
    GhostPoint2D* ghost_points = _msh->ghost_points();

    int ix, iy;
    int i_ghost;

    // double x_wall, y_wall;
    int iline;

    for (int k = 0; k < _Nxy; k++) {
      ix = _VecI[k];
      iy = _VecJ[k];
      RHS[k] = source0[ix][iy];
    }

    //---------------------------------------------
    // add boundary condition
    for (int i = 0; i < _Nxy; i++) {
      ix = _VecI[i];
      iy = _VecJ[i];
      iline = _IndexToMatrixLine[ix][iy];
      //------------------------------------------------------------
      // left point
      if ( points[ix-1][iy] == -1 )
	{
	  i_ghost = ghost_index[ix-1][iy];
	  // x_wall = ghost_points[i_ghost].wall[0];
	  // y_wall = ghost_points[i_ghost].wall[1];
	  RHS[iline] += ghost_points[i_ghost].coeff_g[0]*BC()/pow(dx,2.0);
	  // Si BC depend de x,y : x_wall, y_wall a decommenter
	}

      // right point
      if ( points[ix+1][iy] == -1 )
	{
	  i_ghost = ghost_index[ix+1][iy];
	  //x_wall = ghost_points[i_ghost].wall[0];
	  //y_wall = ghost_points[i_ghost].wall[1];
	  RHS[iline] += ghost_points[i_ghost].coeff_g[0]*BC()/pow(dx,2.0);
	  // Si BC depend de x,y : x_wall, y_wall a decommenter
	}

      // bottom point
      if ( points[ix][iy-1] == -1 )
	{
	  i_ghost = ghost_index[ix][iy-1];
	  //x_wall = ghost_points[i_ghost].wall[0];
	  //y_wall = ghost_points[i_ghost].wall[1];
	  RHS[iline] += ghost_points[i_ghost].coeff_g[0]*BC()/pow(dy,2.0);
	  // Si BC depend de x,y : x_wall, y_wall a decommenter
	}

      // top point
      if ( points[ix][iy+1] == -1 )
	{
	  i_ghost = ghost_index[ix][iy+1];
	  //x_wall = ghost_points[i_ghost].wall[0];
	  //y_wall = ghost_points[i_ghost].wall[1];
	  RHS[iline] += ghost_points[i_ghost].coeff_g[0]*BC()/pow(dy,2.0);
	  // Si BC depend de x,y : x_wall, y_wall a decommenter
	}
    }
  }

  //******************************************************************
  /*!
   * \brief Boundary condition for Poisson in 2d
   * \param x,y coordinates. Dans notre cas, Dirichlet donc
   * on ne met pas de parametre pour eviter les warnings lors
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

  MUMPS_INT* irn;
  MUMPS_INT* jcn;

  DMUMPS_STRUC_C _id;

};

#endif
