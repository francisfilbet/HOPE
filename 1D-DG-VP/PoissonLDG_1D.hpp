// Emacs will be in -*- Mode: c++ -*-
#ifndef POISSONLDG_1D_HPP_
#define POISSONLDG_1D_HPP_

#include "Mesh.hpp"
#include "Physics.hpp"

//******************************************************************
/*!
 * \file PoissonLDG_1D.hpp
 * \brief Local discontinuous Galerkin solver of the periodic 1D
 * Poisson equation -lambda^2 phi'' = rho, E = -phi'
 * \author Francis FILBET
 */
//******************************************************************

/*! \class PoissonLDG_1D
 *  \brief LDG discretization of the Poisson equation in the DG basis
 *         of the mesh, written as the first-order system E = -phi',
 *         -lambda^2 E' = rho. The (fixed) linear system is assembled
 *         and LU-factorized once, in the constructor; each call to
 *         solve() is then one forward/backward substitution.
 */

class PoissonLDG_1D {

public:

  //******************************************************************
  /*!
   * \brief Constructor: allocates the matrices, assembles the system
   *        and computes its LU factorization
   * \param msh mesh
   * \param phys physical parameters (quasineutral parameter)
   */
  PoissonLDG_1D(Mesh* msh, Physics* phys) : _msh(msh)
  {
    _nx      = _msh->nx();
    _mp      = _msh->mp();
    _xmin    = _msh->xmin();
    _xmax    = _msh->xmax();
    _Nm      = (_mp+1)*_nx;       // total size of the DG-Poisson linear system

    _lambda2 = phys->lambda*phys->lambda;

    // DG-Poisson linear system A*X = b: getA() assembles the mass/flux
    // matrices below once (they never change since the mesh is fixed),
    // then LUP() factorizes _BinvA2 into _L/_U/_P for repeated solves in
    // solve(). _Binv, _BinvAE, _BinvC, _Btmp, _Btmp2 are pure scratch
    // space used only inside getA() to build _BinvA2 and _BinvAP; only
    // the latter two are read again afterwards.
    _Binv    = dmatrix(0,_Nm-1,0,_Nm-1);
    _BinvAE  = dmatrix(0,_Nm-1,0,_Nm-1);
    _BinvAP  = dmatrix(0,_Nm-1,0,_Nm-1);  // maps potential dof's X to field E
    _BinvA2  = dmatrix(0,_Nm-1,0,_Nm-1);  // the system matrix A, LU-factorized below
    _BinvC   = dmatrix(0,_Nm-1,0,_Nm-1);
    _Btmp    = dmatrix(0,_Nm-1,0,_Nm-1);
    _Btmp2   = dmatrix(0,_Nm-1,0,_Nm-1);
    _BRHS    = dvector(0,_Nm-1);           // right-hand side b (built from rho)
    _XSOL    = dvector(0,_Nm-1);           // solution X (the DG dof's of phi)
    _ESOL    = dvector(0,_Nm-1);           // = _BinvAP * X (the DG dof's of E)

    // L, U, P: LU factorization (with partial pivoting) of _BinvA2,
    // computed once below and reused by every solve() call;
    // _tmp_xx/_tmp_yy are its forward/backward-substitution scratch.
    _L       = dmatrix(0,_Nm-1,0,_Nm-1);
    _U       = dmatrix(0,_Nm-1,0,_Nm-1);
    _P       = ivector(0,_Nm-1);
    _tmp_xx   = dvector(0,_Nm-1);
    _tmp_yy   = dvector(0,_Nm-1);

    // DG interior-penalty coefficient for the Poisson solve (jump
    // stabilization term in getA()); using 1/dx here is the standard
    // scaling to keep the penalty term the same order as the volume terms
    // as the mesh is refined
    double dx = (_xmax - _xmin)/_nx;
    beta = 1./dx;

    // Assemble the (fixed, mesh-only-dependent) DG-Poisson system once
    // and factorize it -- every later solve() call just reuses this
    // L*U*P factorization of _BinvA2 with a new right-hand side.
    getA(_nx,_mp+1,_Binv,_BinvC,_BinvAE,_BinvAP,_BinvA2,_Btmp,_Btmp2);

    LUP(_BinvA2,_L,_U,_P, (_mp+1)*_nx);
  }

  //******************************************************************
  /*!
   * \brief Destructor
   */
  ~PoissonLDG_1D()
  {}

  // penalty coefficient, also needed for the electric energy (jump of phi)
  double penalty() { return beta; }

  /*!
   * \brief Solve the Poisson system assembled once in getA()/LUP() for
   *        the charge density den, writing the resulting field E and
   *        potential phi (each already allocated by the caller: the
   *        transport solver calls this with (_E0,_phi0), (_E1,_phi1) and
   *        (_E,_phi) for the three RK sub-stages).
   *        Cost per call is one O(N^2) triangular solve (LUP_Solve) plus
   *        one O(N^2) dense matrix-vector product, N = (mp+1)*_nx --
   *        cheap compared to the one-time O(N^3) factorization, but the
   *        dominant cost of solve_transport() once N grows, since the
   *        block-tridiagonal sparsity of the original system is lost
   *        during the dense LU factorization.
   */
  void solve(double **den, double **E, double **phi)
  {
    int mk = _mp+1;
    int nm = _nx*mk;
    double dx = (_xmax-_xmin)/_nx;

    // right-hand side b = -rho*dx^2 (the dx^2 comes from the DG weak
    // form of -lambda^2*E' = rho used to build ALHS2 in getA())
    for (int k = 0; k < _nx; k++) {
      // density
      for (int m = 0; m < mk; m++){
	_BRHS[k*mk+m] = -den[m][k]*dx*dx;
      }
    }

    _XSOL = LUP_Solve(_L,_U,_P,_BRHS,nm);          // phi dof's = A^-1 * b

    matrixvectorproduct(_BinvAP,_XSOL,_ESOL,nm);   // E dof's = _BinvAP * phi

    for(int i = 0; i < _nx; i++){
      for(int m = 0; m < mk; m++){
	E[m][i]   = _ESOL[i*mk+m]/_lambda2;
	phi[m][i] = _XSOL[i*mk+m]/_lambda2;
      }
    }
  }

private:

  /*!
   * \brief Assemble the DG discretization of Poisson's equation
   *        -lambda^2 * phi'' = rho (written as the first-order system
   *        E = -phi', -lambda^2 * E' = rho), as one linear system
   *        ALHS2 * X = b for the combined vector of DG dof's X (the phi
   *        coefficients). Called once, from the constructor, since the
   *        result only depends on the mesh (nn cells) and DG degree
   *        (mk = mp+1 modes/cell) -- solve() then reuses its LU
   *        factorization (see LUP() below) for every field solve.
   *
   *        Each of AE/AP/CLHS/ALHS2 is logically an nn x nn block matrix
   *        with mk x mk blocks (N = nn*mk total dof's); since the DG
   *        numerical fluxes only couple a cell to its immediate left/
   *        right neighbor, every block row has only 3 nonzero blocks
   *        (diagonal + sub/super-diagonal) -- i.e. ALHS2 is block
   *        tridiagonal, except for the periodic wrap-around coupling
   *        cell 0 to cell nn-1, and the extra dense row added at the end
   *        below to remove the constant-mode singularity.
   *
   *        AE is the mass matrix for E from the density; AP maps the phi
   *        dof's X to the field dof's E = -phi' (kept as _BinvAP for
   *        reuse in solve()); BLHS is the (diagonal) inverse mass matrix
   *        for the non-normalized DG basis; CLHS is the interior-penalty
   *        jump term. The numerical fluxes used here are simple centered
   *        averages, \hat Phi = 0.5*(Phi^+ + Phi^-) and
   *        \hat E = 0.5*(E^+ + E^-) + beta*(\Phi^+ - \Phi^-) (the last
   *        term being the stabilizing penalty, scaled by beta).
   */
  void getA(int nn, int mk, double **BLHS, double **CLHS, double **AE, double **AP, double **ALHS2,double **Btp,double **Btp2)
  {

    // AE is the mass matrix for Ex = c0 - 1
    // AP is the mass matrix for Phix = -E
    // ALHS2 is the whole mass matrix for Ax = b
    // BLHS is the diagonal matrix due to orthogonal but not normalized bases
    // CLHS is the matrix in the flux E with contribution from Phi

    // Note that for Poisson, the numerical fluxes have been incorporated into the matrices
    // here \hat Phi = 0.5*(Phi^+ + Phi^-)
    // here \hat E = 0.5*(E^+ + E^-) + (\Phi^+ - \Phi^-)

    int k1, k_1, kb, kb1, kb_1;
    double dx = (_xmax-_xmin)/_nx;

    // each matrix is a block matrix of size nn*nn (nn=nx),
    // each block has a size of mk (mk=mp+1)
    // in total it has a size of N*N, N=nn*mk

    // initialize all matrices to be 0
    for (int k = 0; k < nn*mk; k++){
      for (int kk = 0; kk < nn*mk; kk++){
	AE[k][kk]    = 0.;
	AP[k][kk]    = 0.;
	ALHS2[k][kk] = 0.;
	BLHS[k][kk]  = 0.;
	CLHS[k][kk]  = 0.;
      }}

    for (int k = 0; k < nn; k++){
      // the kth block

      k_1  = (k-1+nn)%nn;
      k1   = (k+1)%nn;

      kb   = k*mk;   // the kth block row starts from kb
      kb_1 = k_1*mk;
      kb1  = k1*mk;

      for (int m = 0; m < mk; m++) {

	BLHS[kb+m][kb+m] = ai[m];  //inverse of mass matrix, diagonal block matrix

	for (int mm = 0; mm < mk; mm++){

	  AE[kb+m][kb+mm]   = -a0[m][mm]+(a1[m][mm]-a4[m][mm])/2.;     // diagnal block
	  AE[kb+m][kb1+mm]  =  a2[m][mm]/2.;                           // supdiagonal block
	  AE[kb+m][kb_1+mm] = -a3[m][mm]/2.;                           // subdiagonal block

	  AP[kb+m][kb+mm]   = -a0[m][mm]+(a1[m][mm]-a4[m][mm])/2.;     //diagonal block;
	  AP[kb+m][kb1+mm]  =  a2[m][mm]/2.;                           //supdiagonal block
	  AP[kb+m][kb_1+mm] = -a3[m][mm]/2.;                           //subdiagonal block

	  CLHS[kb+m][kb+mm]   = -(a1[m][mm]+a4[m][mm]);                // diagnal block
	  CLHS[kb+m][kb1+mm]  =  a2[m][mm];                            // supdiagonal block;
	  CLHS[kb+m][kb_1+mm] =  a3[m][mm];                            // subdiagonal block;


	}}
    }

    matrixproduct(BLHS,AE,Btp,nn*mk);
    matrixproduct(BLHS,AP,Btp2,nn*mk);
    matrixproduct(Btp,Btp2,ALHS2,nn*mk);

    matrixproduct(BLHS,AP,Btp,nn*mk);

    for (int k = 0; k < nn*mk; k++) {
      for (int kk = 0; kk < nn*mk; kk++) {
	AP[k][kk] = -Btp[k][kk]/dx;
      }}

    matrixproduct(BLHS,CLHS,Btp,nn*mk);

    for (int k = 0; k < nn*mk; k++) {
      for (int kk = 0; kk < nn*mk; kk++) {
	CLHS[k][kk] = beta*Btp[k][kk]; // beta is the penalty coefficient
      }}

    for (int k = 0; k < nn*mk; k++) {
      for (int kk = 0; kk < nn*mk; kk++) {
	ALHS2[k][kk] += dx*CLHS[k][kk];
      }}

    // The periodic system as assembled above only fixes phi up to an
    // additive constant (a pure Neumann-type problem: only E = -phi' is
    // physical), so ALHS2 is singular; adding 1 to the entry coupling
    // the equation for cell 0 to the mean of the constant DG mode
    // everywhere pins that constant by requiring sum_k phi_mean(k) = 0,
    // which makes the system solvable without changing E.
    for (int k = 0; k < nn; k++) {	// the kth block
      kb   = k*mk;              // the kth block row starts from kb
      ALHS2[0][kb] += 1.;
    }
  }

  /*!
   * \brief Dense matrix product AB = A*B, all of size nn x nn. Used only
   *        in getA() (a one-time O(N^3) assembly cost, N = (mp+1)*nx).
   */
  void matrixproduct(double **A, double **B, double **AB, int nn)
  {
    for (int i = 0; i < nn; i++){
      for (int j = 0; j < nn; j++){
	AB[i][j] = 0.;
	for (int k = 0; k < nn; k++){
	  AB[i][j] += A[i][k]*B[k][j];
	}
      }
    }
  }

  /*!
   * \brief Dense matrix-vector product AB = A*B, A of size nn x nn.
   *        Used once per solve() call to map the solved potential dof's
   *        to the field dof's E = _BinvAP * phi.
   */
  void matrixvectorproduct(double **A, double *B, double *AB, int nn)
  {
    for (int i = 0; i < nn; i++){
      AB[i] = 0.;
      for (int j = 0; j < nn; j++){
	AB[i] += A[i][j]*B[j];
      }
    }
  }

  /*!
   * \brief LU factorization of A, with partial (row) pivoting, in place:
   *        overwrites A with the combined L/U entries and additionally
   *        copies them out into the separate output matrices L/U; P
   *        records the row permutation applied (P[i] = original row now
   *        stored at row i). Called once, on the DG-Poisson matrix
   *        _BinvA2 -- O(N^3), but only ever run once, so its cost is
   *        negligible next to the transport solver running for possibly
   *        tens of thousands of time steps.
   */
  void LUP(double **A, double **L, double **U, int *P, int N)
  {
    int row = 0;
    for(int i = 0; i < N; i++) {
      P[i] = i;
    }

    for(int i = 0; i < N-1; i++) {
      double p = 0.;
      for(int j = i; j < N; j++) {
	if ( abs(A[j][i]) > p ) {
	  p   = abs(A[j][i]);
	  row = j;
	}}

      if ( 0 == p ) {
	cout<< "the matrix is singular, no inverse!" <<endl;
	return ;
      }

      // switch P[i] and P[row]
      int tmp = P[i];
      P[i]   = P[row];
      P[row] = tmp;

      double tmp2 = 0.;
      for(int j = 0; j < N; j++) {
	// switch A[i][j] and A[row][j]
	tmp2      = A[i][j];
	A[i][j]   = A[row][j];
	A[row][j] = tmp2;
      }

      // LU decomposition
      double u = A[i][i];
      double l = 0.;

      for (int j = i+1; j < N; j++) {
	l       = A[j][i]/u;
	A[j][i] = l;
	for (int k = i+1; k < N; k++) {
	  A[j][k] = A[j][k] - A[i][k]*l;
	}}
    }

    // L and U
    for (int i = 0; i < N; i++) {
      for (int j = 0; j <= i; j++) {
	if ( i != j ) {
	  L[i][j] = A[i][j];
	}
	else {
	  L[i][j] = 1.;
	}}
      for ( int k = i; k < N; k++ ) {
	U[i][k] = A[i][k];
      }}

  }

  /*!
   * \brief Solve A*x = b given A's LU = P*A factorization from LUP()
   *        (P applied to b via P[i], then forward-solve L*y=Pb, then
   *        back-solve U*x=y). Called once per solve() call, so 3 times
   *        per time step.
   */
  double *LUP_Solve(double **L, double **U, int *P, double *b, int N)
  {
    //forward substitution
    for(int i = 0; i < N;i++) {
      _tmp_yy[i] = b[P[i]];
      for (int j = 0; j < i; j++) {
	_tmp_yy[i] = _tmp_yy[i] - L[i][j]*_tmp_yy[j];
      }}

    //backward substitution
    for ( int i = N-1; i >= 0; i-- ) {
      _tmp_xx[i] = _tmp_yy[i];
      for ( int j = N-1; j > i; j-- ) {
	_tmp_xx[i] = _tmp_xx[i] - U[i][j]*_tmp_xx[j];
      }
      _tmp_xx[i] /= U[i][i];
    }
    return _tmp_xx;
  }

  //******************************************************************
  // private variables

  Mesh* _msh;

  int _nx, _mp, _Nm;
  double _xmin, _xmax;
  double _lambda2;      // quasineutral parameter squared (Poisson scaling)
  double beta;          // penalty coefficient

  // matrices of the Poisson system
  double **_BinvAE,**_BinvAP, **_BinvA2, *_BRHS, *_XSOL;
  double **_Binv, **_BinvC, **_Btmp,**_Btmp2,*_ESOL;

  // LU decomposition
  double **_L;
  double **_U;
  int     *_P;
  double *_tmp_xx;
  double *_tmp_yy;

};

#endif
