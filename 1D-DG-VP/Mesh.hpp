// Emacs will be in -*- Mode: c++ -*-
#ifndef MESH_HPP_
#define MESH_HPP_

#include "Parameter.hpp"

//******************************************************************
/*!
 * \file Mesh.hpp
 * \brief Phase-space mesh read in Xv.dat (DG cells in x, Hermite
 * modes in v) and DG basis functions on the reference cell
 * \author Francis FILBET
 */
//******************************************************************

/*! \class Mesh
 *  \brief Mesh of the 1D1V phase space and DG basis
 *
 *  In x, the periodic interval [xmin,xmax] is divided into nx cells, on
 *  which the solution is a polynomial of degree mp, written in the
 *  Legendre-type basis pn(.,m), m = 0..mp, of the reference cell
 *  [-1/2,1/2]. In v, nv is the number of Hermite modes, and [vmin,vmax]
 *  (in units of the thermal velocity) is only used to reconstruct f(x,v)
 *  on a grid for the diagnostics and the initial projection.
 */

class Mesh {

public:

  //******************************************************************
  /*!
   * \brief Constructor: reads the mesh in Xv.dat and tabulates the DG
   *        basis values used in the hot loops of the solver
   * \param data contains the input data. Consider to be already open
   * and on the good position
   */
  Mesh(ifstream& data)
  {
    string tmp;

    if ( !data ) {
      cout << " ERROR : the file Xv.dat cannot be opened \n";
      exit(1);
    }

    // - spatial domain x in [xmin,xmax], nx DG cells
    do {  data >> tmp; cout << tmp<<" ";} while(tmp != ":");
    data >> _nx; cout << _nx << "\n";
    do {  data >> tmp; cout << tmp<<" ";} while(tmp != ":");
    data >> _xmin; cout << _xmin << "\n";
    do {  data >> tmp; cout << tmp<<" ";} while(tmp != ":");
    data >> _xmax; cout << _xmax << "\n";
    // - velocity domain v/v_th in [vmin,vmax], nv Hermite modes
    do {  data >> tmp; cout << tmp<<" ";} while(tmp != ":");
    data >> _Np; cout << _Np << "\n";
    do {  data >> tmp; cout << tmp<<" ";} while(tmp != ":");
    data >> _vmin; cout << _vmin << "\n";
    do {  data >> tmp; cout << tmp<<" ";} while(tmp != ":");
    data >> _vmax; cout << _vmax << "\n";
    // - DG polynomial degree in x (mp < 4, so mp+1 <= 4 modes per cell:
    //   this is a hard limit of the basis-function tables in Parameter.hpp)
    do {  data >> tmp; cout << tmp<<" ";} while(tmp != ":");
    data >> _mp; cout << _mp << "\n";

    if ( !data || _nx <= 0 || _Np < 3 || _mp < 0 || _mp > 3 ) {
      cout << " ERROR : wrong parameters in Xv.dat \n";
      exit(1);
    }

    // precompute DG basis values at the fixed points used in the hot loops
    // (pn/pnd are only ever evaluated at +-0.5, at the DG quadrature nodes
    // xp[_mp][.], and at the 5-pt Gauss-Legendre nodes glp[.] ; tabulating
    // them once avoids repeated branchy pn()/pnd() calls in solve_transport)
    for (int m = 0; m <= _mp; m++) {
      double xplus = 0.5, xminus = -0.5;
      _pnP[m] = pn(xplus,m);
      _pnM[m] = pn(xminus,m);
    }
    for (int k = 0; k <= _mp; k++) {
      for (int m = 0; m <= _mp; m++) {
	_basisP[k][m] = pn(xp[_mp][k],m);
	_basisD[k][m] = pnd(xp[_mp][k],m);
      }}
    for (int k = 0; k <= 4; k++) {
      for (int m = 0; m <= _mp; m++) {
	_basisG[k][m] = pn(glp[k],m);
      }}
  }

  //******************************************************************
  /*!
   * \brief Destructor
   */
  ~Mesh()
  {}

  //******************************************************************
  // accessors
  int nx()      { return _nx; }     // number of DG cells in x
  int nv()      { return _Np; }     // number of Hermite modes in v
  int mp()      { return _mp; }     // DG polynomial degree per cell
  double xmin() { return _xmin; }
  double xmax() { return _xmax; }
  double vmin() { return _vmin; }
  double vmax() { return _vmax; }

  //----------------------------------------------------------//
  //   1D DG BASES and BASIC FUNTIONS                         //
  //----------------------------------------------------------//

  /*!
   * \brief The kk-th orthogonal (but not normalized) Legendre-type DG
   *        basis polynomial on the reference cell [-1/2,1/2] -- kk=0 is
   *        the constant 1 (density mode), kk=1..3 the successive
   *        higher-order shape functions. Their mass-matrix normalization
   *        is 1/ai[kk] (see the quadrature tables in Parameter.hpp). Only
   *        ever evaluated at a handful of fixed points (+-0.5, the
   *        quadrature nodes xp/glp), which is why the constructor
   *        precomputes and tables the results into _pnP/_pnM/_basisP/_basisG
   *        instead of calling this branchy function from the hot loops.
   */
  double pn(double xx, int kk)
  {
    double tmp = 1.;

    if ( kk == 1 ) {
      tmp = xx;
    }
    else if ( kk == 2 ){
      tmp = xx*xx-1./12.;
    }
    else if ( kk == 3 ) {
      tmp = xx*xx*xx-3./20.*xx;
    }
    else if ( kk == 4 ) {
      tmp = pow(xx,4.)-3./14.*xx*xx+3./560.;
    }

    return tmp;
  }

  /*!
   * \brief d(pn(xx,kk))/dxx -- used by fxi() for the DG volume term.
   */
  double pnd(double xx, int kk)
  {
    double tmp = 0.;

    if ( kk == 1 ) {
      tmp = 1.;
    }
    else if ( kk == 2 ) {
      tmp = 2.*xx;
    }
    else if ( kk == 3 ) {
      tmp = 3.*xx*xx-3./20.;
    }
    else if ( kk == 4 ) {
      tmp = 4.*pow(xx,3.)-3./7.*xx;
    }
    return tmp;
  }

  /*!
   * \brief Evaluate sum_k a[k]*pn(xx,k), i.e. reconstruct the DG
   *        polynomial with coefficients a at the point xx. General
   *        version, used only by the diagnostics (arbitrary quadrature
   *        points); the transport solver uses the faster eval_p()/eval_m()
   *        below instead, since it only ever needs xx = +-0.5.
   */
  double eval(double *a, double xx)
  {
    double tmp = 0.;
    for (int k = 0; k<= _mp; k++){
      tmp += a[k]*pn(xx,k);
    }
    return tmp;
  }


  // Fast versions of eval(a,+-0.5) using the precomputed basis values
  // (these two points are the only ones eval() is ever called with
  // inside solve_transport, the hottest loop in the code)
  //-------------------------------------------------------------------
  double eval_p(double *a)
  {
    double tmp = 0.;
    for (int k = 0; k <= _mp; k++) tmp += a[k]*_pnP[k];
    return tmp;
  }

  double eval_m(double *a)
  {
    double tmp = 0.;
    for (int k = 0; k <= _mp; k++) tmp += a[k]*_pnM[k];
    return tmp;
  }

  // values of the basis at the cell edges x = +1/2 and x = -1/2
  double pnP(int m) { return _pnP[m]; }
  double pnM(int m) { return _pnM[m]; }

  /*!
   * \brief Volume integral int a(x)*e(x)*pn(x,kk) dx over one cell, where
   *        a and e are two DG polynomials given by their coefficient
   *        vectors (a = c_{p-1}, e = sqrt(p)*E in solve_transport(), so
   *        this computes the Hermite-mode-p electric-field coupling
   *        term). Uses the fixed 5-pt Gauss-Legendre rule (glp/glw) since
   *        the integrand is a triple product of DG polynomials, of degree
   *        up to 3*_mp -- needs more quadrature points than the mp+1-pt
   *        rule xp/wt (which is only exact up to degree 2*_mp+1).
   */
  double fi(double *a, double *e, int kk)
  {
    double tmp = 0., uu, ee;
    for ( int k = 0; k <= 4; k++) {
      uu = 0.; ee = 0.;
      for (int m = 0; m <= _mp; m++) {
	uu += a[m]*_basisG[k][m];
	ee += e[m]*_basisG[k][m];
      }
      tmp += glw[k]*ee*uu*_basisG[k][kk];
    }
    return tmp;
  }

  /*!
   * \brief DG volume term int a(x)*pn'(x,kk) dx over one cell, where a is
   *        the recursion combination sqrt(p+1)*c_{p+1} + sqrt(p)*c_{p-1}
   *        (in solve_transport()) -- the transport-equation contribution
   *        from integrating the flux term by parts against the DG test
   *        function pn(.,kk). Uses the mp+1-pt rule xp/wt, exact here
   *        since the integrand a(x)*pn'(x,kk) has degree <= 2*_mp-1.
   */
  double fxi(double *a, int kk)
  {
    double tmp = 0., uu;
    if ( _mp > 0 ) {
      for(int k = 0; k <= _mp; k++){
	uu = 0.;
	for (int m = 0; m <= _mp; m++) uu += a[m]*_basisP[k][m];
	tmp += wt[_mp][k]*uu*_basisD[k][kk];
      }
    }
    return tmp;
  }

  /*!
   * \brief Closed-form value of int_{cell} cos(kk*x)*pn(x,m) dx, for the
   *        cell of width h centered at xi (m = 0.._mp). Used only in
   *        initialise() to project the initial cos(kx*x) density
   *        perturbation exactly onto the DG basis (avoiding any
   *        quadrature error in the initial condition, which matters for
   *        the energy-conservation diagnostics).
   */
  double fint(double xi, double h, double kk, int m)
  {
    double tmp = 0.;
    if( m == 0 ){
      tmp = 2.*sin(kk*h/2.)*cos(kk*xi)/(h*kk);
    }
    else if ( m == 1 ) {
      tmp = -sin(kk*xi)/pow(h*kk,2.);
      tmp *= 2.*sin(h*kk/2.)-h*kk*cos(h*kk/2.);
    }
    else if( m == 2 ){
      tmp = cos(kk*xi)/pow(h*kk,3.)/2.;
      tmp *= pow(h*kk,2.)*sin(h*kk/2.)-8.*sin(h*kk/2.)+4.*h*kk*cos(h*kk/2.);
    }
    else if( m == 3 ){
      tmp = 48.*sin(h*kk/2.)+pow(h*kk,3.)*cos(h*kk/2.);
      tmp += -6.*pow(h*kk,2.)*sin(h*kk/2.)-24.*h*kk*cos(h*kk/2.);
      tmp *= sin(kk*xi)/pow(h*kk,4.)/4.;
    }
    return tmp;
  }

private:

  int _nx;       // number of DG cells in x
  int _Np;       // total number of Hermite modes (p = 0.._Np-1)
  int _mp;       // polydegree of DG scheme

  double _xmin;
  double _xmax;

  double _vmin;
  double _vmax;

  // precomputed DG basis values (see constructor) : pn(+-0.5,m),
  // pn(xp[_mp][k],m), pnd(xp[_mp][k],m), pn(glp[k],m)
  double _pnP[4],_pnM[4];
  double _basisP[4][4],_basisD[4][4];
  double _basisG[5][4];

};

#endif
