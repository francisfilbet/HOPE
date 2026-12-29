// Emacs will be in -*- Mode: c++ -*-
#ifndef PARAMETER_HPP_
#define PARAMETER_HPP_

//******************************************************************
/*!
 * \file Parameter.hpp
 * \brief Fixed numerical tables of the 1D DG scheme (quadrature
 * rules, mass and flux matrices) and global constants
 * \author Francis FILBET
 */
//******************************************************************

#include "Config.hpp"
#include "Array.hpp"
#ifdef _OPENMP
#include <omp.h>
#endif

// pi, used throughout for Fourier modes and Gaussian normalizations
const double _mypi = 3.1415926535898;

// -----------------------------------------------------------------------
// Fixed numerical-integration tables for the 1D DG scheme of degree
// mp = 0..3 (mp+1 = number of Legendre-type modes per cell). All arrays
// below are indexed [mp][.] (or plain [.] for the fixed 5-pt rule) and
// are looked up once per run, in the Mesh constructor, to build the
// precomputed basis tables (_pnP, _pnM, _basisP, _basisD, _basisG).
// -----------------------------------------------------------------------

// xp[mp][.]: Gauss-Legendre nodes on the reference cell [-1/2,1/2], exact
// for polynomials of degree 2*(mp+1)-1; one row per DG degree mp, using
// mp+1 points (unused entries in a row are left at 0).
const double xp[4][4]={{0.,0.,0.,0.},{-1./sqrt(3.)/2.,1./sqrt(3.)/2.,0.,0.},
		 {-sqrt(3./5.)/2.,0.,sqrt(3./5.)/2.,0.},{-sqrt((3.+2.*sqrt(6./5.))/7.)/2.,
							 -sqrt((3.-2.*sqrt(6./5.))/7.)/2.,sqrt((3.-2.*sqrt(6./5.))/7.)/2.,sqrt((3.+2.*sqrt(6./5.))/7.)/2.}};

// wt[mp][.]: quadrature weights matching xp[mp][.] (sum to 1 over the cell).
const double wt[4][4]={{1.,0.,0.,0.},{1./2.,1./2.,0.,0.},{5./18.,4./9.,5./18.,0.},
		 {(18.-sqrt(30.))/72.,(18.+sqrt(30.))/72.,(18.+sqrt(30.))/72.,(18.-sqrt(30.))/72.}};

// glp/glw: fixed 5-point Gauss-Legendre rule on [-1/2,1/2], used in fi()
// for the electric-field coupling term (exact regardless of mp, since the
// integrand there is a product of two DG polynomials times a field term).
const double glp[5] = {-sqrt(5.+2.*sqrt(10./7.))/6.,-sqrt(5.-2.*sqrt(10./7.))/6.,0.,
		 sqrt(5.-2.*sqrt(10./7.))/6., sqrt(5.+2.*sqrt(10./7.))/6.};

const double glw[5] = {(322.-13.*sqrt(70.))/1800.,(322.+13.*sqrt(70.))/1800.,64./225.,
		       (322.+13.*sqrt(70.))/1800.,(322.-13.*sqrt(70.))/1800.};

// ai[m]: inverse of the (diagonal) mass matrix for the non-normalized
// Legendre-type basis pn(.,m) used on each cell, i.e. 1/int pn(x,m)^2 dx.
const double ai[4] = {1.,12.,	180., 2800.};

// a0..a4[m][mm]: cell-local mass/flux matrices for the DG basis pn(.,m),
// used only once, in PoissonLDG_1D::getA(), to assemble the Poisson
// block-tridiagonal system (see getA() for their exact role in the
// diagonal/off-diagonal blocks).
const double a0[4][4] = {{0.,0.,0.,0.},{1.,0.,0.,0.},{0.,1./6.,0.,0.,},{1./10.,0.,1./60.,0.}};

const double a1[4][4] = {{1.,1./2.,1./6.,1./20.},{1./2.,1./4.,1./12.,1./40.},{1./6.,1./12.,1./36.,1./120.},
			 {1./20.,1./40.,1./120.,1./400.}};

const double a2[4][4] = {{1.,-1./2.,1./6.,-1./20.},{1./2.,-1./4.,1./12.,-1./40.},{1./6.,-1./12.,1./36.,-1./120.},
			 {1./20.,-1./40.,1./120.,-1./400.}};

const double a3[4][4] = {{1.,1./2.,1./6.,1./20.},{-1./2.,-1./4.,-1./12.,-1./40.},{1./6.,1./12.,1./36.,1./120.},
			 {-1./20.,-1./40.,-1./120.,-1./400.}};

const double a4[4][4] = {{1.,-1./2.,1./6.,-1./20.},{-1./2.,1./4.,-1./12.,1./40.},{1./6.,-1./12.,1./36.,-1./120.},
			 {-1./20.,1./40.,-1./120.,1./400.}};

#endif
