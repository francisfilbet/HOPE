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

#include "Config.hpp"

#ifndef _ARRAYS_H_
#define _ARRAYS_H_

// Numerical-Recipes-style manual allocators: each vector/matrix/tensor
// below is a *single* contiguous malloc'd block of data, addressed through
// a small table of row pointers so it can be indexed with negative and/or
// arbitrary lower bounds (e.g. dvector(-1,n) gives a valid v[-1]). This is
// what H_DG_1D uses for all its state arrays (_c0, _c1, _E, _phi, ...),
// since the DG scheme needs the "ghost" index -1 and nx for periodic BCs.
// Every alloc has a matching free_* below; free with the SAME bounds used
// to allocate.

static double dmaxarg1,dmaxarg2;
#define DMAX(a,b) (dmaxarg1=(a),dmaxarg2=(b),(dmaxarg1) > (dmaxarg2) ?\
        (dmaxarg1) : (dmaxarg2))

// vector

float *fvector(long nl, long nh);

int *ivector(long nl, long nh);

double *dvector(long nl, long nh);

fftw_complex *fftw_cvector(long nl, long nh);

// matrix

float **matrix(long nrl, long nrh, long ncl, long nch);

double **dmatrix(long nrl, long nrh, long ncl, long nch);

int **imatrix(long nrl, long nrh, long ncl, long nch);

fftw_complex **fftw_cmatrix(long nrl, long nrh, long ncl, long nch);

double ***dtensor(long nrl, long nrh, long ncl, long nch, long ntl, long nth);

// free_vector

void free_vector(float *v, long nl, long nh);

void free_ivector(int *v, long nl, long nh);

void free_dvector(double *v, long nl, long nh);

void free_fftw_cvector(fftw_complex *v, long nl, long nh);

// free_matrix

void free_matrix(float **m, long nrl, long nrh, long ncl, long nch);

void free_dmatrix(double **m, long nrl, long nrh, long ncl, long nch);

void free_imatrix(int **m, long nrl, long nrh, long ncl, long nch);

void free_fftw_cmatrix(fftw_complex **m, long nrl, long nrh, long ncl, long nch);

#endif /* _ARRAYS_H_ */
