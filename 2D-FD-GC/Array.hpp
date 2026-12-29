#ifndef _ARRAYS_HPP_
#define _ARRAYS_HPP_

//******************************************************************
/*!
 * \file Array.hpp
 * \brief Tools for arrays : vector and matrix
 * \author Francis FILBET
 * \version 0.1
 * \date 04/12/08
 */
//******************************************************************

#include "Config.hpp"

// vector

float *fvector(long nl, long nh);

int   *ivector(long nl, long nh);

double *dvector(long nl, long nh);

// matrix

float  **matrix(long nrl, long nrh, long ncl, long nch);

double **dmatrix(long nrl, long nrh, long ncl, long nch);

int    **imatrix(long nrl, long nrh, long ncl, long nch);

// tensor 3D

double ***dmatrix3D(long nal, long nah, long nbl, long nbh, long ncl, long nch);

// tensor 4D 

double ****dmatrix4D(long nrl, long nrh, long nvl, long nvh, long ncl, long nch, long nul, long nuh);

// tensor 5D

double *****dmatrix5D(long nrl, long nrh,long nsl, long nsh, long nvl, long nvh, long ncl, long nch, long nul, long nuh);

// free_vector

void free_vector(float *v, long nl);

void free_ivector(int *v, long nl);

void free_dvector(double *v, long nl);

// free_matrix

void free_matrix(float **m, long nrl, long ncl);

void free_dmatrix(double **m, long nrl, long ncl);

void free_imatrix(int **m, long nrl, long ncl);

// free_tensor3D

void free_dmatrix3D(double ***m, long nal, long nah, long nbl, long nbh, long ncl);

// free_tensor4D

void free_dmatrix4D(double ****m, long nal, long nah, long nbl, long nbh, long ncl, long nch, long ndl);

// free_tensor5D

void free_dmatrix5D(double *****m, long nal, long nah, long nbl, long nbh, long ncl, long nch, long ndl, long ndh, long nel, long neh);

// allocation for FFTW

fftw_complex *fftw_cvector(long nl, long nh);

fftw_complex **fftw_cmatrix(long nrl, long nrh, long ncl, long nch);

void free_fftw_cvector(fftw_complex *v, long nl, long nh);

void free_fftw_cmatrix(fftw_complex **m, long nrl, long nrh, long ncl, long nch);


#endif /* _ARRAYS_H_ */
