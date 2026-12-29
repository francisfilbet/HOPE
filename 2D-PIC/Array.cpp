//******************************************************************
/*!
 * \file Array.cpp
 * \brief Tools for arrays : vector and matrix
 * \author Francis FILBET
 * \version 0.1
 * \date 04/12/2008
 */
//******************************************************************

#include "Array.hpp"

#define ARRAY_END 1
#define FREE_ARG char*
using namespace std;

void nrerror(string error_text)
{
  fprintf(stderr," ARRAY : run-time error...\n");
  fprintf(stderr,"%s\n",error_text.c_str());
  fprintf(stderr,"...now exiting to system...\n");
  exit(1);
}

//--------------------------------------------------------//
//                      ALLOCATION                        // 
//--------------------------------------------------------//

// allocate a float vector with subscript range v[nl..nh] 
//---------------------------------------------------------
float *fvector(long nl, long nh)
{
  float *v;

  v = (float *)malloc((size_t) ((nh-nl+1+ARRAY_END)*sizeof(float)));
  if (!v) nrerror("a");
  return v-nl+ARRAY_END;
}


// allocate an int vector with subscript range v[nl..nh] 
//--------------------------------------------------------

int *ivector(long nl, long nh)
{
  int *v;
  
  v=(int *)malloc((size_t) ((nh-nl+1+ARRAY_END)*sizeof(int)));
  if (!v) nrerror("allocation failure in ivector()");
  return v-nl+ARRAY_END;
}

// allocate a double vector with subscript range v[nl..nh] 
//----------------------------------------------------------

double *dvector(long nl, long nh)
{
  double *v;
  
  v = (double *)malloc((size_t) ((nh-nl+1+ARRAY_END)*sizeof(double)));
  if (!v) nrerror("allocation failure in dvector()");
  return v-nl+ARRAY_END;
}


// allocate a float matrix with subscript range m[nrl..nrh][ncl..nch] 
//---------------------------------------------------------------------

float **matrix(long nrl, long nrh, long ncl, long nch)
{
  long i, nrow=nrh-nrl+1,ncol=nch-ncl+1;
  float **m;

  // allocate pointers to rows 
 
  m = (float **) malloc((size_t)((nrow+ARRAY_END)*sizeof(float*)));
  if (!m) nrerror("allocation failure 1 in matrix()");
  m += ARRAY_END;
  m -= nrl;

  // allocate rows and set pointers to them 
  
  m[nrl]=(float *) malloc((size_t)((nrow*ncol+ARRAY_END)*sizeof(float)));
  if (!m[nrl]) nrerror("allocation failure 2 in matrix()");
  m[nrl] += ARRAY_END;
  m[nrl] -= ncl;
  
  for(i=nrl+1;i<=nrh;i++) m[i]=m[i-1]+ncol;

  // return pointer to array of pointers to rows 
  
  return m;
}

// allocate an int matrix with subscript range m[nrl..nrh][ncl..nch] 
//------------------------------------------------------------------

int **imatrix(long nrl, long nrh, long ncl, long nch)
{
  long i;
  long nrow = nrh-nrl+1;
  long ncol = nch-ncl+1;
  int **m;

  // allocate pointers to rows 
  
  m = (int **) malloc((size_t)((nrow+ARRAY_END)*sizeof(int*)));
  if (!m) nrerror("allocation failure 1 in matrix()");
  m += ARRAY_END;
  m -= nrl;
  // allocate rows and set pointers to them 
  m[nrl] = (int*) malloc((size_t)((nrow*ncol+ARRAY_END)*sizeof(int)));
  if (!m[nrl]) nrerror("allocation failure 2 in matrix()");
  m[nrl] += ARRAY_END;
  m[nrl] -= ncl;
  
  for ( i = nrl+1; i<= nrh; i++) {
    m[i] = m[i-1]+ncol;
  }
  // return pointer to array of pointers to rows 
  return m;
}

// allocate a double matrix with subscript range m[nrl..nrh][ncl..nch] 
//-----------------------------------------------------------------------

double **dmatrix(long nrl, long nrh, long ncl, long nch)
{
  long i; 
  long nrow = nrh-nrl+1;
  long ncol = nch-ncl+1;
  double **m;
  
  // allocate pointers to rows 
  
  m=(double **) malloc((size_t)((nrow+ARRAY_END)*sizeof(double*)));
  
  if (!m) nrerror("allocation failure 1 in matrix()");
  
  m += ARRAY_END;
  m -= nrl;
    
  m[nrl]=(double *) malloc((size_t)((nrow*ncol+ARRAY_END)*sizeof(double)));
  if (!m[nrl]) nrerror("allocation failure 2 in matrix()");
  
  m[nrl] += ARRAY_END;
  m[nrl] -= ncl;
  
  for(i = nrl+1; i <= nrh; i++) { 
    m[i] = m[i-1]+ncol;
  }
  
  return m;
}

// allocate a double 3D-matrix with subscript range m[nrl..nrh][nvl..nvh][ncl..nch]
//----------------------------------------------------------------------------------

double ***dmatrix3D(long nal, long nah, long nbl, long nbh, long ncl, long nch)
{
  long i,j;
  long na=nah-nal+1;
  long nb=nbh-nbl+1;
  long nc=nch-ncl+1;
  
  double ***m;
  
  m = (double ***)malloc((size_t) ((na)*sizeof(double**)));
  m -= nal;
  for (i = nal; i <= nah; i++) {
    m[i] = (double **)malloc((size_t) ((nb)*sizeof(double*)));
    m[i] -= nbl;
    
    for (j = nbl; j <= nbh; j++) {
      m[i][j]  = (double *)malloc((size_t) ((nc)*sizeof(double)));
      m[i][j] -= ncl;
      
    }}
  
  return m;
}

// allocate a double 4D-matrix with subscript range m[nal..nah][nbl..nbh][ncl..nch][ndl..ndh] 
//--------------------------------------------------------------------------------------------

double ****dmatrix4D(long nal, long nah, long nbl, long nbh, long ncl, long nch, long ndl, long ndh)
{
  long i,j,k;

  long na = nah-nal+1;
  long nb = nbh-nbl+1;
  long nc = nch-ncl+1;
  long nd = ndh-ndl+1;

  double ****m;
  
  m  = (double ****)malloc((size_t) ((na)*sizeof(double***)));
  m -=nal;
  for (i = nal; i <= nah; i++) {
    m[i]  = (double ***)malloc((size_t) ((nb)*sizeof(double**)));
    m[i] -= nbl;
    for (j = nbl; j <= nbh; j++) {
      m[i][j] = (double **)malloc((size_t) ((nc)*sizeof(double*)));
      m[i][j] -= ncl;
      for (k = ncl; k <= nch; k++) {
	m[i][j][k] = (double *)malloc((size_t) ((nd)*sizeof(double)));
	m[i][j][k] -= ndl;
      }}}
  
  return m;
}

// allocate a double 5D-matrix with subscript range m[nal..nah][nbl..nbh][ncl..nch][ndl..ndh][nel..neh] 
//------------------------------------------------------------------------------------------------------

double *****dmatrix5D(long nal, long nah, long nbl, long nbh, long ncl, long nch, long ndl, long ndh, long nel, long neh)
{
  long i,j,k,l;

  long na = nah-nal+1;
  long nb = nbh-nbl+1;
  long nc = nch-ncl+1;
  long nd = ndh-ndl+1;
  long ne = neh-nel+1;
  
  double *****m;
  
  m  = (double *****)malloc((size_t) ((na)*sizeof(double****)));
  m -=nal;
  
  for (i = nal; i <= nah; i++) {
    m[i]  = (double ****)malloc((size_t) ((nb)*sizeof(double***)));
    m[i] -= nbl;
    for (j = nbl; j <= nbh; j++) {
      m[i][j] = (double ***)malloc((size_t) ((nc)*sizeof(double**)));
      m[i][j] -= ncl;
      for (k = ncl; k <= nch; k++) {
	m[i][j][k] = (double**)malloc((size_t) ((nd)*sizeof(double*)));
	m[i][j][k] -= ndl;
	for (l = ndl; l <= ndh; l++) {
	  m[i][j][k][l] = (double*)malloc((size_t) ((ne)*sizeof(double)));
	  m[i][j][k][l] -= nel;
	}}}}
  
  return m;
}

//--------------------------------------------------------//
//                      DEALLOCATION                      // 
//--------------------------------------------------------//

// free a float vector allocated with vector() 
//-----------------------------------------------

void free_vector(float *v, long nl)
{
  free((FREE_ARG) (v+nl-ARRAY_END));
}

// free an int vector allocated with ivector() 
//----------------------------------------------

void free_ivector(int *v, long nl)
{
  free((FREE_ARG) (v+nl-ARRAY_END));
}

// free a double vector allocated with dvector() 
//-----------------------------------------------

void free_dvector(double *v, long nl)
{
  free((FREE_ARG) (v+nl-ARRAY_END));
}

// free a float matrix allocated by matrix() 
//----------------------------------------------

void free_matrix(float **m, long nrl, long ncl)
{
  free((FREE_ARG) (m[nrl]+ncl-ARRAY_END));
  free((FREE_ARG) (m+nrl-ARRAY_END));
}

// free an int matrix allocated by imatrix() 
//--------------------------------------------

void free_imatrix(int **m, long nrl, long ncl)
{
  free((FREE_ARG) (m[nrl]+ncl-ARRAY_END));
  free((FREE_ARG) (m+nrl-ARRAY_END));
}

// free a double matrix allocated by dmatrix() 
//----------------------------------------------

void free_dmatrix(double **m, long nrl, long ncl)
{
  free((FREE_ARG) (m[nrl]+ncl-ARRAY_END));
  free((FREE_ARG) (m+nrl-ARRAY_END));
}


// deallocate a double 3D-matrix with subscript range m[nrl..nrh][nvl..nvh][ncl..nch]
//-----------------------------------------------------------------------

void free_dmatrix3D(double ***m, long nal, long nah, long nbl, long nbh, long ncl)
{
  long i,j;

  for (i = nal; i <= nah; i++) {     
    for (j = nbl; j <= nbh; j++) {  	 	  
      free(m[i][j]+ncl);	  
    }}

  for (i=nal; i<=nah; i++) {          	 	  
    free(m[i]+nbl);	    	
  }
  free(m+nal);
  return;
}

// deallocate a double 4D-matrix with subscript range m[nal..nah][nbl..nbh][ncl..nch][ndl..ndh] 
//-----------------------------------------------------------------------------------------------

void free_dmatrix4D(double ****m, long nal, long nah, long nbl, long nbh, long ncl, long nch, long ndl)
{
  long i,j,k ;
  
  for (i = nal; i <= nah; i++) {     
    for (j = nbl; j <= nbh; j++) {  	 
      for (k = ncl; k <= nch; k++) {
	free(m[i][j][k]+ndl);
      }}}

  for (i = nal; i <= nah; i++) {     
    for (j = nbl; j <= nbh; j++) {  	 	  
      free(m[i][j]+ncl);	  
    }}

  for (i=nal; i<=nah; i++) {          	 	  
    free(m[i]+nbl);	    	
  }
  free(m+nal);
  return;
}

// deallocate a double 5D-matrix with subscript range m[nal..nah][nbl..nbh][ncl..nch][ndl..ndh][nel..neh] 
//-------------------------------------------------------------------------------------------------------

void free_dmatrix5D(double *****m, long nal, long nah, long nbl, long nbh, long ncl, long nch, long ndl, long ndh, long nel)
{
  long i,j,k,l;
  
  for (i = nal; i <= nah; i++) {     
    for (j = nbl; j <= nbh; j++) {  	 
      for (k = ncl; k <= nch; k++) {
	for (l = ndl; l <= ndh; l++) {
	  free(m[i][j][k][l]+nel);
	}}}}
  
  for (i = nal; i <= nah; i++) {     
    for (j = nbl; j <= nbh; j++) {  	 
      for (k = ncl; k <= nch; k++) {
	free(m[i][j][k]+ndl);
      }}}
  
  for (i = nal; i <= nah; i++) {     
    for (j = nbl; j <= nbh; j++) {  	 	  
      free(m[i][j]+ncl);	  
    }}
  
  for (i=nal; i<=nah; i++) {          	 	  
    free(m[i]+nbl);	    	
  }
  free(m+nal);
  return;
}

//-------------------------------------------------------------------------//
//                               FFTW                                      //
//-------------------------------------------------------------------------//

// allocate a fftw_complex vector with subscript range v[nl..nh] 
//---------------------------------------------------------------------

fftw_complex *fftw_cvector(long nl, long nh)
{
  fftw_complex *v;
  
  v=(fftw_complex *)malloc((size_t) ((nh-nl+1+ARRAY_END)*sizeof(fftw_complex)));
  if (!v) nrerror("allocation failure in fftw_cvector()");
  return v-nl+ARRAY_END;
}


// allocate a fftw_complex matrix with subscript range m[nrl..nrh][ncl..nch] 
//--------------------------------------------------------------------------

fftw_complex **fftw_cmatrix(long nrl, long nrh, long ncl, long nch)
{
  long i, nrow=nrh-nrl+1,ncol=nch-ncl+1;
  fftw_complex **m;
  
  // allocate pointers to rows 
  m = (fftw_complex **) malloc((size_t)((nrow+ARRAY_END)*sizeof(fftw_complex*)));
  
  if (!m) nrerror("allocation failure 1 in fftw_cmatrix()");
  
  m += ARRAY_END;
  m -= nrl;
  
  // allocate rows and set pointers to them 
  
  m[nrl]=(fftw_complex *) malloc((size_t)((nrow*ncol+ARRAY_END)*sizeof(fftw_complex)));
  
  if (!m[nrl]) nrerror("allocation failure 2 in fftw_cmatrix()");
  
  m[nrl] += ARRAY_END;
  m[nrl] -= ncl;
  
  for(i = nrl+1; i <= nrh; i++) {
    m[i] = m[i-1]+ncol;
  }
  // return pointer to array of pointers to rows 
  return m;
}

// free an fftw_complex matrix allocated by imatrix() 
//----------------------------------------------------

void free_fftw_cmatrix(fftw_complex **m, long nrl, long ncl)
{
  free((FREE_ARG) (m[nrl]+ncl-ARRAY_END));
  free((FREE_ARG) (m+nrl-ARRAY_END));
}

// free a fftw_complex vector allocated with dvector() 
//-----------------------------------------------------

void free_fftw_cvector(fftw_complex *v, long nl)
{
  free((FREE_ARG) (v+nl-ARRAY_END));
}

