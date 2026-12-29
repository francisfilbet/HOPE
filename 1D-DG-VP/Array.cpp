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
 
// included files 
#include "Array.hpp"

#define ARRAY_END 1
#define FREE_ARG char*

void nrerror(string error_text)
{
  fprintf(stderr," ARRAY : run-time error...\n");
  fprintf(stderr,"%s\n",error_text.c_str());
  fprintf(stderr,"...now exiting to system...\n");
  exit(1);
}

// allocate a float vector with subscript range v[nl..nh] 
//---------------------------------------------------------
float *fvector(long nl, long nh)
{
  float *v;

  v=(float *)malloc((size_t) ((nh-nl+1+ARRAY_END)*sizeof(float)));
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
  
  v=(double *)malloc((size_t) ((nh-nl+1+ARRAY_END)*sizeof(double)));
  if (!v) nrerror("allocation failure in dvector()");
  return v-nl+ARRAY_END;
}

// allocate a fftw_complex vector with subscript range v[nl..nh] 
//---------------------------------------------------------------------

fftw_complex *fftw_cvector(long nl, long nh)
{
	fftw_complex *v;

	v = (fftw_complex *) fftw_malloc(sizeof(fftw_complex)*(nh-nl+1+ARRAY_END));
	
	if (!v) nrerror("allocation failure in fftw_cvector()");
	return v-nl+ARRAY_END;
}

// allocate a float matrix with subscript range m[nrl..nrh][ncl..nch] 
//---------------------------------------------------------------------

float **matrix(long nrl, long nrh, long ncl, long nch)
{
  long i, nrow=nrh-nrl+1,ncol=nch-ncl+1;
  float **m;

  // allocate pointers to rows 
 
  m=(float **) malloc((size_t)((nrow+ARRAY_END)*sizeof(float*)));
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

// allocate a double matrix with subscript range m[nrl..nrh][ncl..nch] 
//-----------------------------------------------------------------------

double **dmatrix(long nrl, long nrh, long ncl, long nch)
{
  long i, nrow=nrh-nrl+1,ncol=nch-ncl+1;
  double **m;
  
  // allocate pointers to rows 

  m=(double **) malloc((size_t)((nrow+ARRAY_END)*sizeof(double*)));
  if (!m) nrerror("allocation failure 1 in matrix()");
  m += ARRAY_END;
  m -= nrl;
  
  // allocate rows and set pointers to them 
  
  m[nrl]=(double *) malloc((size_t)((nrow*ncol+ARRAY_END)*sizeof(double)));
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
  long i, nrow=nrh-nrl+1,ncol=nch-ncl+1;
  int **m;

  // allocate pointers to rows 
  
  m=(int **) malloc((size_t)((nrow+ARRAY_END)*sizeof(int*)));
  if (!m) nrerror("allocation failure 1 in matrix()");
  m += ARRAY_END;
  m -= nrl;
  
  
  // allocate rows and set pointers to them 
  
  m[nrl]=(int *) malloc((size_t)((nrow*ncol+ARRAY_END)*sizeof(int)));
  if (!m[nrl]) nrerror("allocation failure 2 in matrix()");
  m[nrl] += ARRAY_END;
  m[nrl] -= ncl;
  
  for(i=nrl+1;i<=nrh;i++) m[i]=m[i-1]+ncol;
  
  // return pointer to array of pointers to rows 
  
  return m;
}


// allocate a float 3tensor with range t[nrl..nrh][ncl..nch][ndl..ndh] 
//--------------------------------------------------------------------------

double ***dtensor(long nrl, long nrh, long ncl, long nch, long ndl, long ndh)
{
  long i,j,nrow=nrh-nrl+1,ncol=nch-ncl+1,ndep=ndh-ndl+1;
  double ***t;
  
  // allocate pointers to pointers to rows 
  
  t=(double ***) malloc((size_t)((nrow+1)*sizeof(double**)));
  if (!t) nrerror("allocation failure 1 in dtensor()");
  t += 1;
  t -= nrl;

  // allocate pointers to rows and set pointers to them 
  
  t[nrl]=(double **) malloc((size_t)((nrow*ncol+1)*sizeof(double*)));
  if (!t[nrl]) nrerror("allocation failure 2 in dtensor()");
  t[nrl] += 1;
  t[nrl] -= ncl;

  // allocate rows and set pointers to them 
  
  t[nrl][ncl]=(double *) malloc((size_t)((nrow*ncol*ndep+1)*sizeof(double)));
  if (!t[nrl][ncl]) nrerror("allocation failure 3 in dtensor()");
  t[nrl][ncl] += 1;
  t[nrl][ncl] -= ndl;

  for(j=ncl+1;j<=nch;j++) t[nrl][j]=t[nrl][j-1]+ndep;
  for(i=nrl+1;i<=nrh;i++) {
    t[i]=t[i-1]+ncol;
    t[i][ncl]=t[i-1][ncl]+ncol*ndep;
    for(j=ncl+1;j<=nch;j++) t[i][j]=t[i][j-1]+ndep;
  }
  
  // return pointer to array of pointers to rows 
  
  return t;
}

// free a float vector allocated with vector() 
//-----------------------------------------------

void free_vector(float *v, long nl, long nh)
{
  free((FREE_ARG) (v+nl-ARRAY_END));
}

// free an int vector allocated with ivector() 
//----------------------------------------------

void free_ivector(int *v, long nl, long nh)
{
  free((FREE_ARG) (v+nl-ARRAY_END));
}

// free a double vector allocated with dvector() 
//-----------------------------------------------

void free_dvector(double *v, long nl, long nh)
{
  free((FREE_ARG) (v+nl-ARRAY_END));
}

// free a fftw_complex vector allocated with dvector() 
//-----------------------------------------------

void free_fftw_cvector(fftw_complex *v, long nl, long nh)

{
	free((FREE_ARG) (v+nl-ARRAY_END));
}
// free a float matrix allocated by matrix() 
//--------------------------------------------

void free_matrix(float **m, long nrl, long nrh, long ncl, long nch)
{
  free((FREE_ARG) (m[nrl]+ncl-ARRAY_END));
  free((FREE_ARG) (m+nrl-ARRAY_END));
}

// free a double matrix allocated by dmatrix() 
//----------------------------------------------

void free_dmatrix(double **m, long nrl, long nrh, long ncl, long nch)
{
  free((FREE_ARG) (m[nrl]+ncl-ARRAY_END));
  free((FREE_ARG) (m+nrl-ARRAY_END));
}

// free an int matrix allocated by imatrix() 
//--------------------------------------------

void free_imatrix(int **m, long nrl, long nrh, long ncl, long nch)
{
  free((FREE_ARG) (m[nrl]+ncl-ARRAY_END));
  free((FREE_ARG) (m+nrl-ARRAY_END));
}
