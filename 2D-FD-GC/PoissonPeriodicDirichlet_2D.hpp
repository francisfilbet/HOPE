#ifndef POISSONPERIODICDIRICHLET_2D_HPP_
#define POISSONPERIODICDIRICHLET_2D_HPP_
 
//******************************************************************
/*!
 * \file PoissonPeriodicDirichlet_2D.hpp
 * \brief PoissonPeriodicDirichlet_2D solver
 * \author Francis FILBET
 * \version 0.1
 * \date 27/01/2012
 */
//******************************************************************

#include "Array.hpp"
#include "Mesh.hpp"

#define SWAP(a,b) tempr=(a);(a)=(b);(b)=tempr

/*! \class PoissonPeriodicDirichlet_2D
 * \brief PoissonPeriodicDirichlet_2D solver
 *  
 */

class PoissonPeriodicDirichlet_2D {

public:

  //******************************************************************
  /*!
   * \brief Constructor
   * \param msh link on the mesh
   *
   */
  PoissonPeriodicDirichlet_2D(Mesh* msh) : _msh(msh) 
  {
    
    X = _msh->X(); 
    Y = _msh->Y();
    
    _n1 = _msh->nx()-1; 
    _n2 = _msh->ny()-1;
    
    if ( (_n1%2 != 0)||(_n2%2 != 0) ) {
      cout <<"In PoissonPeriodicDirichlet we require that (nx,ny)=(2^q+1,2^p+1), with two integres p and q. \n";
      return;
    } 

    dx = X[1]-X[0];   
    dy = Y[1]-Y[0]; 
    
    _tabX     = dmatrix(0,_n2-1,1,2*_n1);
   
    _tabY1    = dmatrix(0,_n1/2,1,_n2);
    _tabY2    = dmatrix(0,_n1/2,1,_n2);
    _tabY3    = dmatrix(0,_n1/2,1,_n2);
    _tabY4    = dmatrix(0,_n1/2,1,_n2);

    _rhohat = dmatrix(0,2*_n1+1,0,_n2-1);   
    
    int id;
    MPI_Comm_rank (MPI_COMM_WORLD,&id);
    if ( id == 0 ) {
      cout << " - Construction of a linear Poisson solver            " << endl;
      cout << "-------------------------------------------------------------------------------------\n";
    }
  }
  
  //******************************************************************
  /*!
   * \brief Destructor
   *
   */
  ~PoissonPeriodicDirichlet_2D()
  { 
    free_dmatrix(_tabX,0,1);
    free_dmatrix(_tabY1,0,1);
    free_dmatrix(_tabY2,0,1);
    free_dmatrix(_tabY3,0,1);
    free_dmatrix(_tabY4,0,1);
    free_dmatrix(_rhohat,0,0);
  }
 
  //******************************************************************
  /*!
   * \brief Calculate the potential
   * \param rho0 density 
   * \param phi potential
   *
   */
  void poisson_2D(double** rho, double**phi) 
  {
    // step 1 : forward fourier transform in x
    //--------------------------------------------------
#pragma omp parallel for num_threads(numberofthreads)  
    for ( int iy = 0; iy < _n2; iy++) { 
      for ( int ix = 0; ix < _n1; ix++) {
	_tabX[iy][2*ix+1]   = rho[ix][iy];
      	_tabX[iy][2*ix+2]   = 0.;
      }
      
      FFT(_tabX[iy],_n1,+1);

      for ( int ix = 0; ix < 2*_n1; ix++) {
	_rhohat[ix][iy]   = _tabX[iy][ix+1];
      }
    }

    
    // step 2 : solve a sequence of 1d Poisson equation in y
    //------------------------------------------------------------
    double Lx = X[_n1]-X[0];
    double Ly = Y[_n2]-Y[0];
    double ky0 = _pi/Ly;
    double kx0 = 2*_pi/Lx;
    double kx,ky,k2;
    

#pragma omp parallel for private (kx,ky,k2)num_threads(numberofthreads)  
    for ( int ix = 0; ix <= _n1/2; ix++) {
      kx  = ix*kx0;
 
      for ( int iy = 0; iy < _n2; iy++) {
	_tabY1[ix][iy+1]   = _rhohat[2*ix][iy];	
	_tabY2[ix][iy+1]   = _rhohat[2*ix+1][iy];	
	_tabY3[ix][iy+1]   = _rhohat[2*_n1-2*ix][iy];	
	_tabY4[ix][iy+1]   = _rhohat[2*_n1-2*ix+1][iy];
      }
      
      SINFFT(_tabY1[ix],_n2);
      SINFFT(_tabY2[ix],_n2);
      SINFFT(_tabY3[ix],_n2);
      SINFFT(_tabY4[ix],_n2);

      for ( int iy = 0; iy < _n2; iy++) {
	ky = iy*ky0;
	k2 = ky*ky+kx*kx;

	if ( k2 > 1.E-12 ) {
	  _tabY1[ix][iy+1]    = _tabY1[ix][iy+1]/(ky*ky + kx*kx); 
	  _tabY2[ix][iy+1]    = _tabY2[ix][iy+1]/(ky*ky + kx*kx); 
	  _tabY3[ix][iy+1]    = _tabY3[ix][iy+1]/(ky*ky + kx*kx); 
	  _tabY4[ix][iy+1]    = _tabY4[ix][iy+1]/(ky*ky + kx*kx); 
	}
	else {
	  _tabY1[ix][iy+1]    = 0.;
	  _tabY2[ix][iy+1]    = 0.; 
	  _tabY3[ix][iy+1]    = 0.; 
	  _tabY4[ix][iy+1]    = 0.;
	}
      }
   
      SINFFT(_tabY1[ix],_n2);
      SINFFT(_tabY2[ix],_n2);
      SINFFT(_tabY3[ix],_n2);
      SINFFT(_tabY4[ix],_n2);

      for ( int iy = 0; iy < _n2; iy++) {
	_rhohat[2*ix][iy]         = 2*_tabY1[ix][iy+1]/_n2;
	_rhohat[2*ix+1][iy]       = 2*_tabY2[ix][iy+1]/_n2;
	_rhohat[2*_n1-2*ix][iy]   = 2*_tabY3[ix][iy+1]/_n2;
	_rhohat[2*_n1-2*ix+1][iy] = 2*_tabY4[ix][iy+1]/_n2;
      }
    }
    
    // step 3 : inverse transform
    //--------------------------------------------------
#pragma omp parallel for num_threads(numberofthreads)  
    for ( int iy = 0; iy < _n2; iy++) {
  
      for ( int ix = 0; ix < 2*_n1; ix++) {
	_tabX[iy][ix+1]   = _rhohat[ix][iy];
      }
      
      FFT(_tabX[iy],_n1,-1);
      
#pragma omp parallel for num_threads(numberofthreads)  
      for ( int ix = 0; ix < _n1; ix++) {
	_rhohat[ix][iy]   = _tabX[iy][2*ix+1]/_n1;
      }
    }
    
    // compute phi
#pragma omp parallel for num_threads(numberofthreads)  
    for ( int ix = 0; ix < _n1; ix++) {    
      for ( int iy = 0; iy < _n2; iy++) {
	phi[ix][iy]     = _rhohat[ix][iy];
      }}
    
    // step 4 : boundary conditions
    //--------------------------------------------------
#pragma omp parallel for num_threads(numberofthreads)     
    for ( int iy = 0; iy < _n2; iy++) {
      phi[_n1][iy]   =  phi[0][iy];
      
      for ( int ix = 1; ix <= md+2; ix++) {
	phi[-ix][iy]     =  phi[_n1-ix][iy];
 	phi[_n1+ix][iy]  =  phi[ix][iy];
      }
    }
    
#pragma omp parallel for num_threads(numberofthreads)  
    for ( int ix = -md-2; ix <= _n1+md+2; ix++) {  
      for ( int iy = 1; iy <= md+2; iy++) {
	phi[ix][-iy]      =  0.;
	phi[ix][_n2+iy]   =  0.;
      }}
    return;
  }
  
 private:

   void SINFFT(double *y, int n)
   {    
     int j,_n2=n+2;
     float sum,y1,y2;
     double theta,wi=0.0,wr=1.0,wpi,wpr,wtemp;

     theta=3.14159265358979/(double) n;
     wtemp=sin(0.5*theta);
     wpr = -2.0*wtemp*wtemp;
     wpi=sin(theta);
     y[1]=0.0;
     
     for (j=2;j<=(n>>1)+1;j++) {
       wr=(wtemp=wr)*wpr-wi*wpi+wr;
       wi=wi*wpr+wtemp*wpi+wi;
       y1=wi*(y[j]+y[_n2-j]);
       y2=0.5*(y[j]-y[_n2-j]);
       y[j]=y1+y2;
       y[_n2-j]=y1-y2;
     }

     RFFT(y,n,1);

     y[1]*=0.5;
     sum=y[2]=0.0;

     for (j=1;j<=n-1;j+=2) {
       sum += y[j];
       y[j]=y[j+1];
       y[j+1]=sum;
     }
   }


   void RFFT(double *data, unsigned long n, int isign)
   {  
     unsigned long i,i1,i2,i3,i4,np3;
     double c1=0.5,c2,h1r,h1i,h2r,h2i;
     double wr,wi,wpr,wpi,wtemp,theta;

     theta=3.141592653589793/(double) (n>>1);

     if (isign == 1)  {
       c2 = -0.5;
       FFT(data,n>>1,1); } 
     else  {
       c2=0.5;
       theta = -theta;
     }

     wtemp =  sin(0.5*theta);
     wpr   =  -2.0*wtemp*wtemp;
     wpi   =  sin(theta);
     wr    =  1.0+wpr;
     wi    =  wpi;
     np3   =  n+3;

     for (i = 2; i <= (n>>2); i++)  {

       i4         =   1 + (i3=np3-(i2=1+(i1=i+i-1)));
       h1r        =   c1*(data[i1]  + data[i3]);
       h1i        =   c1*(data[i2]  - data[i4]);
       h2r        =   -c2*(data[i2] + data[i4]);
       h2i        =   c2*(data[i1]  - data[i3]);
       data[i1]   =   h1r + wr*h2r - wi*h2i;
       data[i2]   =   h1i + wr*h2i + wi*h2r;
       data[i3]   =   h1r - wr*h2r + wi*h2i;
       data[i4]   =  -h1i + wr*h2i + wi*h2r;
       wr         =   (wtemp=wr)*wpr - wi*wpi + wr;
       wi         =   wi*wpr      + wtemp*wpi + wi;
     }

     if (isign == 1)  {
       data[1] = (h1r=data[1])+data[2];
       data[2] = h1r-data[2];
     } 
     else {
       data[1] = c1*((h1r=data[1]) + data[2]);
       data[2] = c1*(h1r-data[2]);

       FFT(data,n>>1,-1);
     }
   }

  void FFT(double *tab, unsigned long nn, int isign)
  {
    int mmax,istep;
    double wtemp,wr,wpr,wpi,wi,theta;
    double tempr,tempi;
    
    int n = nn << 1;
    int j = 1;
    int m;

    for ( int i = 1; i < n; i+= 2 )  {
      if (j > i) {
	swap(tab[j],tab[i]);
	swap(tab[j+1],tab[i+1]);
      }
      
      m = nn;
      while (m >= 2 && j > m) {
	j -= m;
	m >>= 1;
      }
      j += m;
    }
    
    mmax=2;
    
    while ( n > mmax ) {
      
      istep = mmax << 1;
      theta = isign*(6.28318530717959/mmax);
      
      wtemp = sin(0.5*theta);
      
      wpr  = -2.0*wtemp*wtemp;
      wpi  = sin(theta); 
      wr   = 1.0; 
      wi   = 0.0;
      
      for (m = 1; m < mmax; m += 2) {
	for (int i = m; i <= n; i += istep) {
	  
	  j = i+mmax;
	  
	  tempr    = wr*tab[j]   - wi*tab[j+1];
	  tempi    = wr*tab[j+1] + wi*tab[j];
	 
	  tab[j]    = tab[i]   - tempr;
	  tab[j+1]  = tab[i+1] - tempi;
	  tab[i]   += tempr;
	  tab[i+1] += tempi;
	}
	
	wr = (wtemp=wr)*wpr - wi*wpi + wr;
	wi = wi*wpr + wtemp*wpi + wi;
      }
      mmax = istep;
    }
  }
  
  //******************************************************************

  Mesh* _msh;

  double *X;
  double *Y;

  int _n1;
  int _n2;

  double dx;
  double dy;

  double **_tabX;

  double **_tabY1;
  double **_tabY2;
  double **_tabY3;
  double **_tabY4;
  double **_rhohat;

};

#undef SWAP

#endif
