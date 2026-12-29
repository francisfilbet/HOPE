#ifndef GHOSTPOINT2D_HPP_
#define GHOSTPOINT2D_HPP_
 
//******************************************************************
/*!
 * \file GhostPoint2D.hpp
 * \brief Ghost Point type
 * \author Francis FILBET
 * \version 0.1
 * \date 27/01/2012
 */
//******************************************************************

#define MAX(a,b) ((a) > (b) ? a : b)

#include <cmath>
using namespace std;

#include "Parameter.hpp"
#include "Array.hpp"

/*! \def md
 * number of ghost points
 */
extern int md;

/*! \class GhostPoint2D
 * \brief 
 *  
 */
class GhostPoint2D {

public:

  //******************************************************************
  /*!
   * \brief Constructor
   * Do nothing
   */
  GhostPoint2D() {}

  //******************************************************************
  /*!
   * \brief Copy Constructor
   * \param gp ghost point to copy
   */
  GhostPoint2D(GhostPoint2D& gp) {
    this->operator=(gp);
  }

  //******************************************************************
  /*!
   * \brief Copy Constructor / Operator equal
   * \param gp ghost point to copy
   */
  GhostPoint2D& operator =(const GhostPoint2D& gp) {

    if (this != &gp) {
      ix = gp.ix;  
      iy = gp.iy;

      for ( int k = 0; k < 2; k++ )
	normal[k] = gp.normal[k];
      
      for ( int k = 0; k < 2; k++ )
	wall[k] = gp.wall[k];

      r = gp.r;
      
      for ( int k = 0; k < 2; k++ )
	mirror[k] = gp.mirror[k];
      
      wall_left  = gp.wall_left;
      wall_right = gp.wall_right;
      
      for ( int k = 0; k < 9; k++ )
	_X[k] = gp._X[k];
      
      for(int k = 0; k < 9; k++)
	_Y[k] = gp._Y[k];
      
      for(int k = 0; k < 9; k++)
	X_inter[k] = gp.X_inter[k];
      
      for(int k = 0; k < 9; k++)
	Y_inter[k] = gp.Y_inter[k];

      extrapolation_type = gp.extrapolation_type;
           
    }
    
    return (*this);
  }

  //******************************************************************
  /*!
   * \brief Accessor
   */
  int X(int i) { return _X[i];}
  int Y(int i) { return _Y[i];}
  
  //******************************************************************
  /*!
   * \brief Switch two ghost point
   * \param gp ghost point to switch with the current
   */
  void switch_gp(GhostPoint2D& gp) 
  {
    GhostPoint2D gtmp(gp);
    gp = (*this);
    (*this) = gtmp;
    
  }
  
  //******************************************************************
  /*!
   * \brief the normal vector 
   * \param X, Y coordinates
   */
  void normal_vect(double* X, double* Y) 
  {
    double ghostx = X[ix];
    double ghosty = Y[iy];
    double wallx  = wall[0];
    double wally  = wall[1];
    
    normal[0] = (wallx-ghostx)/sqrt(1.0e-12+pow(wallx-ghostx,2)+pow(wally-ghosty,2));
    normal[1] = (wally-ghosty)/sqrt(1.0e-12+pow(wallx-ghostx,2)+pow(wally-ghosty,2));
    normal_theta = Cart2Pol(normal[0], normal[1]);
  }
  
  //******************************************************************
  /*!
   * \brief the mirror point 
   * \param X, Y coordinates
   */
  void mirror_pt(double* X, double* Y) 
  {
    mirror[0] = 2.0* wall[0]-X[ix];
    mirror[1] = 2.0* wall[1]-Y[iy];
  }    
  
  //******************************************************************
  /*!
   * \brief Determine the interior points for extrapolation
   * \param nx, ny number of points in the grid
   * \param X, Y coordinates
   * \param points type of the points of the grid
   */
  void interior(int nx, int ny, double* X, double* Y, int** points) 
  {
    
    int ix0, iy0;
    double dx, dy;
    double normalx,normaly;
    int nn = MAX(nx,ny);
    int *points_line;
    points_line = ivector(-md,nn+md);
    
    dx = X[1] - X[0];
    dy = Y[1] - Y[0];
    
    //-----------------------------------------------------
    //normal
    normalx=normal[0];
    normaly=normal[1];
    //locate the cross point
    ix0 = floor((wall[0]-X[0])/dx);
    iy0 = floor((wall[1]-Y[0])/dy);
    
    if(fabs(dy/dx) <= fabs(normaly/(1.0e-12+normalx)))  //normal crosses row
      row_crossing(nx,normalx,normaly,iy0,X,Y,points_line,points);
    else  //normal crosses column
      column_crossing(ny,normalx,normaly,ix0,X,Y,points_line,points);

    free_ivector(points_line, -md);
    
  }

  //******************************************************************
  /*!
   * \brief Interpolation coefficients in 2D case
   * \param nx, ny number of points in the grid
   * \param X, Y coordinates
   */
  void Interpol_Coeff_2D(double *X, double *Y) 
  {
    
    double alpha[9], beta[3];

    //cross line
    Interpol_Coeff(x1, x2, x3, mirror, &beta[0], &beta[1], &beta[2]); 
    
    double d1[2],d2[2],d3[2];
    
    // first line
    d1[0] = X[_X[0]];
    d1[1] = Y[_Y[0]];
    d2[0] = X[_X[1]];
    d2[1] = Y[_Y[1]];
    d3[0] = X[_X[2]];
    d3[1] = Y[_Y[2]];
    Interpol_Coeff(d1, d2, d3, x1, &alpha[0], &alpha[1], &alpha[2]);  

    // second line
    d1[0] = X[_X[3]];
    d1[1] = Y[_Y[3]];
    d2[0] = X[_X[4]];
    d2[1] = Y[_Y[4]];
    d3[0] = X[_X[5]];
    d3[1] = Y[_Y[5]];
    Interpol_Coeff(d1, d2, d3, x2, &alpha[3], &alpha[4], &alpha[5]);

    // third line
    d1[0] = X[_X[6]];
    d1[1] = Y[_Y[6]];
    d2[0] = X[_X[7]];
    d2[1] = Y[_Y[7]];
    d3[0] = X[_X[8]];
    d3[1] = Y[_Y[8]];
    Interpol_Coeff(d1, d2, d3, x3, &alpha[6], &alpha[7], &alpha[8]);

    coeff[0] = alpha[0]*beta[0];
    coeff[1] = alpha[1]*beta[0];
    coeff[2] = alpha[2]*beta[0];
    coeff[3] = alpha[3]*beta[1];
    coeff[4] = alpha[4]*beta[1];
    coeff[5] = alpha[5]*beta[1];
    coeff[6] = alpha[6]*beta[2];
    coeff[7] = alpha[7]*beta[2];
    coeff[8] = alpha[8]*beta[2];
  }


  //******************************************************************
  /*!
   * \brief Interpolation coefficients for boundary in 2D case
   * \param nx, ny number of points in the grid
   * \param X, Y coordinates
   */
  void Interpol_Coeff_boundary_2D(double *X, double *Y) 
  {
    
    double alpha[9], beta[3];
    double d1[2],d2[2],d3[2];

    // cross line
    Interpol_Coeff(x1, x2, x3, wall, &beta[0], &beta[1], &beta[2]);
      
    // first line
    d1[0] = X[_X[0]];
    d1[1] = Y[_Y[0]];
    d2[0] = X[_X[1]];
    d2[1] = Y[_Y[1]];
    d3[0] = X[_X[2]];
    d3[1] = Y[_Y[2]];
    Interpol_Coeff(d1, d2, d3, x1, &alpha[0], &alpha[1], &alpha[2]);
      
    // second line
    d1[0] = X[_X[3]];
    d1[1] = Y[_Y[3]];
    d2[0] = X[_X[4]];
    d2[1] = Y[_Y[4]];
    d3[0] = X[_X[5]];
    d3[1] = Y[_Y[5]];
    Interpol_Coeff(d1, d2, d3, x2, &alpha[3], &alpha[4], &alpha[5]);
      
    // third line
    d1[0] = X[_X[6]];
    d1[1] = Y[_Y[6]];
    d2[0] = X[_X[7]];
    d2[1] = Y[_Y[7]];
    d3[0] = X[_X[8]];
    d3[1] = Y[_Y[8]];
    Interpol_Coeff(d1, d2, d3, x3, &alpha[6], &alpha[7], &alpha[8]);
      
    coeff_BC[0] = alpha[0]*beta[0];
    coeff_BC[1] = alpha[1]*beta[0];
    coeff_BC[2] = alpha[2]*beta[0];
    coeff_BC[3] = alpha[3]*beta[1];
    coeff_BC[4] = alpha[4]*beta[1];
    coeff_BC[5] = alpha[5]*beta[1];
    coeff_BC[6] = alpha[6]*beta[2];
    coeff_BC[7] = alpha[7]*beta[2];
    coeff_BC[8] = alpha[8]*beta[2];

  }

  //******************************************************************
  /*!
   * \brief Interpolation coefficients for point x_w+h in 2D case
   * \param nx, ny number of points in the grid
   * \param X, Y coordinates
   */
  void Interpol_Coeff_wph_2D(double *X, double *Y) 
  {
    
    double alpha[9], beta[3];
    double d1[2],d2[2],d3[2],xi[2];
    double cos_theta, sin_theta;
    double x1_hat, y1_hat;
    double x_cross, y_cross;
    double x_cross_hat, y_cross_hat;
    double h, dx, dy;
    
    dx = X[1] - X[0];
    dy = Y[1] - Y[0];
    h  = min(dx,dy);

    cos_theta = normal[0]; 
    sin_theta = normal[1]; 
   
    x_cross   = wall[0]; 
    y_cross   = wall[1];
    
    x_cross_hat = cos_theta*x_cross+sin_theta*y_cross; 
    y_cross_hat = -sin_theta*x_cross+cos_theta*y_cross;
    
    x1_hat = x_cross_hat+h;
    y1_hat = y_cross_hat;
    xi[0]  = cos_theta*x1_hat - sin_theta*y1_hat;
    xi[1]  = sin_theta*x1_hat + cos_theta*y1_hat;
    
    // cross line
    Interpol_Coeff(x1, x2, x3, xi, &beta[0], &beta[1], &beta[2]);
      
    // first line
    d1[0] = X[_X[0]];
    d1[1] = Y[_Y[0]];
    d2[0] = X[_X[1]];
    d2[1] = Y[_Y[1]];
    d3[0] = X[_X[2]];
    d3[1] = Y[_Y[2]];
    Interpol_Coeff(d1, d2, d3, x1, &alpha[0], &alpha[1], &alpha[2]);
      
    // second line
    d1[0] = X[_X[3]];
    d1[1] = Y[_Y[3]];
    d2[0] = X[_X[4]];
    d2[1] = Y[_Y[4]];
    d3[0] = X[_X[5]];
    d3[1] = Y[_Y[5]];
    Interpol_Coeff(d1, d2, d3, x2, &alpha[3], &alpha[4], &alpha[5]);
      
    // third line
    d1[0] = X[_X[6]];
    d1[1] = Y[_Y[6]];
    d2[0] = X[_X[7]];
    d2[1] = Y[_Y[7]];
    d3[0] = X[_X[8]];
    d3[1] = Y[_Y[8]];
    Interpol_Coeff(d1, d2, d3, x3, &alpha[6], &alpha[7], &alpha[8]);
      
    coeff_wph[0] = alpha[0]*beta[0];
    coeff_wph[1] = alpha[1]*beta[0];
    coeff_wph[2] = alpha[2]*beta[0];
    coeff_wph[3] = alpha[3]*beta[1];
    coeff_wph[4] = alpha[4]*beta[1];
    coeff_wph[5] = alpha[5]*beta[1];
    coeff_wph[6] = alpha[6]*beta[2];
    coeff_wph[7] = alpha[7]*beta[2];
    coeff_wph[8] = alpha[8]*beta[2];
    
  }

  //******************************************************************
  /*!
   * \brief Interpolation coefficients for point x_w+2h in 2D case
   * \param nx, ny number of points in the grid
   * \param X, Y coordinates
   */
  void Interpol_Coeff_wp2h_2D(double *X, double *Y) 
  {
    double alpha[9], beta[3];
    double d1[2],d2[2],d3[2],xi[2];
    double cos_theta, sin_theta;
    double x2_hat, y2_hat;
    double x_cross, y_cross;
    double x_cross_hat, y_cross_hat;
    double h, dx, dy;
    
    dx = X[1] - X[0];
    dy = Y[1] - Y[0];
    
    h  = min(dx,dy);

    cos_theta = normal[0]; 
    sin_theta = normal[1]; 
    
    x_cross = wall[0]; 
    y_cross = wall[1];
    
    x_cross_hat =  cos_theta*x_cross + sin_theta*y_cross; 
    y_cross_hat = -sin_theta*x_cross + cos_theta*y_cross;

    x2_hat = x_cross_hat+2*h;
    y2_hat = y_cross_hat;
   
    xi[0]  = cos_theta*x2_hat - sin_theta*y2_hat;
    xi[1]  = sin_theta*x2_hat + cos_theta*y2_hat;

    // cross line
    Interpol_Coeff(x1, x2, x3, xi, &beta[0], &beta[1], &beta[2]);
      
    // first line
    d1[0] = X[_X[0]];
    d1[1] = Y[_Y[0]];
    d2[0] = X[_X[1]];
    d2[1] = Y[_Y[1]];
    d3[0] = X[_X[2]];
    d3[1] = Y[_Y[2]];
    Interpol_Coeff(d1, d2, d3, x1, &alpha[0], &alpha[1], &alpha[2]);
      
    // second line
    d1[0] = X[_X[3]];
    d1[1] = Y[_Y[3]];
    d2[0] = X[_X[4]];
    d2[1] = Y[_Y[4]];
    d3[0] = X[_X[5]];
    d3[1] = Y[_Y[5]];
    Interpol_Coeff(d1, d2, d3, x2, &alpha[3], &alpha[4], &alpha[5]);
      
    // third line
    d1[0] = X[_X[6]];
    d1[1] = Y[_Y[6]];
    d2[0] = X[_X[7]];
    d2[1] = Y[_Y[7]];
    d3[0] = X[_X[8]];
    d3[1] = Y[_Y[8]];
    Interpol_Coeff(d1, d2, d3, x3, &alpha[6], &alpha[7], &alpha[8]);
      
    coeff_wp2h[0] = alpha[0]*beta[0];
    coeff_wp2h[1] = alpha[1]*beta[0];
    coeff_wp2h[2] = alpha[2]*beta[0];
    coeff_wp2h[3] = alpha[3]*beta[1];
    coeff_wp2h[4] = alpha[4]*beta[1];
    coeff_wp2h[5] = alpha[5]*beta[1];
    coeff_wp2h[6] = alpha[6]*beta[2];
    coeff_wp2h[7] = alpha[7]*beta[2];
    coeff_wp2h[8] = alpha[8]*beta[2];

  }

  //******************************************************************
  /*!
   * \brief Interpolation coefficients for point x_g in 2D case
   * \param nx, ny number of points in the grid
   * \param X, Y coordinates
   */
  void Interpol_Coeff_g_2D(double *X, double *Y) 
  {
    
    double beta[3];
    double d2[2],d3[2],xi[2];
    double cos_theta, sin_theta;
    double x1_hat, y1_hat, x2_hat, y2_hat;
    double x_cross, y_cross;
    double x_cross_hat, y_cross_hat;
    double h, dx, dy;
    dx = X[1] - X[0];
    dy = Y[1] - Y[0];
    h  = min(dx,dy);

    cos_theta = normal[0]; 
    sin_theta = normal[1];
 
    x_cross = wall[0]; 
    y_cross = wall[1];

    x_cross_hat =  cos_theta*x_cross + sin_theta*y_cross; 
    y_cross_hat = -sin_theta*x_cross + cos_theta*y_cross;
  
    x1_hat = x_cross_hat+h;
    y1_hat = y_cross_hat;
    x2_hat = x_cross_hat+2*h;
    y2_hat = y_cross_hat;

    // cross line
    d2[0] = cos_theta*x1_hat - sin_theta*y1_hat;
    d2[1] = sin_theta*x1_hat + cos_theta*y1_hat;
    d3[0] = cos_theta*x2_hat - sin_theta*y2_hat;
    d3[1] = sin_theta*x2_hat + cos_theta*y2_hat;
    xi[0] = X[ix];
    xi[1] = Y[iy];
    Interpol_Coeff(wall, d2, d3, xi, &beta[0], &beta[1], &beta[2]);
    
    coeff_g[0] = beta[0];
    coeff_g[1] = beta[1];
    coeff_g[2] = beta[2];

  }

  
  //******************************************************************
  // Those attributes have to be private at the end
  
  int ix ;	          /*!<  x index of position of ghost point*/
  int iy ;	          /*!<  y index  of position of ghost point*/ 
  double normal[2];       /*!<  the normal vector */
  double normal_theta;    /*!<  theta of normal vector between 0 and 2*pi*/
  double wall[2];         /*!<  the cross point on the wall */
  double r;               /*!<  cross point's position in the boundary */
  double mirror[2];       /*!<  the mirror point correspoing to ghost point */
  int wall_left;          /*!<  the left cross point on the wall */
  int wall_right;         /*!<  the right cross point on the wall */
  int _X[9];               /*!<  x-index of points for extrapolation*/
  int _Y[9];               /*!<  y-index of points for extrapolation*/  
  double coeff[9];        /*!<  interpolation coefficients for mirror point */
  double coeff_g[3];        /*!<  interpolation coefficients  */
  double coeff_BC[9];        /*!<  interpolation coefficients for boundary */
  double coeff_wph[9];        /*!<  interpolation coefficients for point x_w+h */
  double coeff_wp2h[9];        /*!<  interpolation coefficients for point x_w+2h */
  int X_inter[9];         /*!<  x of points for interpolation*/
  int Y_inter[9];         /*!<  y of points for interpolation*/
  double x1[2];           /*!<  three cross points     */
  double x2[2];
  double x3[3];
  int extrapolation_type; /*!<  0:q0, 1:q1, 2:q2  */
  

private:

  //******************************************************************
  /*!
   * \brief convert cartesian to polar
   * \param x, y cartesian coordinates
   */
  double Cart2Pol(double x, double y)
  {
    double theta;
    double pi =  atan(1.0)*4.0;
    
    if(x>0 && y>=0)
      theta = atan(y/x);
    else if(x>0 && y<0)
      theta = atan(y/x)+2.0*pi;
    else if(x<0)
      theta = atan(y/x)+pi;
    else if(x==0 && y>0)
      theta = pi/2.0;
    else
      theta = pi*1.5;
    return theta;
  }  

  //******************************************************************
  /*!
   * \brief select nearby points in a line
   * \param nx, X, points_lin, x input paramters
   * \param i1, i2, i3, flag output parameters (1: success, negative: failure)
   */
  void select_nearby_points(double *X, int *points_line, double x, int *i1, int *i2, int *i3) 
  {
    double dx = X[1] - X[0];
    int ix0;
    ix0 = floor((x-X[0])/dx);  
    
    // the first closest point
    if ( x-X[ix0] <= dx/2.0 ) {
      if ( points_line[ix0] == 1 ) *i1 = ix0;
      else if ( points_line[ix0+1] == 1 ) *i1 = ix0 +1;
      else if ( points_line[ix0+1] != 1 && points_line[ix0] != 1 )	{
	cout<<"Error in searching extrapolation points (1)!"<<endl;
	exit(0);
      }
    }
    else {
      if ( points_line[ix0+1] == 1 ) *i1 = ix0+1;
      else if ( points_line[ix0] == 1 ) *i1 = ix0;
      else if ( points_line[ix0+1] != 1 && points_line[ix0] != 1 )	{
	cout<<"Error in searching extrapolation points (1)!"<<endl;
	exit(0);
      }
    }

    // the second closest point
    if ( fabs(x-X[*i1-1]) < fabs(x-X[*i1+1]) ) {
      if ( points_line[*i1-1] == 1 ) *i2 = *i1-1;
      else if ( points_line[*i1+1] == 1 ) *i2 = *i1+1;
      else if ( points_line[*i1-1] != 1 && points_line[*i1+1] != 1 ) {
	cout<<"Error in searching extrapolation points (2)!"<<endl;
	exit(0);
      }	
    }
    else {
      if ( points_line[*i1+1] == 1 ) *i2 = *i1+1;
      else if ( points_line[*i1-1] == 1 ) *i2 = *i1-1;
      else if ( points_line[*i1-1] != 1 && points_line[*i1+1] != 1 ) {
	cout<<"Error in searching extrapolation points (2)!"<<endl;
	exit(0);
      }
    }
 
    // the third closest point
    if ( *i1 < *i2 ) {
      if ( fabs(x-X[*i1-1]) < fabs(x-X[*i2+1]) ) {
	if ( points_line[*i1-1] == 1) *i3 = *i1-1;
	else if ( points_line[*i2+1] == 1 ) *i3 = *i2+1;
	else if ( points_line[*i1-1] != 1 && points_line[*i2+1] != 1 ) {
	  cout<<"Error in searching extrapolation points (3)!"<<endl;
	  exit(0);
	}
      }
      else {
	if ( points_line[*i2+1] == 1 ) *i3 = *i2+1;
	else if ( points_line[*i1-1] == 1 ) *i3 = *i1-1;
	else if ( points_line[*i1-1] != 1 && points_line[*i2+1] != 1 ) {
	  cout<<"Error in searching extrapolation points (3)!"<<endl;
	  exit(0);
	}
      }
    }
    else {
      if ( fabs(x-X[*i2-1]) < fabs(x-X[*i1+1]) ) {
	if ( points_line[*i2-1] == 1 ) *i3 = *i2-1;
	else if ( points_line[*i1+1] == 1 ) *i3 = *i1+1;
	else if ( points_line[*i1+1] != 1 && points_line[*i2-1] != 1 ) {
	  cout<<"Error in searching extrapolation points (3)!"<<endl;
	  exit(0);
	}
      }
      else {
	if ( points_line[*i1+1] == 1 ) *i3 = *i1+1;
	else if ( points_line[*i2-1] == 1 ) *i3 = *i2-1;
	else if ( points_line[*i1+1] != 1 && points_line[*i2-1] != 1 ) {
	  cout<<"Error in searching extrapolation points (3)!"<<endl;
	  exit(0);
	}
      }
    }
    // sort
    int tmp=-1;  
    if ( *i1 > *i2 ) {
      tmp = *i1; *i1 = *i2; *i2 = tmp;
    }
    if ( *i2 > *i3 ) {
      tmp = *i2; *i2 = *i3; *i3 = tmp;
    }
    if ( *i1 > *i2 ) {
      tmp = *i1; *i1 = *i2; *i2 = tmp;
    }
    
    return;
  }

  //******************************************************************
  /*!
   * \brief Determine the interior points for extrapolation 
   * when the normal crosses row
   * \param nx, ny number of points in the grid
   * \param X, Y coordinates
   * \param points type of the points of the grid
   */
  void row_crossing(int nx, double normalx, double normaly, int iy0, double* X, double* Y, int* points_line, int** points ) 
  {
    double dy1, dx1, dy2, dx2, dy3, dx3;
    int ix1, ix2, ix3;
    
    if(normaly < 0.0) { //normal goes down///////
      
      // the first line
      dy1 = Y[iy0];
      dx1 = (Y[iy0] - Y[iy])*normalx/normaly + X[ix];
      
      for (int iix = -md; iix < nx+md; iix++)
	points_line[iix] = points[iix][iy0];
      
      select_nearby_points(X, points_line, dx1, &ix1, &ix2, &ix3);
      _X[0] = ix1; _X[1] = ix2; _X[2] = ix3; 
      _Y[0] = iy0; _Y[1] = iy0; _Y[2] = iy0; 
      
      // the second line
      dy2 = Y[iy0-1];
      dx2 = (Y[iy0-1] - Y[iy])*normalx/normaly + X[ix];
      
      for (int iix=-md; iix<nx+md; iix++)
	points_line[iix] = points[iix][iy0-1];
      
      select_nearby_points(X, points_line, dx2, &ix1, &ix2, &ix3);
      _X[3] = ix1; _X[4] = ix2; _X[5] = ix3; 
      _Y[3] = iy0-1; _Y[4] = iy0-1; _Y[5] = iy0-1; 
      
      // the third line
      dy3= Y[iy0-2];
      dx3 = (Y[iy0-2] - Y[iy])*normalx/normaly + X[ix];
      
      for (int iix=-md; iix<nx+md; iix++)
	points_line[iix] = points[iix][iy0-2];
      
      select_nearby_points(X, points_line, dx3, &ix1, &ix2, &ix3);
      _X[6] = ix1; _X[7] = ix2; _X[8] = ix3; 
      _Y[6] = iy0-2; _Y[7] = iy0-2; _Y[8] = iy0-2;
    }
    else { //normal goes up/////////
      
      if(wall[1]-Y[iy0]>0.0 && Y[iy0+1]-wall[1]>0.0)
	iy0 = iy0+1;
      // the first line
      dy1 = Y[iy0];
      dx1 = (Y[iy0] - Y[iy])*normalx/normaly + X[ix];
      
      for (int iix=-md; iix<nx+md; iix++)
	points_line[iix] = points[iix][iy0];
      
      select_nearby_points(X, points_line, dx1, &ix1, &ix2, &ix3);
      _X[0] = ix1; _X[1] = ix2; _X[2] = ix3; 
      _Y[0] = iy0; _Y[1] = iy0; _Y[2] = iy0; 
      
      // the second line
      dy2 = Y[iy0+1];
      dx2 = (Y[iy0+1] - Y[iy])*normalx/normaly + X[ix];
      
      for (int iix=-md; iix<nx+md; iix++)
	points_line[iix] = points[iix][iy0+1];
      
      select_nearby_points(X, points_line, dx2, &ix1, &ix2, &ix3);
      _X[3] = ix1; _X[4] = ix2; _X[5] = ix3; 
      _Y[3] = iy0+1; _Y[4] = iy0+1; _Y[5] = iy0+1; 
      
      // the third line
      dy3= Y[iy0+2];
      dx3 = (Y[iy0+2] - Y[iy])*normalx/normaly + X[ix];
      
      for (int iix=-md; iix<nx+md; iix++)
	points_line[iix] = points[iix][iy0+2];
      
      select_nearby_points(X, points_line, dx3, &ix1, &ix2, &ix3);
      _X[6] = ix1; _X[7] = ix2; _X[8] = ix3; 
      _Y[6] = iy0+2; _Y[7] = iy0+2; _Y[8] = iy0+2; 
      
    }
    x1[0] = dx1;
    x1[1] = dy1;
    x2[0] = dx2;
    x2[1] = dy2;
    x3[0] = dx3;
    x3[1] = dy3;
  }

  //******************************************************************
  /*!
   * \brief Determine the interior points for extrapolation 
   * when the normal crosses column
   * \param nx, ny number of points in the grid
   * \param X, Y coordinates
   * \param points type of the points of the grid
   */
  void column_crossing(int ny, double normalx, double normaly, int ix0,double* X, double* Y,int* points_line, int** points ) 
  {

    double dy1, dx1, dy2, dx2, dy3, dx3;
    int iy1, iy2, iy3;
    
    if(normalx < 0.0) { //normal goes left////////
      
      // the first line
      dx1 = X[ix0];
      dy1 = (X[ix0] - X[ix])*normaly/normalx + Y[iy];
      
      for (int iiy=-md; iiy<ny+md; iiy++)
	points_line[iiy] = points[ix0][iiy];
      
      select_nearby_points(Y, points_line, dy1, &iy1, &iy2, &iy3);
      _X[0] = ix0; _X[1] = ix0; _X[2] = ix0; 
      _Y[0] = iy1; _Y[1] = iy2; _Y[2] = iy3; 
      
      // the second line
      dx2 = X[ix0-1];
      dy2 = (X[ix0-1] - X[ix])*normaly/normalx + Y[iy];
      
      for (int iiy=-md; iiy<ny+md; iiy++)
	points_line[iiy] = points[ix0-1][iiy];
      
      select_nearby_points(Y, points_line, dy2, &iy1, &iy2, &iy3);
      _X[3] = ix0-1; _X[4] = ix0-1; _X[5] = ix0-1; 
      _Y[3] = iy1; _Y[4] = iy2; _Y[5] = iy3; 
      
      // the third line
      dx3 = X[ix0-2];
      dy3 = (X[ix0-2] - X[ix])*normaly/normalx + Y[iy];
      
      for (int iiy=-md; iiy<ny+md; iiy++)
	points_line[iiy] = points[ix0-2][iiy];
      
      select_nearby_points(Y, points_line, dy3, &iy1, &iy2, &iy3);
      _X[6] = ix0-2; _X[7] = ix0-2; _X[8] = ix0-2; 
      _Y[6] = iy1; _Y[7] = iy2; _Y[8] = iy3;
      
    }
    else { //normal goes right////////
	
      if ( wall[0]-X[ix0] > 0.0 && X[ix0+1]-wall[0] > 0.0 )
	ix0 = ix0+1;
      // the first line
      dx1 = X[ix0];
      dy1 = (X[ix0] - X[ix])*normaly/normalx + Y[iy];
     
      for (int iiy=-md; iiy<ny+md; iiy++)
	points_line[iiy] = points[ix0][iiy];
      
      select_nearby_points(Y, points_line, dy1, &iy1, &iy2, &iy3);
      _X[0] = ix0; _X[1] = ix0; _X[2] = ix0; 
      _Y[0] = iy1; _Y[1] = iy2; _Y[2] = iy3; 
      
      // the second line
      dx2 = X[ix0+1];
      dy2 = (X[ix0+1] - X[ix])*normaly/normalx + Y[iy];
      
      for (int iiy=-md; iiy<ny+md; iiy++)
	points_line[iiy] = points[ix0+1][iiy];
      
      select_nearby_points(Y, points_line, dy2, &iy1, &iy2, &iy3);
      _X[3] = ix0+1; _X[4] = ix0+1; _X[5] = ix0+1; 
      _Y[3] = iy1; _Y[4] = iy2; _Y[5] = iy3; 
      
      // the third line
      dx3 = X[ix0+2];
      dy3 = (X[ix0+2] - X[ix])*normaly/normalx + Y[iy];
      
      for (int iiy=-md; iiy<ny+md; iiy++)
	points_line[iiy] = points[ix0+2][iiy];
      
      select_nearby_points(Y, points_line, dy3, &iy1, &iy2, &iy3);
      _X[6] = ix0+2; _X[7] = ix0+2; _X[8] = ix0+2; 
      _Y[6] = iy1; _Y[7] = iy2; _Y[8] = iy3; 
      
    }
    x1[0] = dx1;
    x1[1] = dy1;
    x2[0] = dx2;
    x2[1] = dy2;
    x3[0] = dx3;
    x3[1] = dy3;

  }

  //******************************************************************
  /*!
   * \brief Interpolation coefficient
   * \param x1,x2,x3
   * \param xi
   * \param coeff1,coeff2,coeff3 output parameters
   */
  void Interpol_Coeff(double *x1, double *x2, double *x3,double *xi, double *coeff1, double *coeff2,double *coeff3) 
  {
    
    double dis_x1, dis_x2, dis_x3, dis_xi;
    double cos_theta, sin_theta;
    
    cos_theta = (x2[0]-x1[0])/sqrt(pow(x2[0]-x1[0],2.0)+pow(x2[1]-x1[1],2.0));
    sin_theta = (x2[1]-x1[1])/sqrt(pow(x2[0]-x1[0],2.0)+pow(x2[1]-x1[1],2.0));
    
    dis_x1 = cos_theta*x1[0]+sin_theta*x1[1];
    dis_x2 = cos_theta*x2[0]+sin_theta*x2[1];
    dis_x3 = cos_theta*x3[0]+sin_theta*x3[1];
    dis_xi = cos_theta*xi[0]+sin_theta*xi[1];
    
    *coeff1 = (dis_xi-dis_x2)/(dis_x1-dis_x2)*(dis_xi-dis_x3)/(dis_x1-dis_x3);
    *coeff2 = (dis_xi-dis_x1)/(dis_x2-dis_x1)*(dis_xi-dis_x3)/(dis_x2-dis_x3);
    *coeff3 = (dis_xi-dis_x1)/(dis_x3-dis_x1)*(dis_xi-dis_x2)/(dis_x3-dis_x2);
    
    return;
  }  
};

#endif
