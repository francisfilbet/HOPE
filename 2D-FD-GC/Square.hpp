#ifndef SQUARE_HPP_
#define SQUARE_HPP_
 
//******************************************************************
/*!
 * \file Square.hpp
 * \brief Geometry of type square
 * \author Francis FILBET
 * \version 0.1
 * \date 27/01/2012
 */
//******************************************************************

/*! \class Square
 * \brief Geometry of type square 
 *  
 */

class Square : public Geometry {

public:

  //******************************************************************
  /*!
   * \brief Constructor
   * \param file contains the input data. Consider to be already open 
   * and on the good position
   *
   */
  Square() 
  {
    cout << " - Geometry             : RECTANGLE                   " << endl;
    cout << "----------------------------------------------------- " <<"\n";
  }

  //******************************************************************
  /*!
   * \brief Initializer
   * \param file contains the input data. Consider to be already open 
   * and on the good position
   *
   */
  void init(ifstream& data) {

    string tmp;
    // - left point in x
    do {  data >> tmp; cout << tmp<<" ";} while(tmp != ":"); 
    data >> _xl; cout << _xl << "\n";
    // - right point in x
    do {  data >> tmp; cout << tmp<<" ";} while(tmp != ":"); 
    data >> _xr; cout << _xr << "\n";
     // - left point in y
    do {  data >> tmp; cout << tmp<<" ";} while(tmp != ":"); 
    data >> _yl; cout << _yl << "\n";
    // - right point in y
    do {  data >> tmp; cout << tmp<<" ";} while(tmp != ":"); 
    data >> _yr; cout << _yr << "\n";
    
  }

  //******************************************************************
  /*!
   * \brief Find the type of points 
   * determine the type of points: 1 is in the domain, 
   * 0 is out of the domain
   * depending of their coordinates
   * \param md number of ghost points
   * \param nx, ny number of points
   * \param X, Y coordinates
   * \param points type of the points (out)
   */

  void points_type(int md, int nx, int ny, double* X, double* Y, int** points) {
    
    //-------------------------------------------------------------------------
    // find the interior points and the exterior points (using the geometry)
    //------------------------------------------------------------------------
    // rectangle
    
    for (int ix = -md; ix < nx+md; ix++) {
      for (int iy = -md; iy < ny+md; iy++) {
	
	if(X[ix] >= _xl && X[ix] <= _xr && Y[iy] >= _yl && Y[iy] <= _yr)
	  points[ix][iy] = 1;	 
	else
	  points[ix][iy] = 0;	  	  
      }
    }
  }

  //******************************************************************
  /*!
   * \brief Find the points of type ghost
   * -1 is the ghost point
   * depending of their coordinates
   * \param md number of ghost points
   * \param nx, ny number of points
   * \param X, Y coordinates
   * \param points type of the points (out)
   */

  void points_ghosttype(int md, int nx, int ny, double* X, double* Y,int** points) {
    //-------------------------------------------------------
    // find the ghost points (depending of the geometry)
    //--------------------------------------------------------
    for (int ix = -md; ix < nx+md; ix++) {
      for (int iy = -md; iy < ny+md; iy++) {
	if(points[ix][iy] == 1) {
	  if(points[ix-1][iy] == 0 || (points[ix-1][iy] == -1 && points[ix-2][iy] == 0))
	    {
	      if(points[ix-1][iy]!=1)
		points[ix-1][iy] = -1;
	      if(points[ix-2][iy]!=1)
		points[ix-2][iy] = -1;
	    }
	  if(points[ix+1][iy] == 0 || (points[ix+1][iy] == -1 && points[ix+2][iy] == 0))
	    {
	      if(points[ix+1][iy]!=1)
		points[ix+1][iy] = -1;
	      if(points[ix+2][iy]!=1)
		points[ix+2][iy] = -1;
	    }
	  if(points[ix][iy-1] == 0 || (points[ix][iy-1] == -1 && points[ix][iy-2] == 0))
	    {
	      if(points[ix][iy-1]!=1)
		points[ix][iy-1] = -1;
	      if(points[ix][iy-2]!=1)
		points[ix][iy-2] = -1;
	    }
	  if(points[ix][iy+1] == 0 || (points[ix][iy+1] == -1 && points[ix][iy+2] == 0))
	    {
	      if(points[ix][iy+1]!=1)
		points[ix][iy+1] = -1; 
	      if(points[ix][iy+2]!=1)
		points[ix][iy+2] = -1;
	    }
	  
	}
      }
    }
    
    for  (int ix = -md; ix < nx+md; ix++) {
      for (int iy = -md; iy < ny+md; iy++) {
	if(points[ix][iy] == -1)
	  {
	    if(points[ix-1][iy] == 1 && points[ix+1][iy] == -1 && points[ix+2][iy] == 0)
	      points[ix+1][iy] = -2;
	    if(points[ix+1][iy] == 1 && points[ix-1][iy] == -1 && points[ix-2][iy] == 0)
	      points[ix-1][iy] = -2;
	    if(points[ix][iy-1] == 1 && points[ix][iy+1] == -1 && points[ix][iy+2] == 0)
	      points[ix][iy+1] = -2;
	    if(points[ix][iy+1] == 1 && points[ix][iy-1] == -1 && points[ix][iy-2] == 0)
	      points[ix][iy-1] = -2;
	  }
      }
    }
  }
  
  //******************************************************************
  /*!
   * \brief calculate the cross point on the wall 
   * \param nx, ny number of points
   * \param X, Y coordinates
   * \param ghost_num ghost points number
   * \param points type of the points
   * \param ghost_points 
   */
  void  search_cross_point(double *X, double *Y, int ghost_num, GhostPoint2D* ghost_points) {

    double ghost_x, ghost_y;
    int ghost_ix, ghost_iy;
    double Lx, Ly;
    
    Lx = _xr - _xl;
    Ly = _yr - _yl;

    for (int i_ghost=0; i_ghost<ghost_num; i_ghost++ ) {
      ghost_ix = ghost_points[i_ghost].ix;
      ghost_iy = ghost_points[i_ghost].iy;
      
      ghost_x = X[ghost_ix];
      ghost_y = Y[ghost_iy];
      
      if(ghost_x < _xl) {
	ghost_points[i_ghost].wall[0] = _xl;
	ghost_points[i_ghost].wall[1] = ghost_y;
	ghost_points[i_ghost].r       = Lx*2.0 + Ly + _yr - ghost_y;
      }
      if(ghost_x > _xr) {
	ghost_points[i_ghost].wall[0] = _xr;
	ghost_points[i_ghost].wall[1] = ghost_y;
	ghost_points[i_ghost].r = Lx + ghost_y - _yl;
      }
      if(ghost_y < _yl) {
	ghost_points[i_ghost].wall[0] = ghost_x;
	ghost_points[i_ghost].wall[1] = _yl;
	ghost_points[i_ghost].r = ghost_x - _xl;
      }
      if(ghost_y > _yr) {
	ghost_points[i_ghost].wall[0] = ghost_x;
	ghost_points[i_ghost].wall[1] = _yr;
	ghost_points[i_ghost].r = Lx + Ly + _xr - ghost_x;
      }
    }
  }
  
private:
  
  // rectangular domain
  double _xl;
  double _xr;
  double _yl;
  double _yr;
  
};

#endif
