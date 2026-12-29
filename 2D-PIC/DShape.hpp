#ifndef DSHAPE_HPP_
#define DSHAPE_HPP_

#include "Config.hpp"

//******************************************************************
/*!
 * \file DShape.hpp
 * \brief Geometry of type DShape
 * \author Francis FILBET
 * \version 0.1
 * \date 15/05/2014
 */
//******************************************************************

/*! \class DShape
 * \brief Geometry of type DShape
 *  
 */

class DShape : public Geometry {
  
public:
  
  //******************************************************************
  /*!
   * \brief Constructor
   * \param file contains the input data. Consider to be already open 
   * and on the good position
   *
   */
  DShape() 
  {
    int id;
    MPI_Comm_rank (MPI_COMM_WORLD,&id);
    
    if ( id == 0 ) {
      cout << " - Geometry       : DSHAPE                                                           \n";
      cout << "-------------------------------------------------------------------------------------\n";
    }

    _X0 = 0.;
    _Y0 = 0.;
  }
  
  //******************************************************************
  /*!
   * \brief Initializer
   * \param file contains the input data. Consider to be already open 
   * and on the good position
   *
   */
  void init(ifstream& data) 
  {
    string tmp;
    // -rayon r
    int id;
    MPI_Comm_rank (MPI_COMM_WORLD,&id);

    do {  data >> tmp; if ( id == 0 ) cout << tmp<<" ";} while(tmp != ":"); 
    data >> _size; if ( id == 0 ) cout << _size << "\n"; 
  }
  
  void invert_coord(double x,double y, double &xi1,double &xi2)
  {
    cout<<"not available on this public version. ";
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
  void points_type(int md, int nx, int ny, double* X, double* Y, int** points) 
  {
    cout<<"not available on this public version. ";
    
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
  void points_ghosttype(int md, int nx, int ny, double* X, double* Y, int** points) 
  {
    cout<<"not available on this public version. ";  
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
  void  search_cross_point(double *X, double *Y, int ghost_num, GhostPoint2D* ghost_points)
  {
    cout<<"not available on this public version. ";
  }

  //--------------------------------------------------------------------------------------
  // Recursive auxiliary function for adaptiveSimpsons() function below
  //--------------------------------------------------------------------------------------      
  double adaptiveSimpsonsAux(double a, double b, double epsilon, double S, double fa, double fb, double fc, int bottom) 
  {
    cout<<"not available on this public version. ";
  }   
  
  //-------------------------------------------------------------------------------------
  // Adaptive Simpson's Rule
  //-------------------------------------------------------------------------------------
  // interval [a,b]
  // epsilon  = error tolerance
  // maxRecursionDepth = recursion cap 
  double adaptiveSimpsons(double a, double b,  double epsilon, int maxRecursionDepth) 
  {
    cout<<"not available on this public version. ";
    
  }                                                                                                
  
private:

  
  double dshape_integrant(double x)
  {
    cout<<"not available on this public version. ";
  }
  
  //******************************************************************
  /*!
   * \brief Newton's method to calculate xi2 in DShape geometry 
   * \param x, y coordinates
   * \param xi guess point
   */
  
  double  Newton_method(double x, double y, double xi)
  {
     cout<<"not available on this public version. ";
  }

  double R0()    { return _size;}

  // center of the D shape
  double _X0;
  double _Y0;

  // size of the D shape
  double _size;

};

#endif
