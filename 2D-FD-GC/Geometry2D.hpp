#ifndef GEOMETRY_HPP_
#define GEOMETRY_HPP_
 
//******************************************************************
/*!
 * \file Geometry.hpp
 * \brief Generic geometry
 * \author Francis FILBET
 * \version 0.1
 * \date 27/01/2012
 */
//******************************************************************


/*! \class Geometry
 * \brief Generic geometry
 *  
 */

class Geometry {

public:

  //******************************************************************
  /*!
   * \brief Constructor
   *
   */
  Geometry() {}

  //******************************************************************
  /*!
   * \brief Initializer
   * \param file contains the input data. Consider to be already open 
   * and on the good position
   *
   */
  virtual void init(ifstream& data) = 0;
    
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
  virtual void points_type(int md, int nx, int ny, double* X, double* Y, int** points) = 0; 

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
  virtual void points_ghosttype(int md, int nx, int ny, double* X, double* Y, int** points) = 0;

  //******************************************************************
  /*!
   * \brief calculate the cross point on the wall 
   * \param nx, ny number of points
   * \param X, Y coordinates
   * \param ghost_num ghost points number
   * \param points type of the points
   * \param ghost_points 
   */
  virtual void  search_cross_point(double *X, double *Y, int ghost_num,GhostPoint2D* ghost_points) = 0;
};

#endif

