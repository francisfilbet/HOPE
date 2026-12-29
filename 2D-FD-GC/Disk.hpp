#ifndef DISK_HPP_
#define DISK_HPP_
 
//******************************************************************
/*!
 * \file Disk.hpp
 * \brief Geometry of type disk
 * \author Francis FILBET
 * \version 0.1
 * \date 27/01/2012
 */
//******************************************************************

/*! \class Disk
 * \brief Geometry of type disk 
 *  
 */

#include "Config.hpp"

class Disk : public Geometry {

public:

  //******************************************************************
  /*!
   * \brief Constructor
   * \param file contains the input data. Consider to be already open 
   * and on the good position
   *
   */
  Disk() 
  {
    int id;
    MPI_Comm_rank (MPI_COMM_WORLD,&id);

    if ( id == 0 ) {
      cout << " - Geometry       : DISK                                                             \n";
      cout << "-------------------------------------------------------------------------------------\n";
    }
     
  }

  //******************************************************************
  /*!
   * \brief Initializer
   * \param file contains the input data. Consider to be already open 
   * and on the good position
   *
   */
  void init(ifstream& data) {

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
  void  search_cross_point(double *X, double *Y, int ghost_num,GhostPoint2D* ghost_points) 
  {
    cout<<"not available on this public version. ";
  }
  
private:

  //******************************************************************
  /*!
   * \brief Accessor
   * Used temporaly
   */

  double r()    { return _r;}

  double _r;

};

#endif
