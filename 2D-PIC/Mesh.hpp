#ifndef MESH_HPP_
#define MESH_HPP_
 
//******************************************************************
/*!
 * \file Mesh.hpp
 * \brief Mesh definition
 * \author Francis FILBET
 * \version 0.1
 * \date 27/01/2012
 */
//******************************************************************

#include <fstream>
using namespace std;

#include "Array.hpp"
#include "GhostPoint2D.hpp"
#include "Geometry2D.hpp"

/*! \class Mesh
 * \brief Mesh definition, depending of the template argument 
 * geometry. Define the ghost points.
 *  
 */

class Mesh {

public:

  //******************************************************************
  /*!
   * \brief Constructor
   * \param file contains the input data. Consider to be already open 
   * and on the good position
   *
   */
  Mesh(ifstream& data, Geometry* g) : _geom(g) {

    string tmp;
    double xmin, xmax, ymin, ymax,zmin,zmax;
    double vxmin,vxmax,vymin,vymax,vzmin,vzmax;

    int id;
    MPI_Comm_rank (MPI_COMM_WORLD,&id);
    // - domain in x
    do {  data >> tmp; if ( id == 0 ) cout << tmp<<" ";} while(tmp != ":"); 
    data >> _nx; if ( id == 0 ) cout << _nx << "\n";
    do {  data >> tmp; if ( id == 0 ) cout << tmp<<" ";} while(tmp != ":"); 
    data >> xmin; if ( id == 0 ) cout << xmin << "\n";
    do {  data >> tmp; if ( id == 0 ) cout << tmp<<" ";} while(tmp != ":"); 
    data >> xmax; if ( id == 0 ) cout << xmax << "\n";     
    // - domain in y
    do {  data >> tmp; if ( id == 0 ) cout << tmp<<" ";} while(tmp != ":"); 
    data >> _ny; if ( id == 0 ) cout << _ny << "\n";
    do {  data >> tmp; if ( id == 0 ) cout << tmp<<" ";} while(tmp != ":"); 
    data >> ymin; if ( id == 0 ) cout << ymin << "\n";
    do {  data >> tmp; if ( id == 0 ) cout << tmp<<" ";} while(tmp != ":"); 
    data >> ymax; if ( id == 0 ) cout << ymax << "\n";  
    // - domain in z
    do {  data >> tmp; if ( id == 0 ) cout << tmp<<" ";} while(tmp != ":"); 
    data >> _nz; if ( id == 0 ) cout << _nz << "\n";
    do {  data >> tmp; if ( id == 0 ) cout << tmp<<" ";} while(tmp != ":"); 
    data >> zmin; if ( id == 0 ) cout << zmin << "\n";
    do {  data >> tmp; if ( id == 0 ) cout << tmp<<" ";} while(tmp != ":"); 
    data >> zmax; if ( id == 0 ) cout << zmax << "\n";  

    // domaine de calcul = [xmin , xmax] x [ymin, ymax] x [zmin, zmax]
    // xmin = x0, xmax = xnx, ymin = y0, ymax = yny, zmin = z0, zmax = znz
    double dx = (xmax-xmin)/(_nx-1);  
    _X = dvector(-md,_nx+md-1);
    for (int i=-md; i < _nx+md; i++) {
      _X[i] = xmin + i*dx; 
    }
 
    double dy = (ymax-ymin)/(_ny-1);  
    _Y = dvector(-md,_ny+md-1);
   
    for (int i=-md; i < _ny+md; i++) {
      _Y[i] = ymin + i*dy; }

    double dz = (zmax-zmin)/(_nz-1);  
    _Z = dvector(-md,_nz+md-1);
    for (int i=-md; i < _nz+md; i++) {
      _Z[i] = zmin + i*dz; }

    // - domain in (vx,vy,vz)
    do {  data >> tmp; if ( id == 0 ) cout << tmp<<" ";} while(tmp != ":"); 
    data >> _nvx; if ( id == 0 ) cout << _nvx << "\n";
    do {  data >> tmp; if ( id == 0 ) cout << tmp<<" ";} while(tmp != ":"); 
    data >> vxmin; if ( id == 0 ) cout << vxmin << "\n";
    do {  data >> tmp; if ( id == 0 ) cout << tmp<<" ";} while(tmp != ":"); 
    data >> vxmax; if ( id == 0 ) cout << vxmax << "\n";
    do {  data >> tmp; if ( id == 0 ) cout << tmp<<" ";} while(tmp != ":"); 
    data >> _nvy; if ( id == 0 ) cout << _nvy << "\n";
    do {  data >> tmp; if ( id == 0 ) cout << tmp<<" ";} while(tmp != ":"); 
    data >> vymin; if ( id == 0 ) cout << vymin << "\n";
    do {  data >> tmp; if ( id == 0 ) cout << tmp<<" ";} while(tmp != ":"); 
    data >> vymax; if ( id == 0 ) cout << vymax << "\n";
    do {  data >> tmp; if ( id == 0 ) cout << tmp<<" ";} while(tmp != ":"); 
    data >> _nvz; if ( id == 0 ) cout << _nvz << "\n";
    do {  data >> tmp; if ( id == 0 ) cout << tmp<<" ";} while(tmp != ":"); 
    data >> vzmin; if ( id == 0 ) cout << vzmin << "\n";
    do {  data >> tmp; if ( id == 0 ) cout << tmp<<" ";} while(tmp != ":"); 
    data >> vzmax; if ( id == 0 ) cout << vzmax << "\n";

    double dvx = (vxmax-vxmin)/(_nvx-1);
    _VX = dvector(-md, _nvx-1+md);

    for (int ivx = -md; ivx < _nvx+md; ivx++)  {
      _VX[ivx] =  vxmin + ivx*dvx; }

    double dvy = (vymax-vymin)/(_nvy-1);
    _VY = dvector(-md, _nvy-1+md);

    for (int ivy = -md; ivy < _nvy+md; ivy++)  {
      _VY[ivy] =  vymin + ivy*dvy; }

    double dvz = (vzmax-vzmin)/(_nvz-1);
    _VZ = dvector(-md, _nvz-1+md);

    for (int ivz = -md; ivz < _nvz+md; ivz++)  {
      _VZ[ivz] =  vzmin + ivz*dvz; }
    
    // Initialize the geometry
    _geom->init(data);
   
    // Define ext, int and ghost point
    points_type();
    gp_number();
    cout<<"ghost point number is "<<_ghost_num<<endl;

    // Allocate index for ghost
    _ghost_index = imatrix(-md, _nx+md, -md, _ny+md);

    // initialize ghost points
    gp_initialize();
  }

  //******************************************************************
  /*!
   * \brief Destructor
   *
   */
  ~Mesh()
  {
    free_dvector(_X,-md);
    free_dvector(_Y,-md);
    free_dvector(_Z,-md);
    free_dvector(_VX,-md);
    free_dvector(_VY,-md);
    free_dvector(_VZ,-md);
  }

  //******************************************************************
  /*!
   * \brief Accessor
   * Some are used temporaly
   */
  double* X() 
  { return _X; }
    
  double* Y() 
  { return _Y; }

  double* Z() 
  { return _Z; }
  
  double* VX() 
  { return _VX; }
    
  double* VY() 
  { return _VY; }

  double* VZ() 
  { return _VZ; }
  
  int nx() 
  { return _nx; }
  
  int ny() 
  { return _ny; }

  int nz() 
  { return _nz; }
  
  int nvx() 
  { return _nvx; }
  
  int nvy() 
  { return _nvy; }

  int nvz() 
  { return _nvz; }
  
  int** points() 
  { return _points; }
  
  int** ghost_index() 
  { return _ghost_index; }
  
  int ghost_num() 
  { return _ghost_num; }
  
  int ix(int ighost) 
  { return _ghost_points[ighost].ix; }
  
  int iy(int ighost) 
  { return _ghost_points[ighost].iy; }
  
  double  wall(int ighost,int i) 
  { return _ghost_points[ighost].wall[i]; }
  
  double  normal(int ighost,int i) 
  { return _ghost_points[ighost].normal[i]; }
  

  GhostPoint2D* ghost_points() 
  { return _ghost_points; }
  
  //******************************************************************
  /*!
   * \brief Find the type of points (using the gemometry)
   * determine the type of points: 1 is in the domain, 
   * 0 is out of the domain, -1 is the ghost point 
   */
  void points_type() {
    
    _points = imatrix(-md, _nx-1+md, -md, _ny-1+md);
    
    // find the interior points and the exterior points 
    // (using the geometry)
    _geom->points_type(md,_nx,_ny,_X,_Y,_points);
    
    // find the interior points and the exterior points 
    // (using the geometry)
    _geom->points_ghosttype(md,_nx,_ny,_X,_Y,_points);
    
  }
  
  //******************************************************************
  /*!
   * \brief The ghost number
   */
  void gp_number() {
    
    _ghost_num = 0;
    for (int iy = -md; iy < _ny+md; iy++) {  
      for (int ix = -md; ix < _nx+md; ix++) {
	if (_points[ix][iy] < 0) _ghost_num++;
      }
    }
    return;
  }
  
  //******************************************************************
  /*!
   * \brief Initialize the ghost points
   */
  void gp_initialize() {
    
    _ghost_points = new GhostPoint2D[_ghost_num];
    
    //--------------------------------------
    // the index of ghost points
    //-------------------------------------
    
    int k = 0;
    for (int iy = -md; iy < _ny+md; iy++) {  
      for (int ix = -md; ix < _nx+md; ix++) {
	if (_points[ix][iy] < 0 ) {	      	      
	  _ghost_points[k].ix = ix;
	  _ghost_points[k].iy = iy;
	  k++;
	}
      }      
    }

    //------------------------------------------------------------
    //call routine to calculate the cross point on the wall 
    //-------------------------------------------------------------    
    _geom->search_cross_point(_X, _Y, _ghost_num, _ghost_points);
  
    //--------------------------------------------------------------
    // sort the ghost points
    //--------------------------------------------------------------
  
    for (int i_ghost = 0; i_ghost < _ghost_num-1; i_ghost++) {
      for (int j_ghost = _ghost_num-1; j_ghost > i_ghost; j_ghost--) {
    	if(_ghost_points[j_ghost].r < _ghost_points[i_ghost].r)
    	  _ghost_points[i_ghost].switch_gp(_ghost_points[j_ghost]);
      }
    }
       
    //-------------------------------------------------------------
    // the normal vector and mirror point
    // determine the interior points for extrapolation
    //-------------------------------------------------------------
    for (int i_ghost = 0; i_ghost < _ghost_num; i_ghost++) {
      _ghost_points[i_ghost].normal_vect(_X,_Y);
      _ghost_points[i_ghost].mirror_pt(_X,_Y);
      _ghost_points[i_ghost].interior(_nx,_ny,_X,_Y,_points);
      _ghost_points[i_ghost].Interpol_Coeff_2D(_X, _Y);
      _ghost_points[i_ghost].Interpol_Coeff_boundary_2D(_X, _Y);
      _ghost_points[i_ghost].Interpol_Coeff_wph_2D(_X, _Y);
      _ghost_points[i_ghost].Interpol_Coeff_wp2h_2D(_X, _Y);
      _ghost_points[i_ghost].Interpol_Coeff_g_2D(_X, _Y);
    }

    //-------------------------------------------------------------
    // the ghost index
    //-------------------------------------------------------------
    for (int i_ghost = 0; i_ghost < _ghost_num; i_ghost++) 
      _ghost_index[_ghost_points[i_ghost].ix][_ghost_points[i_ghost].iy] = i_ghost;

    return;    
  }


private:

  Geometry* _geom; /* !< Geometry of the domain in (x,y) */

  int _nx;
  int _ny;
  int _nz;

  int _nvx;
  int _nvy;
  int _nvz;

  double* _X;  /* !< X coordinates */
  double* _Y;  /* !< Y coordinates */ 
  double* _Z;  /* !< Z coordinates */   
  
  double* _VX;  /* !< VX coordinates */
  double* _VY;  /* !< VY coordinates */ 
  double* _VZ;  /* !< VZ coordinates */   

  int** _points; /* !< Type of the mesh points in (x,y) */ 
  
  int _ghost_num; /* !< Ghost number in (x,y) */
  
  GhostPoint2D* _ghost_points;
  int** _ghost_index;
  
};

#endif
