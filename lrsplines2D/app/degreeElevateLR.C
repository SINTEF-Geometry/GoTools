/*
 * Copyright (C) 1998, 2000-2007, 2010, 2011, 2012, 2013 SINTEF ICT,
 * Applied Mathematics, Norway.
 *
 * Contact information: E-mail: tor.dokken@sintef.no                      
 * SINTEF ICT, Department of Applied Mathematics,                         
 * P.O. Box 124 Blindern,                                                 
 * 0314 Oslo, Norway.                                                     
 *
 * This file is part of GoTools.
 *
 * GoTools is free software: you can redistribute it and/or modify
 * it under the terms of the GNU Affero General Public License as
 * published by the Free Software Foundation, either version 3 of the
 * License, or (at your option) any later version. 
 *
 * GoTools is distributed in the hope that it will be useful,        
 * but WITHOUT ANY WARRANTY; without even the implied warranty of         
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the          
 * GNU Affero General Public License for more details.
 *
 * You should have received a copy of the GNU Affero General Public
 * License along with GoTools. If not, see
 * <http://www.gnu.org/licenses/>.
 *
 * In accordance with Section 7(b) of the GNU Affero General Public
 * License, a covered work must retain the producer line in every data
 * file that is created or manipulated using GoTools.
 *
 * Other Usage
 * You can be released from the requirements of the license by purchasing
 * a commercial license. Buying such a license is mandatory as soon as you
 * develop commercial activities involving the GoTools library without
 * disclosing the source code of your own applications.
 *
 * This file may be used in accordance with the terms contained in a
 * written agreement between you and SINTEF ICT. 
 */

#include "GoTools/lrsplines2D/LRSplineSurface.h"
#include "GoTools/geometry/ObjectHeader.h"
#include "GoTools/geometry/SplineSurface.h"
#include <fstream>
#include <stdlib.h> // For atof()

using namespace std;
using namespace Go;

int main( int argc, char* argv[] )
{
  if (argc != 6) {
    std::cout << "Input parameters : Input file, output file, raise u, raise v, num_sample"  << std::endl;
    exit(-1);
  }

 // Read input arguments
  std::ifstream file1(argv[1]);
  ALWAYS_ERROR_IF(file1.bad(), "Input file not found or file corrupt");

  std::ofstream file2(argv[2]);

  int raise_u = atoi(argv[3]);
  int raise_v = atoi(argv[4]);
  int numsample = atoi(argv[5]);

    // Read lrspline surface
  ObjectHeader header;
  header.read(file1);
  shared_ptr<LRSplineSurface> surf;
  if (header.classType() == Go::Class_SplineSurface)
    {
      double knot_tol = 1.0e-9;
      shared_ptr<SplineSurface> surf0(new SplineSurface());
      surf0->read(file1);
      surf = shared_ptr<LRSplineSurface>(new LRSplineSurface(surf0.get(), knot_tol));

      surf0->raiseOrder(raise_u, raise_v);
      shared_ptr<LRSplineSurface> surf2(new LRSplineSurface(surf0.get(), knot_tol));
      std::ofstream of("spline_raised.g2");
      surf2->writeStandardHeader(of);
      surf2->write(of);
    }
  else
    {
      surf = shared_ptr<LRSplineSurface>(new LRSplineSurface());
      surf->read(file1);
    }

  double umin = surf->startparam_u();
  double umax = surf->endparam_u();
  double vmin = surf->startparam_v();
  double vmax = surf->endparam_v();
  double udel = (umax - umin)/(double)(numsample-1);
  double vdel = (vmax - vmin)/(double)(numsample-1);
  double upar=umin, vpar=vmin;
  vector<Point> pts1(numsample*numsample);
  for (int kb=0; kb<numsample; ++kb, vpar+=vdel)
    {
      vpar = std::min(vpar, vmax);
      upar = umin;
      for (int ka=0; ka<numsample; ++ka, upar+=udel)
	{
	  upar = std::min(upar, umax);
	  pts1[kb*numsample+ka] = surf->ParamSurface::point(upar, vpar);
	}
    }
  
   surf->raiseOrder(raise_u, raise_v);

  double maxdist=0.0, avdist=0.0;
  vector<Point> pts2(numsample*numsample);
  vpar = vmin;
  for (int kb=0; kb<numsample; ++kb, vpar+=vdel)
    {
      vpar = std::min(vpar, vmax);
      upar = umin;
      for (int ka=0; ka<numsample; ++ka, upar+=udel)
	{
	  upar = std::min(upar, umax);
	  pts2[kb*numsample+ka] = surf->ParamSurface::point(upar, vpar);
	  double ptdist = pts2[kb*numsample+ka].dist(pts1[kb*numsample+ka]);
	  if (ptdist > 0.01)
	    {
	      std::cout << upar << " " << vpar << " " << ptdist << std::endl;
	      std::cout << pts1[kb*numsample+ka] << " " << pts2[kb*numsample+ka] << std::endl;
	    }
	  maxdist = std::max(maxdist, ptdist);
	  avdist += ptdist;
	}
    }
  avdist /= (double)(numsample*numsample);
  std::cout << "maxdist surf = " << maxdist << ", avdist = " << avdist << std::endl;
  
  surf->writeStandardHeader(file2);
  surf->write(file2);
}
