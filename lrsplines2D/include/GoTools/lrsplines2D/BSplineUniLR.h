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

#ifndef BSPLINEUNILR_H
#define BSPLINEUNILR_H

#include <vector>
#include <assert.h>

#include "GoTools/lrsplines2D/MeshLR.h"
#include "GoTools/utils/checks.h"
#include "GoTools/utils/StreamUtils.h"
#include "GoTools/geometry/Streamable.h"

namespace Go
{

  /// Univariate B-spline from which the bivariate B-splines are constructed by
  /// a tensor product operation
class BSplineUniLR : public Streamable
//==============================================================================
{
 public:

  // ---------------------------------------------------------
  // --- CONSTRUCTORS, READING, WRITING AND SWAP FUNCTIONS --- 
  // ---------------------------------------------------------

  /// Constructor to create an empty (invalid) BSplineUniLR
  BSplineUniLR()
    : count_(0)
    { }; 

  /// Constructor
  /// \param pardir the direcion (1/2) of this basis in the bivariate B-spline
  /// \param deg polynomial degree
  /// \param kvec_start iterator to start of vector of indices to knots belonging
  /// to this function
  /// \param mesh the mesh where the actual knot values can be fetched given their indices
  template<typename Iterator>
    BSplineUniLR(int pardir, int deg, 
		 Iterator kvec_start, const MeshLR* mesh)
    : pardir_(pardir), kvec_(kvec_start, kvec_start + deg + 2),
    mesh_(mesh), count_(0)
    {}

  /// Copy constructor
  BSplineUniLR(const BSplineUniLR& rhs);

  /// Swap the contents of two BSplineUniLRs
  void swap(BSplineUniLR& rhs) 
  {
    kvec_.swap(rhs.kvec_);
    std::swap(pardir_, rhs.pardir_);
  }

  /// Destructor
  ~BSplineUniLR() 
    {  
      //std::cout << "Delete LRBSpline " << this << std::endl;
    }; 

  /// Write the BSplineUniLR to a stream
  virtual void write(std::ostream& os) const;
  
  /// Read the BSplineUniLR from a stream
  virtual void read(std::istream& is);

  // ---------------------------
  // --- EVALUATION FUNCTION ---
  // ---------------------------

  /// Evaluate value of basis function in the parameter par
  double evalBasisFunc(double par) const;

  /// Evaluate one specified derivate in the parameter par
  double evalBasisFunction(double par, int deriv = 0,
			   bool at_end = false) const;

  /// Evaluate value and a number of derivatives in the parameter par.
  /// Note that the function is tested only up to and including deriv=3.
  /// For higher order derivatives use evalBasisFunction
  void evalBasisFunctions(double par, int deriv, double der[],
			  bool at_end = false) const;

 
  // -----------------------
  // --- QUERY FUNCTIONS ---
  // -----------------------

  /// Parameter direction (1/2)
  int pardir() const
  {
    return pardir_;
  }

  /// Access the BSplineUni's knot vector in the given direction.  (The knot vectors
  /// only contain incices to an external, shared vector of knot values).
  const std::vector<int>& kvec() const 
  {return kvec_;}
  /// Access the BSplineUni's knot vector in the given direction.  (The knot vectors
  /// only contain incices to an external, shared vector of knot values).
  const std::vector<int>& kvec_const() const 
  {return kvec_;}
  /// Return reference to the BSplineUni's knot vector in the given direction.  (The knot vectors
  /// only contain incices to an external, shared vector of knot values).
  std::vector<int>& kvec()       
    {return kvec_;}

  /// Get the polynomial degree of the spline.
  const int degree() const 
	{return (int)kvec().size() - 2;}  

  /// Get the index to the knot that defines the start of the LRBSpline2D's support.
  // (The vector of the actual knot values is stored outside of the LRBSpline2D, as it 
  // is shared among many LRBSpline2Ds).
  const int suppMin() const 
  {return kvec().front();}
  /// Get the index to the knot that defines the end of the LRBSpline2D's support.
  const int suppMax() const 
  {return kvec().back();}

  /// Information about start of the parameter interval covered by this B-spline
  double min() const 
  { 
    return mesh_->kval(pardir_, kvec_[0]);
  };
  /// Information about end of the parameter interval covered by this B-spline
  double max() const 
  { 
    return mesh_->kval(pardir_, kvec_[kvec_.size()-1]);
  };

  /// Knot value corresponding to a given knot index
  double knotval(int kn) const
  {
    return mesh_->kval(pardir_, kn);
  }

  /// All knot values
  std::vector<double> getKnots() const
  {
    std::vector<double> knots(kvec_.size());
    for (int ki=0; ki<(int)kvec_.size(); ++ki)
      knots[ki] = mesh_->kval(pardir_, kvec_[ki]);
    return knots;
  }

  /// Knot values without multiplicity
  std::vector<double> getUniqueKnots() const
  {
    std::vector<double> knots;
    for (int ki=0; ki<(int)kvec_.size(); ++ki)
      if (ki==0 || kvec_[ki] > kvec_[ki-1])
	knots.push_back(mesh_->kval(pardir_, kvec_[ki]));
    return knots;
  }

  /// Knots with prescribed multiplicity
  std::vector<double> getMultipleKnots(int mult) const
  {
    std::vector<double> knots;
    for (int ki=0; ki<(int)kvec_.size(); ++ki)
      {
	if (ki==0 || kvec_[ki] > kvec_[ki-1])
	  {
	    for (int kj=0; kj<mult; ++kj)
	      knots.push_back(mesh_->kval(pardir_, kvec_[ki]));
	  }
      }
    return knots;
  }

  /// Knots with multiplicity increased with raise
  std::vector<double> getElevatedKnots(int raise) const
  {
    std::vector<double> knots;
    for (int ki=0; ki<(int)kvec_.size(); ++ki)
      {
	double kval = mesh_->kval(pardir_, kvec_[ki]);
	if (ki==0 || kvec_[ki] > kvec_[ki-1])
	  {
	    for (int kj=0; kj<raise; ++kj)
	      knots.push_back(kval);
	  }
	knots.push_back(kval);
      }
    return knots;
  }
  
  /// Number of non-degenerate knot intervals
  int numElements()
  {
    int num = 0;
    for (size_t ki=1; ki<kvec_.size(); ++ki)
      if (kvec_[ki] > kvec_[ki-1])
	num++;

    return num;
  }
 
  /// Count multiplicity in the end of the B-spline
  int endmult(bool atstart) const;

  /// Query whether the parameter speficied by the knots indexed by 'ix'
  /// is covered by the support of this BSplineUniLR.  
  bool coversPar(int ix) const { 
    return (ix >= suppMin() &&  ix < suppMax());
  }

  /// Check if the knot indexed by ix is used in the B-spline description
  bool useKnot(int ix) const {
    std::vector<int>::const_iterator it = 
      std::find(kvec_.begin(), kvec_.end(), ix);
    return (it != kvec_.end());
  }

  /// Return the Greville parameter corresponding to this function
  double getGrevilleParameter() const;

  /// Check if the support of this B-spline overlaps the given interval ([pmin,pmax])
  bool overlaps(double pmin, double pmax) const; 

  /// Set the mesh corresponding to this B-spline
  /// Note! Not expected to be used externally
  void setMesh(const MeshLR* mesh)
  {
    mesh_ = mesh;
  }

  /// Get the mesh corresponding to this B-spline
  const MeshLR* getMesh()
  {
    return mesh_;
  }

  /// Set the parameter direction corresponding to this B-spline
  /// Note! Not expected to be used externally
  void setPardir(int pardir)
  {
    pardir_ = pardir;
  }

  /// Update knot indices. Used in the process of refining an LR B-spline surface or volume.
  /// Note! Not expected to be used externally
  void subtractKnotIdx(int del);

  /// Reverse parameter direction of B-spline. Called by LR B-spline surface or volume
  void reverseParameterDirection();

  /// Increase degree. NB! Not to be used independently. 
  void elevatedBsplines(int raise, const MeshLR* mesh,
			std::vector<BSplineUniLR*>& elevated);

  std::vector<double> getBezierExtractVal();

  
  // -----------------
  // --- OPERATORS ---
  // -----------------

  /// Operator defining a partial ordering of LRBSpline2Ds.
  int operator<(const BSplineUniLR& rhs) const;

  /// Equality operator
  bool operator==(const BSplineUniLR& rhs) const;


  /// Increase instance counter
  void incrCount() const
  {
    count_++;
  }

  /// Decrease counter
  void decrCount() const
  {
    count_--;
  }

  /// Return instance counter
  int getCount() const
  {
    return count_;
  }

    private:
  int pardir_;
  std::vector<int> kvec_;
  const MeshLR *mesh_; // Information about global knot vectors and multiplicities

  mutable int count_;

    }; // end class LRBSpline2D

  inline std::ostream& operator<<(std::ostream& os, const BSplineUniLR& b) 
  {b.write(os); return os;}
  inline std::istream& operator>>(std::istream& is, BSplineUniLR& b) 
  {b.read (is); return is;}

  inline int BSplineUniLR::operator<(const BSplineUniLR& rhs) const
  { return compare_seq(kvec_.begin(), kvec_.end(), rhs.kvec_.begin(), rhs.kvec_.end()); }

}; // end namespace Go

#endif
