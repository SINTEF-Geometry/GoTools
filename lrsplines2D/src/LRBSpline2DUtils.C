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

#include <assert.h>
#include <stdexcept>
//#include <iostream> // @@ debug only
#include "GoTools/lrsplines2D/LRBSpline2DUtils.h"
#include "GoTools/lrsplines2D/BSplineUniUtils.h"
#include "GoTools/geometry/SplineUtils.h"
#include "GoTools/geometry/SplineCurve.h"
#include "GoTools/utils/QRFactorization.h"
#include "sislP.h"

//#define DEBUG

using namespace std;

using namespace Go;

namespace {

// return the multiplicity of the first knot in a knotvec
//------------------------------------------------------------------------------
inline int start_multiplicity(const vector<int>& v) 
//------------------------------------------------------------------------------
{
  assert(!v.empty());
  return find_if(v.begin(), v.end(), [&](int x) {return x != v.front();}) - v.begin();
}

// return the multiplicithy of the last knot in the knotvec
//------------------------------------------------------------------------------
inline int end_multiplicity(const vector<int>& v)
//------------------------------------------------------------------------------
{
  assert(!v.empty());
  return find_if(v.rbegin(), v.rend(), [&](int x) {return x != v.back();}) - v.rbegin();
}

// return the number of inner knots (counting multiplicities) in the knotvec
//------------------------------------------------------------------------------
int num_inner_knots(const vector<int>& v)
//------------------------------------------------------------------------------
{
  return (int)v.size() - start_multiplicity(v) - end_multiplicity(v);
}

// Find and return the index of the first knot in 'kvec1' that is not found in
// 'kvec2'.  There should be at least one such knot - otherwise an exception will
// be thrown.
//------------------------------------------------------------------------------
int find_uncovered_inner_knot(const vector<int>& kvec1, const vector<int>& kvec2)
//------------------------------------------------------------------------------
{
  const int m1 = start_multiplicity(kvec1);
  const int m2 = start_multiplicity(kvec2);
  const auto tmp = std::mismatch(kvec2.begin() + (m2 - 1), kvec2.end(), kvec1.begin() + (m1 - 1));

  if (tmp.second == kvec1.end())
    throw runtime_error("No uncovered inner knot found.");

  return *tmp.second;
}

  void extendSplineSpace(int pardir, int order, vector<double>& knots1,
			 vector<double>& knots2, bool at_start, bool at_end,
			 int kn, vector<Point>& coef, vector<double>& wgt);

  void removeExtraKnots(int pardir, int order, vector<double>& knots1, vector<double>& knots2,
			int kn, bool rat, vector<Point>& coef, vector<double>& wgt);

}; // end anonymous namespace

namespace Go
{

  // Derive the knotvector resulting from moving along the u-direction (if d == XFIXED) or 
  // v-direction (if d == YFIXED) from 'beg' to 'end', and  with multiplicities equal to 
  // the 'nu' value of the segment in the ortogonal direction, starting at 'orto_min' and 
  // extending to 'orto_max'.
  //------------------------------------------------------------------------------
  vector<int> 
  LRBSpline2DUtils::derive_knots(const Mesh2D& m, Direction2D d, int beg, int end, 
				 int orto_min, int orto_max)
  //------------------------------------------------------------------------------
  {
    vector<int> result;
    for (int pos = beg; pos <= end; ++pos) 
      {
	int start = m.nu(d, pos, orto_min, orto_max);
	result.insert(result.end(), start, pos); // 0 multiplicities will not be inserted
      }

    return result;
  }


//==============================================================================
  void LRBSpline2DUtils::split_several(const double* knotvals, const vector<int>& k_vec_in, const vector<int>& new_knots,
				       vector<int>& k_vec_out, vector<double>& b_spline_weigths)
//==============================================================================
  {
    int deg = (int)k_vec_in.size() - 2;
    int nmb_new_knots = (int)new_knots.size();

    // k_vec_out is resized to its final size, and k_vec_in is inserted at the beginning
    k_vec_out.resize(deg + 2 + nmb_new_knots);
    for (int i = 0; i <= deg + 1; ++i)
      k_vec_out[i] = k_vec_in[i];

    // b_spline_weigths is resized to its dinal size
    // 1.0 is inserted in the first position, 0.0 at the others. This is important, as the algorithm is
    // using the 0.0 after the end of the current weight list at each step in the insertions
    b_spline_weigths.resize(nmb_new_knots + 1);
    for (int i = 0; i <= nmb_new_knots; ++i)
      b_spline_weigths[i] = (i == 0) ? 1 : 0;

    // Insert the knots, one at a time
    for (int j = 0; j < nmb_new_knots; ++j)
      {
	int new_knot_idx = new_knots[j];
	double new_knot_val = knotvals[new_knot_idx];

	// first_geq_new_idx is the position in k_vec_out of the first knot index that is >= the new knot index
	int first_geq_new_idx = 0;
	for (;k_vec_out[first_geq_new_idx] < new_knot_idx; ++first_geq_new_idx);

	// insert_pos is the position in k_vec_out of the first knot index that is > the new knot index
	// This is the same as the insert position in k_vec_out of the new knot index
	int insert_pos = first_geq_new_idx;
	for (;k_vec_out[insert_pos] <= new_knot_idx; ++insert_pos);

	// Determine where to start changing the coefficients.
	// B-splines with their second-to-last knot before (or at) the inserted knot, are not affected, so they are skipped
	double prev_old_weigth = 0.0;
	int start_i = insert_pos - deg;
	if (start_i <= 0)
	  start_i = 0;
	else
	  prev_old_weigth = b_spline_weigths[start_i - 1];

	// Calculate the new B-spline coefficients
	for (int i = start_i; i <= j + 1; ++i)
	  {
	    double next_old_weigth = b_spline_weigths[i];
	    if (i >= first_geq_new_idx)
	      b_spline_weigths[i] = prev_old_weigth;
	    else
	      {
		double factor = (new_knot_val - knotvals[k_vec_out[i]]) / (knotvals[k_vec_out[i + deg]] - knotvals[k_vec_out[i]]);
		b_spline_weigths[i] = next_old_weigth * factor + prev_old_weigth * (1.0 - factor);
	      }
	    prev_old_weigth = next_old_weigth;
	  }

	// Insert the new knot
	for (int i = deg + j + 1; i >= insert_pos; --i)
	  k_vec_out[i + 1] = k_vec_out[i];
	k_vec_out[insert_pos] = new_knot_idx;
      }
  }

  
//==============================================================================
  void LRBSpline2DUtils::split_function(const LRBSpline2D& orig, 
					Direction2D d, 
					const double* const kvals,
					int new_knot_ix, 
					vector<unique_ptr<BSplineUniLR> >& bspline_vec1,
					vector<unique_ptr<BSplineUniLR> >& bspline_vec2,
					LRBSpline2D*& new_1,
					LRBSpline2D*& new_2)
//==============================================================================
{
  assert(new_knot_ix >= orig.suppMin(d) && new_knot_ix <= orig.suppMax(d));

#ifndef NDEBUG
  if (orig.rational())
  {
      ;//MESSAGE("Rational case under implementation, expect errors!");
  }
#endif

  // defining the following two constants for code readability purposes
  const int degree = orig.degree(d);
  const double new_kval = kvals[new_knot_ix];
  const double y1           = kvals[orig.suppMin(d)];
  const double y_deg_plus_2 = kvals[orig.suppMax(d)];
  const double y2           = kvals[orig.kvec(d)[1]];
  const double y_deg_plus_1 = kvals[orig.kvec(d)[degree]];

  // compute alpha_1 and alpha_2 multipliers
  const double a1 = (new_kval >= y_deg_plus_1) ? 1 : (new_kval - y1) / (y_deg_plus_1 - y1);
  const double a2 = (new_kval <= y2          ) ? 1 : (y_deg_plus_2 - new_kval) / (y_deg_plus_2 - y2);

  // compute new gamma coefficients
  const double g1 = orig.gamma() * a1;
  const double g2 = orig.gamma() * a2;
  
  //wcout << "Setting gamma to: " << g1 << " " << g2 << endl;
  
  // compute new control points
  const bool rat = orig.rational();
  // If rational case we incorporate the scaling into the weight.
  // @@sbr201301 But what about rational case and gamma differerent from 1.0?
  const Point c_g1 = (rat) ? orig.coefTimesGamma() : orig.coefTimesGamma() * a1;
  const Point c_g2 = (rat) ? orig.coefTimesGamma() : orig.coefTimesGamma() * a2;
//  const Point c_g2 = orig.coefTimesGamma() * a2;

  const double weight = orig.weight();
  // compute new weights
  const double w1 = (rat) ? a1*weight : 1.0;
  const double w2 = (rat) ? a2*weight : 1.0;

  // making new knotvector (copy old knotvector and insert the new knot at the correct place
  vector<int> kvec_new(orig.kvec(d));
  size_t kvec_size = kvec_new.size();
  kvec_new.insert(std::find_if(kvec_new.begin(), 
			       kvec_new.end(), 
			       [new_knot_ix](int ix) {return ix >= new_knot_ix;}),
		  new_knot_ix);
  
  // sorting out knotvec iterators
  const vector<int>::const_iterator k1_u = (d == XFIXED) ? kvec_new.begin() : orig.kvec(XFIXED).begin();
  const vector<int>::const_iterator k1_v = (d == XFIXED) ? orig.kvec(YFIXED).begin() : kvec_new.begin();
  const vector<int>::const_iterator k2_u = (d == XFIXED) ? k1_u + 1 : k1_u;
  const vector<int>::const_iterator k2_v = (d == XFIXED) ? k1_v     : k1_v + 1;

  // Identify univariate bspline
  BSplineUniLR *uni1_1=NULL, *uni1_2=NULL, *uni2_1=NULL, *uni2_2=NULL;
  if (d == XFIXED)
    {
      int ix = 0;
      bool found1 = 
	BSplineUniUtils::identify_bsplineuni(k1_u, k1_u+kvec_size, bspline_vec1, ix);
      if (!found1)
       {
	 // Must create univariate B-spline
	 BSplineUniLR *origuni = orig.getUnivariate(XFIXED);
	 BSplineUniLR *uninew = new BSplineUniLR(origuni->pardir(), origuni->degree(),
						 k1_u, origuni->getMesh());

	 // Insert in array
	 BSplineUniUtils::insert_univariate(bspline_vec1, uninew, ix);
       }
      uni1_1 = bspline_vec1[ix].get();
      bool found2 = 
	BSplineUniUtils::identify_bsplineuni(k2_u, k2_u+kvec_size, bspline_vec1, ix);
      if (!found2)
       {
	 // Must create univariate B-spline
	 BSplineUniLR *origuni = orig.getUnivariate(XFIXED);
	 BSplineUniLR *uninew = new BSplineUniLR(origuni->pardir(), origuni->degree(),
						 k2_u, origuni->getMesh());

	 // Insert in array
	 BSplineUniUtils::insert_univariate(bspline_vec1, uninew, ix);
       }
      uni1_2 = bspline_vec1[ix].get();
      uni2_1 = uni2_2 = orig.getUnivariate(YFIXED);
    }
  else
    {
      uni1_1 = uni1_2 = orig.getUnivariate(XFIXED);
      int ix = 0;
      bool found1 = 
	BSplineUniUtils::identify_bsplineuni(k1_v, k1_v+kvec_size, bspline_vec2, ix);
     if (!found1)
       {
	 // Must create univariate B-spline
	 BSplineUniLR *origuni = orig.getUnivariate(YFIXED);
	 BSplineUniLR *uninew = new BSplineUniLR(origuni->pardir(), origuni->degree(),
						 k1_v, origuni->getMesh());

	 // Insert in array
	 BSplineUniUtils::insert_univariate(bspline_vec2, uninew, ix);
       }
       uni2_1 = bspline_vec2[ix].get();
      bool found2 = 
	BSplineUniUtils::identify_bsplineuni(k2_v, k2_v+kvec_size, bspline_vec2, ix);
      if (!found2)
       {
	 // Must create univariate B-spline
	 BSplineUniLR *origuni = orig.getUnivariate(YFIXED);
	 BSplineUniLR *uninew = new BSplineUniLR(origuni->pardir(), origuni->degree(),
						 k2_v, origuni->getMesh());

	 // Insert in array
	 BSplineUniUtils::insert_univariate(bspline_vec2, uninew, ix);
       }
      uni2_2 = bspline_vec2[ix].get();
    }
  
  new_1 = new LRBSpline2D(c_g1, w1, uni1_1, uni2_1, g1, rat);
  new_1->setFixCoef(orig.coefFixed());
  new_2 = new LRBSpline2D(c_g2, w2, uni1_2, uni2_2, g2, rat);
  new_2->setFixCoef(orig.coefFixed());

}


//==============================================================================
// if 'b' can be split at least once in the mesh 'm', split it once, and return the 
// result through 'b1' and 'b2'.  The function never carries out more than one split, 
// even when several splits are possible.
void LRBSpline2DUtils::split_bspline(LRBSpline2D* b, const Mesh2D& mesh,
				     int mult1, int mult2,
				     vector<unique_ptr<BSplineUniLR> >& bspline_vec1,
				     vector<unique_ptr<BSplineUniLR> >& bspline_vec2,
				     vector<LRBSpline2D*>& bspl)
//==============================================================================
{
  bspl.push_back(b);
  for (size_t ki=0; ki<bspl.size(); )
    {
      LRBSpline2D* b1;
      LRBSpline2D* b2;
      bool split = try_split_once(*bspl[ki], mesh, mult1,  mult2,
				  bspline_vec1, bspline_vec2, b1, b2);
      if (split)
	{
	  bspl[ki] = b1;
	  bspl.push_back(b2);
	}
      else
	++ki;
    }
  
}

//==============================================================================
// if 'b' can be split at least once in the mesh 'm', split it once, and return the 
// result through 'b1' and 'b2'.  The function never carries out more than one split, 
// even when several splits are possible.
bool LRBSpline2DUtils::try_split_once(const LRBSpline2D& b, const Mesh2D& mesh,
				      int mult1, int mult2,
				      vector<unique_ptr<BSplineUniLR> >& bspline_vec1,
				      vector<unique_ptr<BSplineUniLR> >& bspline_vec2,
				      LRBSpline2D*& b1, 
				      LRBSpline2D*& b2)
//==============================================================================
{
  const int umin = b.suppMin(XFIXED);
  const int vmin = b.suppMin(YFIXED);
  const int umax = b.suppMax(XFIXED);
  const int vmax = b.suppMax(YFIXED);
  const int xmult = b.endmult_u(true) + b.endmult_u(false);
  const int ymult = b.endmult_v(true) + b.endmult_v(false);

  // @@ The assertions below should always hold if function is called with correct 
  // argument. When code is properly debugged and tested, they can be taken away for
  // efficiency (asserts should go away anyway when compiling in optimized mode).
  // Alternatively, if it is a concern that users might call this function with wrong 
  // argument, the assertions could be replaced by exception-throwing 'if'-statements.
  // if (umax - umin + xmult + mult1 - 3 >= b.degree(XFIXED)+1)
  //   {
      const vector<int> m_kvec_u = 
	derive_knots(mesh, XFIXED, umin, umax, vmin, vmax);
      if (!std::includes(m_kvec_u.begin(), m_kvec_u.end(), 
			 b.kvec(XFIXED).begin(), b.kvec(XFIXED).end()))
	THROW("B-spline knot vector not correct");

      if (num_inner_knots(m_kvec_u) > num_inner_knots(b.kvec(XFIXED))) {
	// Since we know that m_kvec_u contains more elements than b.kvec(XFIXED) and since
	// we know that the latter is included in the former, we know that there must be at least
	// one knot in 'm_kvec_u' that is not found in b.kvec(XFIXED).  We can therefore call
	// the following function without risking an exception to be thrown.
	const int new_ix = find_uncovered_inner_knot(m_kvec_u, b.kvec(XFIXED));

	split_function(b, XFIXED, mesh.knotsBegin(XFIXED), new_ix, bspline_vec1,
		       bspline_vec2, b1, b2);
	return true;
      }
      //    }

  // if (vmax - vmin + ymult + mult2 - 3 >= b.degree(YFIXED)+1)
  //   {
      const vector<int> m_kvec_v = 
	derive_knots(mesh, YFIXED, vmin, vmax, umin, umax);
      if (!std::includes(m_kvec_v.begin(), m_kvec_v.end(), 
			 b.kvec(YFIXED).begin(), b.kvec(YFIXED).end()))
	THROW("B-spline knot vector not correct");

      if (num_inner_knots(m_kvec_v) > num_inner_knots(b.kvec(YFIXED))) {
	// same comment as above
	const int new_ix = find_uncovered_inner_knot(m_kvec_v, b.kvec(YFIXED));
	split_function(b, YFIXED, mesh.knotsBegin(YFIXED), new_ix, bspline_vec1,
		       bspline_vec2, b1, b2);
	return true;
      }
      //  } 

  // No splits possible
  return false;
}



//==============================================================================

void LRBSpline2DUtils::elevatedBSplines(const LRBSpline2D& b, int raise_u, int raise_v,
					vector<unique_ptr<BSplineUniLR> >& bspline_vec1,
					vector<unique_ptr<BSplineUniLR> >& bspline_vec2,
					const Mesh2D *mesh,
					vector<LRBSpline2D*>& elevated)
//==============================================================================
{
  if (bspline_vec1.size() == 0 && bspline_vec2.size() == 0)
    return; // Missing mesh

#ifdef DEBUG
  std::cout << "Degree elevation of B-spline" << std::endl;
#endif

  int num_bspl = (int)elevated.size();
  BSplineUniLR *bspline_u = b.getUnivariate(XFIXED);
  BSplineUniLR *bspline_v = b.getUnivariate(YFIXED);
  bool rat = b.rational();
  int dim = b.dimension();

#ifdef DEBUG
  int numsample = 6;
  double umin = b.umin();
  double umax = b.umax();
  double vmin = b.vmin();
  double vmax = b.vmax();
  double udel = (umax - umin)/(double)(numsample-1);
  double vdel = (vmax - vmin)/(double)(numsample-1);
  double upar=umin, vpar=vmin;
  vector<Point> pts1(numsample*numsample);
  if (!rat)
    {
      for (int kb=0; kb<numsample; ++kb, vpar+=vdel)
	{
	  vpar = std::min(vpar, vmax);
	  upar = umin;
	  for (int ka=0; ka<numsample; ++ka, upar+=udel)
	    {
	      upar = std::min(upar, umax);
	      pts1[kb*numsample+ka] = b.eval(upar, vpar, 0, 0, (ka==numsample-1), (kb==numsample-1));
	    }
	}
    }
#endif
  
  // Number of elements
  int num_el1 = bspline_u->numElements();
  int num_el2 = bspline_v->numElements();

  int kn1 = 1, kn2 = 1;
  Point coef0 = b.coefTimesGamma();
  double wgt0 = rat? b.weight() : 1.0;
  double gamma0 = b.gamma();
  coef0 *= wgt0;
  
  vector<double> wgt1(1, wgt0);
  Point zero(dim);
  zero.setValue(0.0);
  vector<Point> coef1(1, coef0);
  if (raise_u > 0)
    {
      // Compute Bezier extraction vector in the first parameter directions
      vector<double> bvec1 = bspline_u->getBezierExtractVal();
      kn1 = (int)bvec1.size();

      // Compute Bezier extraction coefficients including weights and gamma
      // u-direction
      coef1.resize(kn1);
      wgt1.resize(kn1, 1.0);
      for (int ka=0; ka<kn1; ++ka)
	{
	  coef1[ka] = bvec1[ka]*coef0;
	  wgt1[ka] = rat ? bvec1[ka]*wgt0 : 1.0;
	}
    }
  
  vector<Point> coef2;
  vector<double> wgt2;
  if (raise_v > 0)
    {
      // v-direction
      vector<double> bvec2 = bspline_v->getBezierExtractVal();
      kn2 = (int)bvec2.size();
      
      coef2.resize(kn1*kn2);
      wgt2.resize(kn1*kn2, 1.0);
      for (int kb=0, kc=0; kb<kn2; ++kb)
	for (int ka=0; ka<kn1; ++ka, ++kc)
	  {
	    coef2[kc] = bvec2[kb]*coef1[ka];
	    wgt2[kc] = rat ? bvec2[kb]*wgt1[ka] : 1.0;
	  }
    }
  else
    {
      std::swap(coef1, coef2);
      std::swap(wgt1, wgt2);
    }

  int deg1 = bspline_u->degree();
  int deg2 = bspline_v->degree();

  // Degree elevate
  // u-direction
  int nn2 = num_el1*kn2;
  for (int kd=0; kd<raise_u; ++kd)
    {
      int kn = kn1 + kd*num_el1;
      vector<Point> tmp_coef(coef2.size()+nn2);
      vector<double> tmp_wgt(wgt2.size()+nn2, 1.0);
      for (int kb=0, ka=0, ka2=0; kb<kn2; ++kb)
	{
	  for (int kc=0; kc<num_el1; ++kc)
	    {
	      tmp_coef[ka] = coef2[ka2];
	      tmp_wgt[ka] = rat ? wgt2[ka2] : 1.0;
	      ++ka;
	      ++ka2;
	      for (int km=1; km<=deg1+kd; ++km, ++ka, ++ka2)
		{
		  double alfa = (double)km/(double)(deg1+kd+1);
		  tmp_coef[ka] = alfa*coef2[ka2-1] +  (1.0-alfa)*coef2[ka2];
		  tmp_wgt[ka] = rat ?
		    alfa*wgt2[ka2-1] + (1.0-alfa)*wgt2[ka2] : 1.0;
		}
	      --ka2;
	      tmp_coef[ka] = coef2[ka2];
	      tmp_wgt[ka] = rat ? wgt2[ka2] : 1.0;
	      ++ka;
	      ++ka2;
	    }
	}
      std::swap(coef2, tmp_coef);
      std::swap(wgt2, tmp_wgt);
    }

  // v-direction
  kn1 += raise_u*num_el1;
  int nn1 = num_el2*kn1;
  for (int kd=0; kd<raise_v; ++kd)
    {
      int kn = kn2 + kd*num_el2;
      vector<Point> tmp_coef(coef2.size()+nn1);
      vector<double> tmp_wgt(wgt2.size()+nn1, 1.0);
      for (int ka=0; ka<kn1; ++ka)
	{
	  for (int kc=0, kb=0, kb2=0; kc<num_el2; ++kc)
	    {
	      tmp_coef[kb*kn1+ka] = coef2[kb2*kn1+ka];
	      tmp_wgt[kb*kn1+ka] = rat ? wgt2[kb2*kn1+ka] : 1.0;
	      ++kb;
	      ++kb2;
	      for (int km=1; km<=deg2+kd; ++km, ++kb, ++kb2)
		{
		  double alfa = (double)km/(double)(deg2+kd+1);
		  tmp_coef[kb*kn1+ka] = alfa*coef2[(kb2-1)*kn1+ka] +
		    (1.0-alfa)*coef2[kb2*kn1+ka];
		  tmp_wgt[kb*kn1+ka] = rat ?
		    alfa*wgt2[(kb2-1)*kn1+ka] + (1.0-alfa)*wgt2[kb2*kn1+ka] : 1.0;
		}
	      --kb2;
	      tmp_coef[kb*kn1+ka] = coef2[kb2*kn1+ka];
	      tmp_wgt[kb*kn1+ka] = rat ? wgt2[kb2*kn1+ka] : 1.0;
	      ++kb;
	      ++kb2;
	    }
	}
      std::swap(coef2, tmp_coef);
      std::swap(wgt2, tmp_wgt);
    }

  // Compute coefficients of the elevated B-splines
  // First define knot vectors of the final B-splines
  vector<double> knots1 = (raise_u > 0) ? bspline_u->getElevatedKnots(raise_u) :
    bspline_u->getKnots();
  vector<double> knots2 = (raise_v > 0) ? bspline_v->getElevatedKnots(raise_v) :
    bspline_v->getKnots();

  // Knot vector of the Bezier segments patch
  int order1 = bspline_u->degree() + 1 + raise_u;
  int order2 = bspline_v->degree() + 1 + raise_v;
  vector<double> knots1_2 = (raise_u > 0) ? bspline_u->getMultipleKnots(order1) :
    bspline_u->getKnots();
  vector<double> knots2_2 = (raise_v > 0) ? bspline_v->getMultipleKnots(order2) :
    bspline_v->getKnots();

  int in1 = (int)knots1.size() - order1;
  int in1_2 = (int)knots1_2.size() - order1;
  int in2 = (int)knots2.size() - order2;
  int in2_2 = (int)knots2_2.size() - order2;

  // Extend spline space to avoid knot removal at the start and ends of the knot vector
  int nu1 = 0, nu2 = 0, nv1 = 0, nv2 = 0;
  if (raise_u > 0 && (bspline_u->endmult(true) < deg1+1 ||
		      bspline_u->endmult(false) < deg1+1))
    {
      bool at_start = (bspline_u->endmult(true) < deg1+1);
      bool at_end = (bspline_u->endmult(false) < deg1+1);
      extendSplineSpace(1, order1, knots1, knots1_2, at_start, at_end,
			in2_2, coef2, wgt2);
      
      if (at_start)
	nu1 = order1;
      if (at_end)
	nu2 = order1;
      in1 = (int)knots1.size() - order1;
      in1_2 = (int)knots1_2.size() - order1;
   }
      
  if (raise_v > 0 && (bspline_v->endmult(true) < deg2+1 ||
		      bspline_v->endmult(false) < deg2+1))
    {
      bool at_start = (bspline_v->endmult(true) < deg2+1);
      bool at_end = (bspline_v->endmult(false) < deg2+1);
      extendSplineSpace(2, order2, knots2, knots2_2, at_start, at_end,
			in1_2, coef2, wgt2);
      
      if (at_start)
	nv1 = order2;
      if (at_end)
	nv2 = order2;
      in2 = (int)knots2.size() - order2;
      in2_2 = (int)knots2_2.size() - order2;
   }
  
  if (raise_u > 0)
    {
      // Remove superflous knots in the u-direction
      removeExtraKnots(1, order1, knots1, knots1_2, in2_2, rat, coef2, wgt2);
    }

  if (raise_v > 0)
    {
      // Remove superflous knots in the v-direction
      removeExtraKnots(2, order2, knots2, knots2_2, in1, rat, coef2, wgt2);
    }
      
  
  // Define elevated B-splines
  int n1 = (int)knots1.size() - nu1 - nu2 - order1;
  int n2 = (int)knots2.size() - nv1 - nv2 - order2;
  int ix1=-1, ix2=-1;
  double fuzzy = 1.0e-9;
  vector<int> etix1(order1+1), etix2(order2+1);
  vector<BSplineUniLR*> vec1(n1), vec2(n2);

  for (int kb=nv1; kb+order2<(int)knots2.size()-nv2; ++kb)
    {
      for (int kc=0; kc<=order2; ++kc)
	etix2[kc] = mesh->getKnotIdx(YFIXED, knots2[kb+kc], fuzzy);
      bool found2 =
	BSplineUniUtils::identify_bsplineuni(etix2.begin(), etix2.end(), bspline_vec2, ix2);
      if (!found2)
	{
	  BSplineUniLR *tmpb = new BSplineUniLR(2, order2-1, &etix2[0], mesh);
	  BSplineUniUtils::insert_univariate(bspline_vec2, tmpb, ix2);
	}
      vec2[kb-nv1] = bspline_vec2[ix2].get();
      
      for (int ka=nu1; ka+order1<(int)knots1.size()-nu2; ++ka)
	{
	  if (kb == nv1)
	    {
	      for (int kc=0; kc<=order1; ++kc)
		etix1[kc] = mesh->getKnotIdx(XFIXED, knots1[ka+kc], fuzzy);
	      bool found1 =
		BSplineUniUtils::identify_bsplineuni(etix1.begin(), etix1.end(), bspline_vec1, ix1);
	      if (!found1)
		{
		  BSplineUniLR *tmpb = new BSplineUniLR(1, order1-1, &etix1[0], mesh);
		  BSplineUniUtils::insert_univariate(bspline_vec1, tmpb, ix1);
		}
	      vec1[ka-nu1] = bspline_vec1[ix1].get();
	    }
	  
	  int ix = kb*in1 + ka;
	  double wfac = rat ? wgt2[ix] : 1.0;
	  elevated.push_back(new LRBSpline2D(coef2[ix]/wfac, wgt2[ix], vec1[ka-nu1],
					     vec2[kb-nv1], gamma0, rat));
	}
    }

#ifdef DEBUG
  if (elevated.size()-num_bspl != n1*n2)
    std::cout << "Number mismatch" << std::endl;
#endif

  // Compute scaling factors (gamma)
  bool  OKgamma = true;
  if (n1 > 1)
    {
      vector<double> ls(n1*n1);
      vector<double> rs(n1);
      vector<int> nl(n1);
      double tp;
      int kstat = 0;
      for (int kb=0; kb<n1; ++kb)
	{
	  tp = vec1[kb]->getGrevilleParameter();
	  for (int ka=0; ka<n1; ++ka)
	    ls[kb*n1+ka] = vec1[ka]->evalBasisFunc(tp);
	  rs[kb] = bspline_u->evalBasisFunc(tp);
	  nl[kb] = kb;
	}
      s6lufacp(&ls[0], &nl[0], n1, &kstat);
      s6lusolp(&ls[0], &rs[0], &nl[0], n1, &kstat);
      if (kstat != 0)
	OKgamma = false;
      for (int kb=0; kb<n2; ++kb)
	for (int ka=0; ka<n1; ++ka)
	  elevated[num_bspl+kb*n1+ka]->gamma() *= rs[ka];
      int stop_break = 1;
    }

   if (n2 > 1)
    {
      vector<double> ls(n2*n2);
      vector<double> rs(n2);
      vector<int> nl(n2);
      double tp;
      int kstat = 0;
      for (int kb=0; kb<n2; ++kb)
	{
	  tp = vec2[kb]->getGrevilleParameter();
	  for (int ka=0; ka<n2; ++ka)
	    ls[kb*n2+ka] = vec2[ka]->evalBasisFunc(tp);
	  rs[kb] = bspline_v->evalBasisFunc(tp);
	  nl[kb] = kb;
	}
      s6lufacp(&ls[0], &nl[0], n2, &kstat);
      s6lusolp(&ls[0], &rs[0], &nl[0], n2, &kstat);
      if (kstat != 0)
	OKgamma = false;
      for (int kb=0; kb<n2; ++kb)
	for (int ka=0; ka<n1; ++ka)
	  elevated[num_bspl+kb*n1+ka]->gamma() *= rs[kb];
      int stop_break = 1;
    }

   if (!OKgamma)
     {
       // Fallback. Works if coeffient different from zero
       double len0 = coef0.length();
       for (int kc=num_bspl; kc<(int)elevated.size(); ++kc)
	 {
	   Point cf = elevated[kc]->coefTimesGamma();
	   double len = cf.length();
	   double gfac = (len0>len && len0>1.0e-20) ? len/len0 : 0.0;
	   elevated[kc]->gamma() = gamma0*gfac;;
	 }
     }
	   
       
     
#ifdef DEBUG
  if (!rat)
    {
      upar=umin, vpar=vmin;
      vector<Point> pts6(numsample*numsample);
      double maxdist6=0.0, avdist6=0.0;
      for (int kb=0; kb<numsample; ++kb, vpar+=vdel)
	{
	  upar = umin;
	  vpar = std::min(vpar, vmax);
	  for (int ka=0; ka<numsample; ++ka, upar+=udel)
	    {
	      double bval0 = b.evalBasisFunction(upar, vpar, 0, 0,
						 ka==numsample-1, kb==numsample-1);
	      double bval1 = 0.0;
	      upar = std::min(upar, umax);
	      pts6[kb*numsample+ka].resize(dim);
	      pts6[kb*numsample+ka].setValue(0.0);
	      for (int kc=num_bspl; kc<(int)elevated.size(); ++kc)
		{
		  pts6[kb*numsample+ka] += elevated[kc]->eval(upar, vpar, 0, 0,
							      ka==numsample-1, kb==numsample-1);
		  bval1 += elevated[kc]->evalBasisFunction(upar, vpar, 0, 0,
							   ka==numsample-1, kb==numsample-1);
		}
	      double ptdist = pts6[kb*numsample+ka].dist(pts1[kb*numsample+ka]);
	      maxdist6 = std::max(maxdist6, ptdist);
	      avdist6 += ptdist;
	    }
	}
      avdist6 /= (double)(numsample*numsample);
      std::cout << "maxdist = " << maxdist6 << ", avdist = " << avdist6 << std::endl;
    }
#endif
  
  int stop_break = 1;
}

} // end namespace Go

namespace {
  
void extendSplineSpace(int pardir, int order, vector<double>& knots1,
		       vector<double>& knots2, bool at_start, bool at_end,
		       int kn, vector<Point>& coef, vector<double>& wgt)
{
  int dim = coef[0].dimension();
  Point zero(dim);
  zero.setValue(0.0);

  vector<Point> coef2;
  vector<double> wgt2;

  int in1 = knots1.size() - order;
  int in2 = knots2.size() - order;
  double del = (knots1[knots1.size()-1] - knots1[0])/(double)(in1);

  if (pardir == 1)
    {
      vector<Point> cf(order, zero);
      vector<double> wt(order, 1.0);
      for (int kb=0; kb<kn; ++kb)
	{
	  if (at_start)
	    {
	      coef2.insert(coef2.end(), cf.begin(), cf.end());
	      wgt2.insert(wgt2.end(), wt.begin(), wt.end());
	    }
	  coef2.insert(coef2.end(), coef.begin()+kb*in2, coef.begin()+(kb+1)*in2);
	  wgt2.insert(wgt2.end(), wgt.begin()+kb*in2, wgt.begin()+(kb+1)*in2);
	  if (at_end)
	    {
	      coef2.insert(coef2.end(), cf.begin(), cf.end());
	      wgt2.insert(wgt2.end(), wt.begin(), wt.end());
	    }
	}
    }
  else
    {
      vector<Point> cf(order*kn, zero);
      vector<double> wt(order*kn, 1.0);
      if (at_start)
	{
	  coef2.insert(coef2.end(), cf.begin(), cf.end());
	  wgt2.insert(wgt2.end(), wt.begin(), wt.end());
	}
      coef2.insert(coef2.end(), coef.begin(), coef.end());
      wgt2.insert(wgt2.end(), wgt.begin(), wgt.end());
      if (at_end)
 	{
	  coef2.insert(coef2.end(), cf.begin(), cf.end());
	  wgt2.insert(wgt2.end(), wt.begin(), wt.end());
	}
    }

  std::swap(coef2, coef);
  std::swap(wgt2, wgt);
  if (at_start)
    {
      double val = knots1[0] - del;
      for (int ka=0; ka<order; ++ka)
	{
	  knots1.insert(knots1.begin(), val);
	  knots2.insert(knots2.begin(), val);
	}
    }

  if (at_end)
    {
      double val = knots1[knots1.size()-1] + del;
      for (int ka=0; ka<order; ++ka)
	{
	  knots1.push_back(val);
	  knots2.push_back(val);
	}
    }
}
  
void removeExtraKnots(int pardir, int order, vector<double>& knots1, vector<double>& knots2,
		      int kn, bool rat, vector<Point>& coef, vector<double>& wgt)
{
  int dim = coef[0].dimension();
  int kdim = dim + rat;
  int in1 = knots1.size() - order;
  int in2 = knots2.size() - order;

  // Remove superflous knots, one by one
  // First make high-dimensional curve
  int ix2;
  vector<double> cf(kn*in2*kdim);
  for (int ka=0, ix=0; ka<in2; ++ka)
    for (int kb=0; kb<kn; ++kb, ++ix)
      {
	ix2 = (pardir == 1) ? kb*in2+ka : ix;
	for (int kc=0; kc<dim; ++kc)
	  cf[ix*kdim+kc] = coef[ix2][kc]; 
	if (rat)
	  cf[ix*kdim+dim] =  wgt[ix2];
      }
  shared_ptr<SplineCurve> bigcv(new SplineCurve(in2, order, &knots2[0],
						&cf[0], kn*kdim));

  // Knots to remove
  vector<double> new_knots;
  std::set_difference(knots2.begin(), knots2.end(), knots1.begin(),
		      knots1.end(),
		      std::inserter(new_knots, new_knots.begin()));

  // Do remve
  for (size_t ki=0; ki<new_knots.size(); ++ki)
    {
      bigcv->removeKnot(new_knots[ki]);
    }
 
  // Collect coefficients and possible weights
  int in12 = in1*kn;
  vector<Point> coef2(in12);
  vector<double> wgt2(in12, 1.0);
  vector<double>::iterator cv_it = bigcv->coefs_begin();
  for (int ka=0, ix=0; ka<in1; ++ka)
    for (int kb=0; kb<kn; ++kb, ++ix, cv_it+=kdim)
      {
	ix2 = (pardir == 1) ? kb*in1+ka : ix;
	coef2[ix2].resize(dim);
	for (int kc=0; kc<dim; ++kc)
	 coef2[ix2][kc] = cv_it[kc];
	if (rat)
	    wgt2[ix2] = cv_it[dim];
      }

  std::swap(coef, coef2);
  std::swap(wgt, wgt2);
}
  
}; // end anonymous namespace
