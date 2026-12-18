/*
Licensed to the Apache Software Foundation (ASF) under one
or more contributor license agreements. See the NOTICE file
distributed with this work for additional information
regarding copyright ownership. The ASF licenses this file
to you under the Apache License, Version 2.0 (the
"License"); you may not use this file except in compliance
with the License. You may obtain a copy of the License at
  http://www.apache.org/licenses/LICENSE-2.0
Unless required by applicable law or agreed to in writing,
software distributed under the License is distributed on an
"AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY
KIND, either express or implied. See the License for the
specific language governing permissions and limitations
under the License.
*/

#pragma once

// REBO switching functions and splines (Sp, Sp2, Sp5th, Spbicubic, Sptricubic, gSpline, PijSpline, piRCSpline,
// TijSpline), host and device. Units of the potential file (eV, ang).

#include <cmath>
#include <onika/cuda/cuda.h>

#include "rebo_params.h"

namespace exaStamp
{
  // ===========================================================================
  // REBO helper functions
  // ===========================================================================

  ONIKA_HOST_DEVICE_FUNC ONIKA_ALWAYS_INLINE static double rebo_Sp(double Xij, double Xmin, double Xmax, double &dX)
  {
    double cutoff;

    const double t = (Xij - Xmin) / (Xmax - Xmin);
    if (t <= 0.0)
    {
      cutoff = 1.0;
      dX = 0.0;
    }
    else if (t >= 1.0)
    {
      cutoff = 0.0;
      dX = 0.0;
    }
    else
    {
      cutoff = 0.5 * (1.0 + cos(t * M_PI));
      dX = (-0.5 * M_PI * sin(t * M_PI)) / (Xmax - Xmin);
    }
    return cutoff;
  };

  // Cubic switching function — used for Tij planarity (thmin=-1, thmax=-0.995)
  ONIKA_HOST_DEVICE_FUNC ONIKA_ALWAYS_INLINE static double rebo_Sp2(double Xij, double Xmin, double Xmax, double &dX)
  {
    double cutoff;

    const double t = (Xij - Xmin) / (Xmax - Xmin);
    if (t <= 0.0)
    {
      cutoff = 1.0;
      dX = 0.0;
    }
    else if (t >= 1.0)
    {
      cutoff = 0.0;
      dX = 0.0;
    }
    else
    {
      cutoff = (1.0 - (t * t * (3.0 - 2.0 * t)));
      dX = 6.0 * (t * t - t) / (Xmax - Xmin);
    }
    return cutoff;
  };

  // fp_t: working precision of the polynomial evaluation (double by default, float for the mixed-precision variant)
  template <class fp_t = double>
  ONIKA_HOST_DEVICE_FUNC ONIKA_ALWAYS_INLINE static fp_t rebo_Sp5th(fp_t x, const double *c, fp_t &df)
  {
    fp_t f = fp_t(c[5]) * x;
    fp_t d = fp_t(5.0) * fp_t(c[5]) * x;
    f += fp_t(c[4]);
    d += fp_t(4.0) * fp_t(c[4]);
    f *= x;
    d *= x;
    f += fp_t(c[3]);
    d += fp_t(3.0) * fp_t(c[3]);
    f *= x;
    d *= x;
    f += fp_t(c[2]);
    d += fp_t(2.0) * fp_t(c[2]);
    f *= x;
    d *= x;
    f += fp_t(c[1]);
    d += fp_t(c[1]);
    f *= x;
    f += fp_t(c[0]);
    df = d;
    return f;
  }

  // 2D bicubic: f(x,y) = sum_{i,j=0}^{3} c[i*4+j] * x^i * y^j
  template <class fp_t = double>
  ONIKA_HOST_DEVICE_FUNC ONIKA_ALWAYS_INLINE static fp_t rebo_Spbicubic(fp_t x, fp_t y, const double *coeffs, fp_t df[2])
  {
    fp_t f, xn, yn, xn1, yn1, c;
    int i, j;

    f = 0.0;
    df[0] = 0.0;
    df[1] = 0.0;

    xn = 1.0;
    for (i = 0; i < 4; i++)
    {
      yn = 1.0;
      for (j = 0; j < 4; j++)
      {
        c = fp_t(coeffs[i * 4 + j]);

        f += c * xn * yn;
        if (i > 0)
          df[0] += c * fp_t(i) * xn1 * yn;
        if (j > 0)
          df[1] += c * fp_t(j) * xn * yn1;

        yn1 = yn;
        yn *= y;
      }
      xn1 = xn;
      xn *= x;
    }

    return f;
  }

  // 3D tricubic: f(x,y,z) = sum_{i,j,k=0}^{3} c[16i+4j+k] * x^i * y^j * z^k
  template <class fp_t = double>
  ONIKA_HOST_DEVICE_FUNC ONIKA_ALWAYS_INLINE static fp_t rebo_Sptricubic(fp_t x, fp_t y, fp_t z, const double *coeffs, fp_t df[3])
  {
    fp_t f, ir, jr, kr, xn, yn, zn, xn1, yn1, zn1, c;
    int i, j, k;

    f = 0.0;
    df[0] = 0.0;
    df[1] = 0.0;
    df[2] = 0.0;

    xn = 1.0;
    for (i = 0; i < 4; i++)
    {
      ir = fp_t(i);
      yn = 1.0;
      for (j = 0; j < 4; j++)
      {
        jr = fp_t(j);
        zn = 1.0;
        for (k = 0; k < 4; k++)
        {
          kr = fp_t(k);
          c = fp_t(coeffs[16 * i + 4 * j + k]);
          f += c * xn * yn * zn;
          if (i > 0)
            df[0] += c * ir * xn1 * yn * zn;
          if (j > 0)
            df[1] += c * jr * xn * yn1 * zn;
          if (k > 0)
            df[2] += c * kr * xn * yn * zn1;
          zn1 = zn;
          zn *= z;
        }
        yn1 = yn;
        yn *= y;
      }
      xn1 = xn;
      xn *= x;
    }

    return f;
  }

  // fp_t: working precision of the underlying rebo_Sp5th evaluation only.
  // Domain-clamp/table-index logic above stays double regardless of fp_t —
  // only the polynomial evaluation itself is affected. Return type and
  // dgdc/dgdN stay double: fp_t is an internal precision, not a caller-
  // visible one.
  template <class fp_t = double>
  ONIKA_HOST_DEVICE_FUNC ONIKA_ALWAYS_INLINE static double rebo_gSpline(double costh, double N, int typei, const ReboParamsRO &p, double &dgdc, double &dgdN)
  {
    dgdc = dgdN = 0.0;
    if (typei == 0)
    {
      if (costh < p.gCdom[0])
        costh = p.gCdom[0];
      if (costh > p.gCdom[4])
        costh = p.gCdom[4];
      int iv = 3;
      for (int i = 0; i < 4; ++i)
        if (costh >= p.gCdom[i] && costh <= p.gCdom[i + 1])
        {
          iv = i;
          break;
        }
      fp_t dg1, dg2;
      const fp_t g1 = rebo_Sp5th<fp_t>(fp_t(costh), p.gC1 + iv * 6, dg1);
      const fp_t g2 = rebo_Sp5th<fp_t>(fp_t(costh), p.gC2 + iv * 6, dg2);
      if (N >= p.NCmax)
      {
        dgdc = double(dg2);
        return double(g2);
      }
      else if (N <= p.NCmin)
      {
        dgdc = double(dg1);
        return double(g1);
      }
      else
      {
        double dcut;
        const double cut = rebo_Sp(N, p.NCmin, p.NCmax, dcut);
        // g1/dg1 and g2/dg2 (adjacent gC1/gC2 branches) are close in value
        // near the blend boundary — widen to double before subtracting so
        // the cancellation happens at double precision, not fp_t.
        const double g1d = double(g1), g2d = double(g2), dg1d = double(dg1), dg2d = double(dg2);
        dgdc = dg2d + cut * (dg1d - dg2d);
        dgdN = dcut * (g1d - g2d);
        return g2d + cut * (g1d - g2d);
      }
    }
    else
    {
      if (costh < p.gHdom[0])
        costh = p.gHdom[0];
      if (costh > p.gHdom[3])
        costh = p.gHdom[3];
      int iv = 2;
      for (int i = 0; i < 3; ++i)
        if (costh >= p.gHdom[i] && costh <= p.gHdom[i + 1])
        {
          iv = i;
          break;
        }
      fp_t dgdc_fp;
      const fp_t g = rebo_Sp5th<fp_t>(fp_t(costh), p.gH + iv * 6, dgdc_fp);
      dgdc = double(dgdc_fp);
      return double(g);
    }
  }

  // P_ij bicubic correction (zero for H central atom)
  // dom layout (flat): [lo_nC, hi_nC, lo_nH, hi_nH]
  // coeff layout: [nC_patch][nH_patch][16], flat = ((x*ny)+y)*16
  // Always double: the bicubic fit cancels large monomials of the raw NijC, NijH (float: errors up to 0.016)
  ONIKA_HOST_DEVICE_FUNC ONIKA_ALWAYS_INLINE static double rebo_PijSpline(double NijC, double NijH, int typei, int typej, const ReboParamsRO &p, double dN2[2])
  {
    dN2[0] = dN2[1] = 0.0;
    if (typei == 1)
      return 0.0;
    const double *dom = (typej == 0) ? p.pCCdom : p.pCHdom;
    const double *tbl = (typej == 0) ? p.pCC : p.pCH;
    if (NijC < dom[0])
      NijC = dom[0];
    if (NijC > dom[1])
      NijC = dom[1];
    if (NijH < dom[2])
      NijH = dom[2];
    if (NijH > dom[3])
      NijH = dom[3];
    int x = (int)std::floor(NijC);
    int y = (int)std::floor(NijH);
    if (NijC == dom[1])
      --x;
    if (NijH == dom[3])
      --y;
    const int ny = (int)dom[3];
    return rebo_Spbicubic<double>(NijC, NijH, tbl + (x * ny + y) * 16, dN2);
  }

  // piRC tricubic correction
  // dom layout (flat): [lo0,hi0, lo1,hi1, lo2,hi2]
  // coeff layout: [x][y][z][64], flat = ((x*ny+y)*nz+z)*64
  // Always double, same reason as rebo_PijSpline above: raw-coordinate
  // tricubic monomials up to N^3 (N up to ~9 for Nijconj) cancel hard.
  ONIKA_HOST_DEVICE_FUNC ONIKA_ALWAYS_INLINE static double rebo_piRCSpline(double Nij, double Nji, double Nijconj, int typei, int typej, const ReboParamsRO &p, double dN3[3])
  {
    dN3[0] = dN3[1] = dN3[2] = 0.0;
    const double *dom;
    const double *tbl;
    if (typei == 0 && typej == 0)
    {
      dom = p.piCCdom;
      tbl = p.piCC;
    }
    else if (typei == 1 && typej == 1)
    {
      dom = p.piHHdom;
      tbl = p.piHH;
    }
    else
    {
      dom = p.piCHdom;
      tbl = p.piCH;
    }
    if (Nij < dom[0])
      Nij = dom[0];
    if (Nij > dom[1])
      Nij = dom[1];
    if (Nji < dom[2])
      Nji = dom[2];
    if (Nji > dom[3])
      Nji = dom[3];
    if (Nijconj < dom[4])
      Nijconj = dom[4];
    if (Nijconj > dom[5])
      Nijconj = dom[5];
    int x = (int)std::floor(Nij), y = (int)std::floor(Nji), z = (int)std::floor(Nijconj);
    if (Nij == dom[1])
      --x;
    if (Nji == dom[3])
      --y;
    if (Nijconj == dom[5])
      --z;
    const int ny = (int)dom[3], nz = (int)dom[5];
    return rebo_Sptricubic<double>(Nij, Nji, Nijconj, tbl + ((x * ny + y) * nz + z) * 64, dN3);
  }

  ONIKA_HOST_DEVICE_FUNC ONIKA_ALWAYS_INLINE static double rebo_TijSpline(double Nij, double Nji, double Nijconj, const ReboParamsRO &p, double dN3[3])
  {
    dN3[0] = dN3[1] = dN3[2] = 0.0;
    const double *dom = p.Tijdom;
    if (Nij < dom[0])
      Nij = dom[0];
    if (Nij > dom[1])
      Nij = dom[1];
    if (Nji < dom[2])
      Nji = dom[2];
    if (Nji > dom[3])
      Nji = dom[3];
    if (Nijconj < dom[4])
      Nijconj = dom[4];
    if (Nijconj > dom[5])
      Nijconj = dom[5];
    int x = (int)std::floor(Nij), y = (int)std::floor(Nji), z = (int)std::floor(Nijconj);
    if (Nij == dom[1])
      --x;
    if (Nji == dom[3])
      --y;
    if (Nijconj == dom[5])
      --z;
    const int ny = (int)dom[3], nz = (int)dom[5];
    return rebo_Sptricubic<double>(Nij, Nji, Nijconj, p.Tijc + ((x * ny + y) * nz + z) * 64, dN3);
  }

}
