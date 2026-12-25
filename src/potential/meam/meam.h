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

/// @file 
/// @brief Definition of MEAM  potential
/// @author Raphael Pratt (c) CEA 2016

#pragma once

#include <cmath>
#include <cassert>
#include <cstdlib>

#include "meam_parameters.h"
#include "meam_density.h"

#include <onika/cuda/cuda.h>
#include <onika/cuda/cuda_math.h>

/// @brief Shorcut to swap to variables
#define SWAP(a,b) {temp=(a);(a)=(b);(b)=temp;}

/// @brief MEAM potential developed to calculate the properties of tin near melting curve (one element, exponential screening)
///
/// Energy of atom i: E_i = F( rho_i / Z ) + 1/2 sum_j S_ij phi(r_ij), sums over the neighbors within Rcut.
/// The functions below are per neighbor; the loops are in MeamForceComputeFunctor (meam_compute_func.h).
struct MeamPotential
{
  MeamPotential() = default;
  MeamPotential(const MeamPotential&) = default;
  MeamPotential(MeamPotential &&) = default;
  MeamPotential& operator = (const MeamPotential&) = default;
  MeamPotential& operator = (MeamPotential &&) = default;

  /// @brief Constructor
  /// @param [in] rcut Cutoff radius
  /// @param [in] parameters Parameters
  MeamPotential(double rcut, const MeamParameters& parameters)
    : p(parameters) 
  {
    using onika::cuda::max;
    double tmp = max(rcut,parameters.rc*parameters.Cmax/sqrt(4.*(parameters.Cmax-1.)));
    // tmp = rcut le vrai
    p.rd = tmp-p.rp;
    p.Rcut = tmp;

    this->ComputeMatrix();              // Compute the matrix fill by coeff of the smoothing polynomial
    
    assert( p.rc == p.Rcut );
    Rcut2 = p.Rcut * p.Rcut;
    inv_Z = 1. / p.Z;
  }

  /// @brief Inverse a square matrix (same function as in STAMP)
  /// @param [in,out] a Square matrix
  /// @param [in] n Size of the matrix
  template<int n>
  void InversionMatriceCarree(double a[n][n])
  {
//    static constexpr size_t n = 4;
  	int indxc[n], indxr[n], ipiv[n];
  	int i,icol,irow,j,k,l,ll;	
  	double big,dum,pivinv,temp;
  	//double	ar[n][n];
  	
      icol=-1;
      irow=-1;

//  	indxc = new int[n];
//  	indxr = new int[n];
//  	ipiv = new int[n];

/*
  	ar = new double*[n];
  	for(i=0;i<n;i++){
  		ar[i] = new double[n];
  	}	
*/
  	
  	for(i=0;i<n;i++)
  		indxc[i] = indxr[i] = ipiv[i] = 0;
  			
  	for (j=0;j<n;j++) ipiv[j]=0;
  	for (i=0;i<n;i++) {
  		big=0.0;
  		for (j=0;j<n;j++)
  			if (ipiv[j] != 1)
  				for (k=0;k<n;k++) {
  					if (ipiv[k] == 0) {
  						if (fabs(a[j][k]) >= big) {
  							big=fabs(a[j][k]);
  							irow=j;
  							icol=k;
  						}
  					}
  				}
  		++(ipiv[icol]);
  		if (irow != icol) {
  			for (l=0;l<n;l++) SWAP(a[irow][l],a[icol][l])
  		}
  		
  		indxr[i]=irow;
  		indxc[i]=icol;
  		if (a[icol][icol] == 0.0) {
              std::abort(); //exit(0);
  		}
  		
  		pivinv=1.0/a[icol][icol];
  		
  		a[icol][icol]=1.0;
  		for (l=0;l<n;l++) a[icol][l] *= pivinv;
  		for (ll=0;ll<n;ll++)
  			if (ll != icol) {
  				dum=a[ll][icol];
  				a[ll][icol]=0.0;
  				for (l=0;l<n;l++) a[ll][l] -= a[icol][l]*dum;
  			}
  	}
  	for (l=n-1;l>=0;l--) {
  		if (indxr[l] != indxc[l])
  			for (k=0;k<n;k++)
  				SWAP(a[k][indxr[l]],a[k][indxc[l]]);
  	}
  }

  /// @brief Calculate the coefficients of the lifting polynome of Emu and rho_i
  ///
	///
  inline void ComputeMatrix() 
  {
    //assert( cutoffRadius == p.Rcut );

    p.rc = p.Rcut; //cutoffRadius; // doit etre vérifié dans ExaStamp/MEAM
    double rd = p.rc-p.rp;

    //matrix allocation
    //p.m=new double*[5];
    //for(unsigned int j=0;j<5;j++) p.m[j] =new double[4];

    double mat[4][4]; //=new double*[4];
    //for(unsigned int j=0;j<4;j++) mat[j] =new double[4];

    double p_m[5][4];
    for(unsigned int i=0;i<5;i++){
		  for(unsigned int j=0;j<4;j++){
			  p_m[i][j] = 0;		
		  }
	  }

    double u[4];
    double nbeta[4];    

    mat[0][0] = 1.;
    mat[0][1] = p.rc;	
    mat[0][2] = p.rc*p.rc;		
    mat[0][3] = p.rc*p.rc*p.rc;			

    mat[1][0] = 0.;
    mat[1][1] = 1;	
    mat[1][2] = 2.*p.rc;		
    mat[1][3] = 3.*p.rc*p.rc;			
		
    mat[2][0] = 1.;
    mat[2][1] = rd;	
    mat[2][2] = rd*rd;		
    mat[2][3] = rd*rd*rd;
	
    mat[3][0] = 0.;
    mat[3][1] = 1;	
    mat[3][2] = 2.*rd;		
    mat[3][3] = 3.*rd*rd;

    if(p.rp != 0.) InversionMatriceCarree(mat);

    u[0]=0.;u[1]=0.;

    //fill negative beta vector
    nbeta[0]=-p.beta0;
    nbeta[1]=-p.beta1;
    nbeta[2]=-p.beta2;
    nbeta[3]=-p.beta3;

    double tmp0;
	  double	as,as2,as3,texp,dasdrij;
		
    // cut function        
    // functions f(r) depend on the distance, they are permuted by a smoothing polynomial P(r) degree 3 if r>rd
    // such as P(rdMEAM) = f(rdMEAM), P'(rdMEAM)=f'(rdMEAM), P(rCut)=0 and P'(rCut)=0 

    //for polynome Emu
	  as = p.alpha * (rd*p.r0 -1.);
	  dasdrij = p.alpha*p.r0;
	  as2 = as * as;
	  as3 = as2 * as;
	  
	  texp = exp(-as);
	  
	  u[2] = -p.E0 * texp * (1. + as + (p.delta / p.r0) * as3 / rd );
	  u[3] = -u[2] * dasdrij - p.E0 * texp * ( dasdrij + 3. * (p.delta / p.r0) * as2 / rd * dasdrij - (p.delta / p.r0) * as3 / (rd * rd));

    for(unsigned int i=0;i<4;i++){
		for(unsigned int j=0;j<4;j++){
			p_m[0][i] += mat[i][j] * u[j];		
		}
	}

    //for polynome rho_i
    tmp0=rd*p.r0-1.;
    for(unsigned int nb=0;nb<4;nb++)
    {
      u[2]=exp(nbeta[nb]*tmp0);
      u[3]=(nbeta[nb]*p.r0)*u[2];
      for(unsigned int i=0;i<4;i++)
      {
      	for(unsigned int j=0;j<4;j++)
        {
      		p_m[nb+1][i] += mat[i][j] * u[j];		
      	}
      }
    }
    
    for(unsigned int i=0;i<5;i++)
		  for(unsigned int j=0;j<4;j++)
		   	p.PolynomeMeam[4*i+j]= p_m[i][j];
  }

	/// @brief C0+C1*x+C2*x^2+C3*x^3
	/// @param [in] x Variable
	/// @param [in] C0 Zero order coefficient
	/// @param [in] C1 First order coefficient
	/// @param [in] C2 Second order coefficient
	/// @param [in] C3 Third order coefficient
	/// @return Result
 ONIKA_HOST_DEVICE_FUNC static inline double UpTo3(const double x, const double C0, const double C1, const double C2, const double C3) {
		double x2 = x*x;
		return C0+C1*x+C2*x2+C3*x*x2;
		// <=> ( ( C3*x + C2 ) * x + C1 ) * x + C0
	}


	/// @brief Derivative of : C1*x+C2*x^2+C3*x^3
	/// @param [in] x Variable
	/// @param [in] C1 First order coefficient
	/// @param [in] C2 Second order coefficient
	/// @param [in] C3 Third order coefficient
	/// @return Result
	ONIKA_HOST_DEVICE_FUNC static inline double Derivative3(const double x,
			const double C1, const double C2, const double C3) {
		return C1+2.*C2*x+3.*C3*x*x;
		// <=> ( 3*C3*x + 2*C2 ) * x + C1
	}

  // ------------------------ screening ------------------------

  /// @brief Screening S_ij = exp( -sum_k ( (Cmax-C)/(C-Cmin) )^2 ), 1e-5 < C < Cmax, over the neighbors k of i closer than Rcut to j
  /// @param [in] nbh Neighbors of i: nbh.get(k,x,y,z) gives r_k - r_i
  /// @param [in] n Number of neighbors
  /// @param [in] j This neighbor, at (xj,yj,zj), squared distance rij2
  template<class NeighborsT>
  ONIKA_HOST_DEVICE_FUNC inline double screeningFunction( const NeighborsT& nbh, int n, int j, double xj, double yj, double zj, double rij2 ) const
  {
    double sum = 0.;
    for(int k=0;k<n;k++)
    {
      if( k == j ) continue;
      double xk, yk, zk;
      nbh.get( k, xk, yk, zk );
      const double rjk2 = (xk-xj)*(xk-xj) + (yk-yj)*(yk-yj) + (zk-zj)*(zk-zj);
      double num, den;
      if( ! screens( rij2, xk*xk + yk*yk + zk*zk, rjk2, num, den ) ) continue;
      const double X = ( p.Cmax * den - num ) / ( num - p.Cmin * den );    // infinite for C = Cmin: S = 0
      sum += X * X;
      if( sum > SCREENING_MAX ) return 0.;
    }
    return exp( -sum );
  }

  /// @brief Derivatives of ln(S_ij) with the squared distances, for one atom k. false if k does not screen the pair
  ONIKA_HOST_DEVICE_FUNC inline bool screeningDerived( double rij2, double rik2, double rjk2, double& Sij, double& Sik, double& Sjk ) const
  {
    double num, den;
    if( ! screens( rij2, rik2, rjk2, num, den ) ) return false;
    const double inv_q = 1. / ( num - p.Cmin * den );
    const double X = ( p.Cmax * den - num ) * inv_q;
    const double a = 4. * X * ( p.Cmax - p.Cmin ) * inv_q * inv_q;
    const double u = rik2 - rjk2;
    Sij = a * ( ( rik2 + rjk2 - rij2 ) * den - rij2 * num );
    Sik = a * ( ( rij2 - u ) * den + u * num );
    Sjk = a * ( ( rij2 + u ) * den - u * num );
    return true;
  }

  // ------------------------ radial functions ------------------------

  /// @brief rho_l = exp(-beta_l(r/r0-1)), l = 0 to 3, smoothing polynomials between rd and Rcut
  ONIKA_HOST_DEVICE_FUNC inline void rhoi( double r, double* __restrict__ rho ) const
  {
    if( r > p.rd )
    {
      for(int l=0;l<4;l++) { const double* c = p.PolynomeMeam + 4*(l+1); rho[l] = UpTo3( r, c[0], c[1], c[2], c[3] ); }
      return;
    }
    const double x = r*p.r0 - 1.;
    rho[0] = exp( -p.beta0*x );
    rho[1] = exp( -p.beta1*x );
    rho[2] = p.beta2 == p.beta1 ? rho[1] : exp( -p.beta2*x );
    rho[3] = p.beta3 == p.beta1 ? rho[1] : exp( -p.beta3*x );
  }

  /// @brief Derivatives of rho_l
  ONIKA_HOST_DEVICE_FUNC inline void Drhoi( double r, const double* __restrict__ rho, double* __restrict__ drho ) const
  {
    if( r > p.rd )
    {
      for(int l=0;l<4;l++) { const double* c = p.PolynomeMeam + 4*(l+1); drho[l] = Derivative3( r, c[1], c[2], c[3] ); }
      return;
    }
    drho[0] = -p.beta0*p.r0*rho[0];
    drho[1] = -p.beta1*p.r0*rho[1];
    drho[2] = -p.beta2*p.r0*rho[2];
    drho[3] = -p.beta3*p.r0*rho[3];
  }

  /// @brief Density of the reference structure, rhoref = sqrt( sum_l s_l t_l rho_l^2 ), and derivative
  ONIKA_HOST_DEVICE_FUNC inline void Rhoref( const double* __restrict__ rho, const double* __restrict__ drho, double& out, double& outf ) const
  {
    const double a0 = p.s0*rho[0], a1 = p.s1*p.t1*rho[1], a2 = p.s2*p.t2*rho[2], a3 = p.s3*p.t3*rho[3];
    out  = sqrt( a0*rho[0] + a1*rho[1] + a2*rho[2] + a3*rho[3] );
    outf = out > 0. ? ( a0*drho[0] + a1*drho[1] + a2*drho[2] + a3*drho[3] ) / out : 0.;
  }

  /// @brief Embedding function A E (rho/Z) ln(rho/Z) and derivative with rho. E: E0 for the atoms, Ecoh for the reference structure
  ONIKA_HOST_DEVICE_FUNC inline double fEmbed( double E, double rho, double& df ) const
  {
    const double u = rho * inv_Z;
    if( ! ( u > 0. ) ) { df = 0.; return 0.; }
    const double coeff = p.A*E, coeff1 = coeff*log(u);
    df = ( coeff + coeff1 ) * inv_Z;
    return coeff1*u;
  }

  /// @brief Pair potential phi = -2/Z ( Emu + F(rhoref) ) and derivative, from the densities at the same distance
  ONIKA_HOST_DEVICE_FUNC inline double phi( double r, const double* __restrict__ rho, const double* __restrict__ drho, double& dphi ) const
  {
    // Emu = E0 (1 + a + delta a^3 r0/r) exp(-a), a = alpha (r/r0-1)
    double Emu, dEmu;
    if( r > p.rd )
    {
      const double* c = p.PolynomeMeam;               // of -Emu
      Emu  = -UpTo3( r, c[0], c[1], c[2], c[3] );
      dEmu = -Derivative3( r, c[1], c[2], c[3] );
    }
    else
    {
      const double a = p.alpha*( r*p.r0 - 1. );
      const double da = p.alpha*p.r0;
      const double e = p.E0*( p.alpha == p.beta0 ? rho[0] : exp(-a) );
      const double c = p.delta/( r*p.r0 );
      Emu  = e*( 1. + a + a*a*a*c );
      dEmu = -da*Emu + e*( da + 3.*a*a*da*c - a*a*a*c/r );
    }
    double rhoref, drhoref, dF;
    Rhoref( rho, drho, rhoref, drhoref );
    const double F = fEmbed( p.Ecoh, rhoref, dF );
    dphi = -2.*inv_Z*( dEmu + dF*drhoref );
    return -2.*inv_Z*( Emu + F );
  }

  // ------------------------ embedding ------------------------

  /// @brief Embedding energy of an atom, with rho = 2 rho0 / (1+exp(-Gamma)), Gamma = sum_l t_l rho_l^2 / rho0^2, and its derivatives
  ONIKA_HOST_DEVICE_FUNC inline double rho( const exaStamp::MeamDensity& D, exaStamp::MeamEmbedding& M ) const
  {
    double q[3];
    D.squares( q );
    const double inv0 = 1. / D.rho0;
    const double Gamma = ( p.t1*q[0] + p.t2*q[1] + p.t3*q[2] )*inv0*inv0;
    const double x = exp( -Gamma );
    const double G = 2. / ( 1. + x );
    const double dG = 0.5*G*G*x;
    double df;
    const double F = fEmbed( p.E0, D.rho0*G, df );
    const double dGamma = df*D.rho0*dG;
    const double c = dGamma*inv0*inv0;
    const double dq[3] = { c*p.t1, c*p.t2, c*p.t3 };
    M.c0 = df*G - 2.*Gamma*inv0*dGamma;
    M.set( D, dq );
    return F;
  }

  /// @brief Change of the embedding energy with S_ij, for a neighbor in direction (x,y,z), and its gradient in the position of j
  ONIKA_HOST_DEVICE_FUNC inline double derivedRhoS( const exaStamp::MeamEmbedding& M, const double* __restrict__ rho, const double* __restrict__ drho,
                                                    double x, double y, double z, double inv_r, double& gx, double& gy, double& gz ) const
  {
    return M.neighbor( M.c0, rho, drho, x, y, z, inv_r, gx, gy, gz );
  }

  // the only member read from the input
  MeamParameters p; ///< Parameters
  double Rcut2 = 0.0;
  double inv_Z = 0.0;

private:
  static constexpr double SCREENING_MAX = 100.;       // S < 4e-44: fully screened

  // ellipse through i, j and k with axis ij: C = num/den, from the squared distances (num, den: times rij^4)
  ONIKA_HOST_DEVICE_FUNC inline bool screens( double rij2, double rik2, double rjk2, double& num, double& den ) const
  {
    if( rjk2 >= Rcut2 ) return false;
    const double u = rik2 - rjk2;
    const double r4 = rij2*rij2;
    den = r4 - u*u;
    if( den < 1.e-5*r4 ) return false;
    num = 2.*rij2*( rik2 + rjk2 ) - u*u - r4;
    return num > 1.e-5*den && num < p.Cmax*den;
  }
};

#undef SWAP
