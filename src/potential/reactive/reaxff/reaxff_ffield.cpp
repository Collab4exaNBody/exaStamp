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

// ReaxFF ffield parser (lgvdw not supported) and nonbonded taper coefficients.

#include <exaStamp/reactive/reaxff_params.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace exaStamp
{
  namespace reaxff
  {
    namespace
    {
      // reads whole lines and splits them into words (comments after '!' are extra words: only the leading columns
      // are read)
      struct LineReader
      {
        std::ifstream in;
        std::string filename;
        int lineno = 0;

        bool next(std::vector<std::string>& w)
        {
          std::string line;
          if( ! std::getline( in, line ) ) return false;
          ++ lineno;
          w.clear();
          std::istringstream ss( line );
          std::string s;
          while( ss >> s ) w.push_back( s );
          return true;
        }
        std::vector<std::string> values(size_t want, const char* what)
        {
          std::vector<std::string> w;
          if( ! next( w ) ) throw std::runtime_error( filename + ": unexpected end of file while reading " + what );
          if( w.size() < want ) error( std::string("expected ") + std::to_string(want) + " columns, found " + std::to_string(w.size()) + " (" + what + ")" );
          return w;
        }
        void skip() { std::vector<std::string> w; if( ! next( w ) ) throw std::runtime_error( filename + ": unexpected end of file" ); }
        [[noreturn]] void error(const std::string& msg) const { throw std::runtime_error( filename + ":" + std::to_string(lineno) + ": " + msg ); }
        double d(const std::vector<std::string>& w, size_t k) const
        {
          try { return std::stod( w.at(k) ); } catch( ... ) { error( "invalid number '" + ( k < w.size() ? w[k] : std::string() ) + "'" ); }
        }
        int i(const std::vector<std::string>& w, size_t k) const
        {
          try { return std::stoi( w.at(k) ); } catch( ... ) { error( "invalid integer '" + ( k < w.size() ? w[k] : std::string() ) + "'" ); }
        }
      };

      inline std::string upper(std::string s) { for(auto& c : s) c = char( std::toupper( (unsigned char) c ) ); return s; }
    }

    int ReaxFFParams::type_of(const std::string& element) const
    {
      const std::string e = upper( element ).substr( 0, 3 );
      for(int t=0;t<nt;t++) if( e == atom_prm[t].name ) return t;
      return -1;
    }

    ReaxFFParams read_ffield( const std::string& filename )
    {
      ReaxFFParams P;
      LineReader r;
      r.filename = filename;
      r.in.open( filename );
      if( ! r.in ) throw std::runtime_error( "cannot open ReaxFF parameter file " + filename );

      // header comment line
      {
        std::vector<std::string> w;
        if( ! r.next( w ) ) r.error( "empty file" );
      }

      // global parameters
      auto w = r.values( 1, "number of global parameters" );
      int n = r.i( w, 0 );
      if( n < 1 ) r.error( "invalid number of global parameters" );
      P.general_prm.resize( n );
      for(int k=0;k<n;k++) { w = r.values( 1, "global parameter" ); P.general_prm[k] = r.d( w, 0 ); }
      if( n < 36 ) r.error( "too few global parameters" );

      // atom types: count line + 3 comment lines
      w = r.values( 1, "number of atom types" );
      const int nt = r.i( w, 0 );
      if( nt < 1 ) r.error( "invalid number of atom types" );
      r.skip(); r.skip(); r.skip();
      P.nt = nt;
      P.atom_prm.assign( nt, SingleBody{} );
      P.pair_prm.assign( size_t(nt)*nt, TwoBody{} );
      P.angle_prm.assign( size_t(nt)*nt*nt, ThreeBody{} );
      P.hbond_prm.assign( size_t(nt)*nt*nt, HBond{} );
      P.torsion_prm.assign( size_t(nt)*nt*nt*nt, FourBody{} );
      std::vector<char> tor_flag( size_t(nt)*nt*nt*nt, 0 );
      auto T2 = [nt](int a,int b){ return size_t(a)*nt+b; };
      auto T3 = [nt](int a,int b,int c){ return (size_t(a)*nt+b)*nt+c; };
      auto T4 = [nt](int a,int b,int c,int d){ return ((size_t(a)*nt+b)*nt+c)*nt+d; };

      for(int t=0;t<nt;t++)
      {
        SingleBody& s = P.atom_prm[t];
        w = r.values( 9, "atom line 1" );
        const std::string el = upper( w[0] );
        for(size_t k=0;k<3 && k<el.size();k++) s.name[k] = el[k];
        s.r_s = r.d(w,1); s.valency = r.d(w,2); s.mass = r.d(w,3); s.r_vdw = r.d(w,4); s.epsilon = r.d(w,5);
        s.gamma = r.d(w,6); s.r_pi = r.d(w,7); s.valency_e = r.d(w,8);
        s.nlp_opt = 0.5 * ( s.valency_e - s.valency );

        w = r.values( 8, "atom line 2" );
        s.alpha = r.d(w,0); s.gamma_w = r.d(w,1); s.valency_boc = r.d(w,2); s.p_ovun5 = r.d(w,3);
        s.chi = r.d(w,5); s.eta = 2.0 * r.d(w,6); s.p_hbond = int( r.d(w,7) );

        w = r.values( 8, "atom line 3" );
        s.r_pi_pi = r.d(w,0); s.p_lp2 = r.d(w,1); s.b_o_131 = r.d(w,3); s.b_o_132 = r.d(w,4); s.b_o_133 = r.d(w,5);
        s.bcut_acks2 = r.d(w,6);

        w = r.values( 8, "atom line 4" );
        s.p_ovun2 = r.d(w,0); s.p_val3 = r.d(w,1); s.valency_val = r.d(w,3); s.p_val5 = r.d(w,4);
        s.rcore2 = r.d(w,5); s.ecore2 = r.d(w,6); s.acore2 = r.d(w,7);
        s.lgcij = s.lgre = 0.0;

        // van der Waals type (the first one is kept, a mismatch gives a warning)
        int want = 0;
        if( s.rcore2 > 0.01 && s.acore2 > 0.01 ) want = ( s.gamma_w > 0.5 ) ? 3 : 2;
        else if( s.gamma_w > 0.5 ) want = 1;
        else throw std::runtime_error( filename + ": inconsistent van der Waals parameters: no shielding or inner wall set for element " + s.name );
        if( P.vdw_type == 0 ) P.vdw_type = want;
        else if( P.vdw_type != want ) P.warnings.push_back( std::string("van der Waals parameters of element ") + s.name + " differ from earlier elements: keeping the earlier setting" );
      }

      // equate vval3 to valf for first-row elements (25/10/2004)
      for(int t=0;t<nt;t++)
      {
        SingleBody& s = P.atom_prm[t];
        if( s.mass < 21 && s.valency_val != s.valency_boc )
        {
          P.warnings.push_back( std::string("changed valency_val to valency_boc for ") + s.name );
          s.valency_val = s.valency_boc;
        }
      }

      // two body parameters: count line + 1 comment line, then 2 lines each
      w = r.values( 1, "number of bond parameters" );
      n = r.i( w, 0 );
      r.skip();
      for(int k=0;k<n;k++)
      {
        w = r.values( 10, "bond line 1" );
        const int a = r.i(w,0) - 1, b = r.i(w,1) - 1;
        if( a < 0 || b < 0 ) r.error( "inconsistent force field file" );
        const bool in = a < nt && b < nt;
        if( in )
        {
          for( auto* t : { &P.pair_prm[T2(a,b)], &P.pair_prm[T2(b,a)] } )
          {
            t->De_s = r.d(w,2); t->De_p = r.d(w,3); t->De_pp = r.d(w,4); t->p_be1 = r.d(w,5); t->p_bo5 = r.d(w,6);
            t->v13cor = r.d(w,7); t->p_bo6 = r.d(w,8); t->p_ovun1 = r.d(w,9);
          }
        }
        w = r.values( 7, "bond line 2" );
        if( in )
        {
          for( auto* t : { &P.pair_prm[T2(a,b)], &P.pair_prm[T2(b,a)] } )
          {
            t->p_be2 = r.d(w,0); t->p_bo3 = r.d(w,1); t->p_bo4 = r.d(w,2); t->p_bo1 = r.d(w,4); t->p_bo2 = r.d(w,5);
            t->ovc = ( w.size() > 6 ) ? r.d(w,6) : 0.0;
          }
        }
      }

      // mixing rules
      for(int a=0;a<nt;a++)
      for(int b=a;b<nt;b++)
      {
        const SingleBody& si = P.atom_prm[a];
        const SingleBody& sj = P.atom_prm[b];
        for( auto* t : { &P.pair_prm[T2(a,b)], &P.pair_prm[T2(b,a)] } )
        {
          t->r_s = 0.5 * ( sj.r_s + si.r_s );
          t->r_p = 0.5 * ( sj.r_pi + si.r_pi );
          t->r_pp = 0.5 * ( sj.r_pi_pi + si.r_pi_pi );
          t->p_boc3 = std::sqrt( sj.b_o_132 * si.b_o_132 );
          t->p_boc4 = std::sqrt( sj.b_o_131 * si.b_o_131 );
          t->p_boc5 = std::sqrt( sj.b_o_133 * si.b_o_133 );
          t->D = std::sqrt( sj.epsilon * si.epsilon );
          t->alpha = std::sqrt( sj.alpha * si.alpha );
          t->r_vdW = 2.0 * std::sqrt( sj.r_vdw * si.r_vdw );
          t->gamma_w = std::sqrt( sj.gamma_w * si.gamma_w );
          t->gamma = std::pow( sj.gamma * si.gamma, -1.5 );
          t->rcore = std::sqrt( si.rcore2 * sj.rcore2 );
          t->ecore = std::sqrt( si.ecore2 * sj.ecore2 );
          t->acore = std::sqrt( si.acore2 * sj.acore2 );
          t->lgcij = std::sqrt( si.lgcij * sj.lgcij );
          t->lgre = 2.0 * P.general_prm[35] * std::sqrt( si.lgre * sj.lgre );
        }
      }

      // off-diagonal two body parameters
      w = r.values( 1, "number of off-diagonal parameters" );
      n = r.i( w, 0 );
      for(int k=0;k<n;k++)
      {
        w = r.values( 8, "off-diagonal line" );
        const int a = r.i(w,0) - 1, b = r.i(w,1) - 1;
        if( a < 0 || b < 0 ) r.error( "inconsistent force field file" );
        if( a < nt && b < nt )
        {
          double v;
          for( auto* t : { &P.pair_prm[T2(a,b)], &P.pair_prm[T2(b,a)] } )
          {
            v = r.d(w,2); if( v > 0.0 ) t->D = v;
            v = r.d(w,3); if( v > 0.0 ) t->r_vdW = 2 * v;
            v = r.d(w,4); if( v > 0.0 ) t->alpha = v;
            v = r.d(w,5); if( v > 0.0 ) t->r_s = v;
            v = r.d(w,6); if( v > 0.0 ) t->r_p = v;
            v = r.d(w,7); if( v > 0.0 ) t->r_pp = v;
          }
        }
      }

      // three body parameters
      w = r.values( 1, "number of angle parameters" );
      n = r.i( w, 0 );
      for(int k=0;k<n;k++)
      {
        w = r.values( 10, "angle line" );
        const int a = r.i(w,0) - 1, b = r.i(w,1) - 1, c = r.i(w,2) - 1;
        if( a < 0 || b < 0 || c < 0 ) r.error( "inconsistent force field file" );
        if( a < nt && b < nt && c < nt )
        {
          ThreeBody& h1 = P.angle_prm[T3(a,b,c)];
          ThreeBody& h2 = P.angle_prm[T3(c,b,a)];
          const int cnt = h1.cnt;
          if( cnt >= MAX_ANGLE_SETS || h2.cnt >= MAX_ANGLE_SETS ) r.error( "too many angle parameter sets for one triplet" );
          h1.cnt ++;
          h2.cnt ++;   // both counters incremented, both written at index cnt (same counter for a != c)
          ThreeBodyParam pr;
          pr.theta_00 = r.d(w,3); pr.p_val1 = r.d(w,4); pr.p_val2 = r.d(w,5); pr.p_coa1 = r.d(w,6); pr.p_val7 = r.d(w,7);
          pr.p_pen1 = r.d(w,8); pr.p_val4 = r.d(w,9);
          h1.prm[cnt] = pr;
          h2.prm[cnt] = pr;
        }
      }

      // four body parameters
      w = r.values( 1, "number of torsion parameters" );
      n = r.i( w, 0 );
      for(int k=0;k<n;k++)
      {
        w = r.values( 9, "torsion line" );
        const int a = r.i(w,0) - 1, b = r.i(w,1) - 1, c = r.i(w,2) - 1, d = r.i(w,3) - 1;
        if( a < -1 || b < 0 || c < 0 || d < -1 ) r.error( "inconsistent force field file" );
        FourBodyParam pr;
        pr.V1 = r.d(w,4); pr.V2 = r.d(w,5); pr.V3 = r.d(w,6); pr.p_tor1 = r.d(w,7); pr.p_cot1 = r.d(w,8);
        if( a >= 0 && d >= 0 )
        {
          if( a < nt && b < nt && c < nt && d < nt )
          {
            tor_flag[T4(a,b,c,d)] = tor_flag[T4(d,c,b,a)] = 1;
            P.torsion_prm[T4(a,b,c,d)].cnt = P.torsion_prm[T4(d,c,b,a)].cnt = 1;
            P.torsion_prm[T4(a,b,c,d)].prm[0] = pr;
            P.torsion_prm[T4(d,c,b,a)].prm[0] = pr;
          }
        }
        else if( b < nt && c < nt )    // 0-X-Y-0 form
        {
          for(int p=0;p<nt;p++)
          for(int o=0;o<nt;o++)
          {
            if( tor_flag[T4(p,b,c,o)] == 0 ) { P.torsion_prm[T4(p,b,c,o)].cnt = 1; P.torsion_prm[T4(p,b,c,o)].prm[0] = pr; }
            if( tor_flag[T4(o,c,b,p)] == 0 ) { P.torsion_prm[T4(o,c,b,p)].cnt = 1; P.torsion_prm[T4(o,c,b,p)].prm[0] = pr; }
          }
        }
      }

      // hydrogen bond parameters (block may be missing)
      std::vector<std::string> hw;
      if( ! r.next( hw ) || hw.empty() )
      {
        P.warnings.push_back( "ReaxFF parameter file has no hydrogen bond parameters" );
        return P;
      }
      n = r.i( hw, 0 );
      for(int k=0;k<n;k++)
      {
        w = r.values( 7, "hydrogen bond line" );
        const int a = r.i(w,0) - 1, b = r.i(w,1) - 1, c = r.i(w,2) - 1;
        if( a < 0 || b < 0 || c < 0 ) r.error( "inconsistent force field file" );
        if( a < nt && b < nt && c < nt )
        {
          HBond& h = P.hbond_prm[T3(a,b,c)];
          h.r0_hb = r.d(w,3); h.p_hb1 = r.d(w,4); h.p_hb2 = r.d(w,5); h.p_hb3 = r.d(w,6);
        }
      }
      return P;
    }

    const ReaxFFParamsRO* make_params_ro( const ReaxFFParams& P, const std::vector<int>& map, const ReaxFFControl& ctrl, ReaxFFParamsStorage& st )
    {
      const int nt = int( map.size() );
      const int ft = P.nt;
      for(int t : map) if( t < 0 || t >= ft ) throw std::runtime_error( "ReaxFF: potential type not in the force field" );

      st.general_prm.assign( P.general_prm.begin(), P.general_prm.end() );
      st.atom_prm.resize( nt );
      st.pair_prm.resize( size_t(nt)*nt );
      st.angle_prm.resize( size_t(nt)*nt*nt );
      st.hbond_prm.resize( size_t(nt)*nt*nt );
      st.torsion_prm.resize( size_t(nt)*nt*nt*nt );
      for(int a=0;a<nt;a++)
      {
        st.atom_prm[a] = P.atom_prm[ map[a] ];
        for(int b=0;b<nt;b++)
        {
          st.pair_prm[size_t(a)*nt+b] = P.pair_prm[ size_t(map[a])*ft + map[b] ];
          for(int c=0;c<nt;c++)
          {
            const size_t f3 = ( size_t(map[a])*ft + map[b] )*ft + map[c];
            st.angle_prm[(size_t(a)*nt+b)*nt+c] = P.angle_prm[f3];
            st.hbond_prm[(size_t(a)*nt+b)*nt+c] = P.hbond_prm[f3];
            for(int d=0;d<nt;d++) st.torsion_prm[((size_t(a)*nt+b)*nt+c)*nt+d] = P.torsion_prm[ f3*ft + map[d] ];
          }
        }
      }

      ReaxFFParamsRO ro;
      ro.nt = nt;
      ro.vdw_type = P.vdw_type;
      ro.general_prm = st.general_prm.data();
      ro.atom_prm = st.atom_prm.data();
      ro.pair_prm = st.pair_prm.data();
      ro.angle_prm = st.angle_prm.data();
      ro.hbond_prm = st.hbond_prm.data();
      ro.torsion_prm = st.torsion_prm.data();
      ro.bo_cut = P.bo_cut();
      ro.nonb_low = P.nonb_low();
      ro.nonb_cut = P.nonb_cut();
      ro.hbond_cut = ctrl.hbond_cut;
      ro.bond_cut = ctrl.bond_cut;
      ro.thb_cut = ctrl.thb_cut;
      ro.thb_cutsq = ctrl.thb_cutsq;
      ro.enobondsflag = ctrl.enobonds ? 1 : 0;
      ro.tapered = ctrl.tapered ? 1 : 0;
      ro.taper_bo = ctrl.taper_bo;
      ro.taper_hb = ctrl.taper_hb;
      ro.taper_products = ctrl.taper_products ? 1 : 0;

      // taper (Init_Taper)
      const double swa = ro.nonb_low, swb = ro.nonb_cut;
      if( swb < 0.0 ) throw std::runtime_error( "ReaxFF: negative upper taper-radius cutoff" );
      const double d1 = swb - swa;
      const double d7 = std::pow( d1, 7.0 );
      const double swa2 = swa*swa, swa3 = swa2*swa, swb2 = swb*swb, swb3 = swb2*swb;
      ro.Tap[7] =  20.0 / d7;
      ro.Tap[6] = -70.0 * (swa + swb) / d7;
      ro.Tap[5] =  84.0 * (swa2 + 3.0*swa*swb + swb2) / d7;
      ro.Tap[4] = -35.0 * (swa3 + 9.0*swa2*swb + 9.0*swa*swb2 + swb3) / d7;
      ro.Tap[3] = 140.0 * (swa3*swb + 3.0*swa2*swb2 + swa*swb3) / d7;
      ro.Tap[2] =-210.0 * (swa3*swb2 + swa2*swb3) / d7;
      ro.Tap[1] = 140.0 * swa3 * swb3 / d7;
      ro.Tap[0] = (-35.0*swa3*swb2*swb2 + 21.0*swa2*swb3*swb2 - 7.0*swa*swb3*swb3 + swb3*swb3*swb) / d7;

      st.ro.assign( 1, ro );
      return st.ro.data();
    }
  }
}
