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

#include <cstdint>
#include <cstring>
#include <map>
#include <string>
#include <vector>
#include <type_traits>

namespace exaStamp
{

  /*
   * Integrator state that neither the particle fields nor the Domain hold (thermostat and barostat
   * chains, minimizer counters, ...), stored in the optional header of restart files.
   *
   * Each numerical scheme stores its own entry, identified by a name, as a byte buffer, together
   * with the timestep it was saved at. A restart file only gets the entries saved at its own
   * timestep, so an entry read from an older restart and never updated since is not written again.
   *
   * The block starts with a magic number: files written before it existed read as "no entry".
   */
  struct RestartExtraState
  {
    static constexpr uint64_t MAGIC = 0x3176545352585358ull; // "XSRXSTv1" little endian

    struct Entry
    {
      int64_t m_timestep = -1;
      std::vector<uint8_t> m_data;
    };

    // appends values to a byte buffer
    struct Packer
    {
      std::vector<uint8_t> m_data;

      template<class T> inline void put( const T& value )
      {
        static_assert( std::is_trivially_copyable_v<T> , "only trivially copyable values can be packed" );
        // insert, not resize + memcpy: GCC 13 -Warray-bounds false positive on the zero fill of resize
        const uint8_t* bytes = reinterpret_cast<const uint8_t*>( &value );
        m_data.insert( m_data.end() , bytes , bytes + sizeof(T) );
      }

      template<class T> inline void put_vector( const std::vector<T>& values )
      {
        put( static_cast<uint64_t>( values.size() ) );
        for(const auto& x : values) put( x );
      }

      inline void put_string( const std::string& s )
      {
        put( static_cast<uint64_t>( s.size() ) );
        for(char c : s) put( c );
      }
    };

    // reads values back from a byte buffer, in the order they were packed
    struct Unpacker
    {
      const std::vector<uint8_t>& m_data;
      size_t m_pos = 0;
      bool m_ok = true;

      template<class T> inline T get()
      {
        static_assert( std::is_trivially_copyable_v<T> , "only trivially copyable values can be unpacked" );
        T value{};
        if( m_ok && m_pos + sizeof(T) <= m_data.size() )
        {
          std::memcpy( &value , m_data.data() + m_pos , sizeof(T) );
          m_pos += sizeof(T);
        }
        else
        {
          m_ok = false;
        }
        return value;
      }

      template<class T> inline std::vector<T> get_vector()
      {
        const uint64_t n = get<uint64_t>();
        std::vector<T> values;
        if( ! m_ok || n > ( m_data.size() - m_pos ) / sizeof(T) ) { m_ok = false; return values; }
        values.resize( n );
        for(auto& x : values) x = get<T>();
        return values;
      }

      inline std::string get_string()
      {
        const auto chars = get_vector<char>();
        return std::string( chars.begin() , chars.end() );
      }

      inline bool ok() const { return m_ok && m_pos == m_data.size(); }
    };

    std::map<std::string,Entry> m_entries;

    inline void set( const std::string& name , int64_t timestep , std::vector<uint8_t> data )
    {
      m_entries[name] = Entry{ timestep , std::move(data) };
    }

    // nullptr if there is no such entry. Entries read from a restart file were all saved at the file's timestep
    inline const Entry* find( const std::string& name ) const
    {
      auto it = m_entries.find( name );
      if( it == m_entries.end() ) return nullptr;
      return & it->second;
    }

    inline size_t count_entries_at( int64_t timestep ) const
    {
      size_t n = 0;
      for(const auto& e : m_entries) if( e.second.m_timestep == timestep ) ++ n;
      return n;
    }

    // write_func( const T& ) and read_func( T& ) write / read one trivially copyable object and return its size,
    // as the optional header functions of exanb dump files do
    template<class WriteFuncT>
    inline size_t write_entries( WriteFuncT write_func , int64_t timestep ) const
    {
      size_t n = 0;
      const uint64_t magic = MAGIC;
      const uint64_t n_entries = count_entries_at( timestep );
      n += write_func( magic );
      n += write_func( n_entries );
      for(const auto& e : m_entries)
      {
        if( e.second.m_timestep != timestep ) continue;
        const uint64_t name_size = e.first.size();
        n += write_func( name_size );
        for(char c : e.first) n += write_func( c );
        n += write_func( e.second.m_timestep );
        const uint64_t data_size = e.second.m_data.size();
        n += write_func( data_size );
        for(uint8_t b : e.second.m_data) n += write_func( b );
      }
      return n;
    }

    // returns the number of bytes read, 0 if there is no block (file written before it existed)
    template<class ReadFuncT>
    inline size_t read_entries( ReadFuncT read_func )
    {
      m_entries.clear();
      uint64_t magic = 0;
      size_t n = read_func( magic );
      if( magic != MAGIC ) return 0;
      uint64_t n_entries = 0;
      n += read_func( n_entries );
      for(uint64_t i=0;i<n_entries;i++)
      {
        uint64_t name_size = 0;
        n += read_func( name_size );
        std::string name( name_size , '\0' );
        for(auto& c : name) n += read_func( c );
        Entry e;
        n += read_func( e.m_timestep );
        uint64_t data_size = 0;
        n += read_func( data_size );
        e.m_data.resize( data_size );
        for(auto& b : e.m_data) n += read_func( b );
        m_entries[name] = std::move( e );
      }
      return n;
    }
  };

}
