#include "policy.hpp"
#include <primecount.hpp>
#include <gourdon.hpp>
#include <primesieve.hpp>
#include <charconv>
#include <string_view>
#include <iostream>

int64_t parse(std::string_view s){
  int64_t n;
  auto [end,ec]=std::from_chars(s.begin(),s.end(),n);
  if(ec!=std::errc{} || end!=s.end()) throw std::invalid_argument("decimal integers only");
  return n;
}
int main(int argc,char**argv) try{
  if(argc!=3) throw std::invalid_argument("usage: choose LEFT RIGHT (inclusive)");
  int64_t l=parse(argv[1]),r=parse(argv[2]);
  if(l<1 || l>r) throw std::invalid_argument("require 1 <= LEFT <= RIGHT");
  bool sieve=use_sieve(r,r-l+1);
  primecount::set_num_threads(4);
  if(primecount::get_num_threads()!=4) throw std::runtime_error("requires 4 available threads");
  if(sieve){
    std::cout<<primesieve::count_primes(l,r)<<" sieve\n";
  } else {
    auto hi=primecount::pi_gourdon_64(r,4,-1,false);
    auto lo=primecount::pi_gourdon_64(l-1,4,-1,false);
    std::cout<<hi-lo<<" gourdon\n";
  }
} catch(const std::exception& e){
  std::cerr<<e.what()<<'\n';
  return 1;
}
