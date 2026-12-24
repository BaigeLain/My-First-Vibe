#include <primecount.hpp>
#include <primecount-internal.hpp>
#include <gourdon.hpp>
#include <primesieve.hpp>
#include <iostream>
#include <iomanip>
#include <chrono>
#include <ctime>
#include <random>
#include <map>
#include <vector>
#include <string>
#include <stdexcept>

using I = int64_t;
using namespace primecount;
using namespace std;
const map<I,I> known = {{10000000000LL,455052511},{100000000000LL,4118054813},
 {1000000000000LL,37607912018},{10000000000000LL,346065536839},
 {100000000000000LL,3204941750802},{1000000000000000LL,29844570422669},
 {10000000000000000LL,279238341033925}};

I prefix(I x, const string& m, int t) {
 if(m=="meissel") return pi_meissel(x,t,false);
 if(m=="lehmer") return pi_lehmer(x,t,false);
 if(m=="lmo") return pi_lmo_parallel(x,t,-1,false);
 if(m=="dr") return pi_deleglise_rivat_64(x,t,-1,false);
 if(m=="gourdon") return pi_gourdon_64(x,t,-1,false);
 if(m.starts_with("a")) return pi_lmo_parallel(x,t,stod(m.substr(1)),false);
 throw invalid_argument(m);
}
int main(int argc, char** argv) {
 if(argc<7) {cerr<<"bench x width(0 for prefix) threads repeats seed method1 [method2 ...]\n"; return 2;}
 I x=stoll(argv[1]), w=stoll(argv[2]);
 int t=stoi(argv[3]), n=stoi(argv[4]); unsigned seed=stoul(argv[5]);
 if(w<0||w>x||x<2||t<1||n<1) return 2;
 set_num_threads(t);
 if(get_num_threads()!=t) throw runtime_error("Thread limit unavailable");
 vector<string> methods(argv+6,argv+argc);
 mt19937 rng(seed);
 I expected=(!w && known.count(x))?known.at(x):-1;
 auto invoke=[&](const string& m)->I{
   if(m=="sieve") return primesieve::count_primes(w?x-w+1:1,x);
   I top=prefix(x,m,t);
   return w?top-prefix(x-w,m,t):top;
 };
 for(int i=0;i<=n;i++) {
   if(i) shuffle(methods.begin(),methods.end(),rng);
   int pos=0;
   for(auto& m:methods) {
     auto c=clock();
     auto start=chrono::steady_clock::now();
     I got=invoke(m);
     auto stop=chrono::steady_clock::now();
     double cpu=1000.*(clock()-c)/CLOCKS_PER_SEC;
     double ms=chrono::duration<double,milli>(stop-start).count();
     if(expected<0) expected=got;
     if(got!=expected) {cerr<<m<<" mismatch "<<got<<" vs "<<expected<<'\n';return 1;}
     double alpha=m=="lmo"? get_alpha_lmo(x): m.starts_with("a")?get_alpha_lmo(x,stod(m.substr(1))):0;
     cout<<x<<','<<w<<','<<t<<','<<seed<<','<<i<<','<<++pos<<','<<m<<','<<got<<','
         <<fixed<<setprecision(6)<<ms<<','<<cpu<<','<<alpha<<endl;
   }
 }
}