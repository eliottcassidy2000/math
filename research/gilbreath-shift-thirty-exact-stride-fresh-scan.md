# Fresh search on the shortest joint-target strides

The [minimum-stride proof](https://github.com/eliottcassidy2000/math/blob/8ae0bd46ca3417530a446f0bcf349d663f50f874/research/gilbreath-shift-thirty-joint-23-target-minimum-stride.md) certifies the two smallest odd CRT moduli for the 23 named addresses (eleven or twelve endpoints protected). We ran an actual eleven-endpoint primality search on both, plus the [first-feasible cap-43 common bank](https://github.com/eliottcassidy2000/math/blob/f2eda3ed6ee7fcfeadccd029c82f283ee949f165/research/gilbreath-shift-thirty-both-near-miss-nine-prime-bank.md).

| Progression | Odd start S | Parity-inclusive stride W | Sieve survivors in 0≤k<48,000,000 | Sieve survivors in 48,000,000≤k<448,000,000 | All eleven probable-prime endpoints |
|---|---:|---:|---:|---:|---:|
| Least stride, eleven protected | 123057983063 | 3862138962110 | 240 | 1792 | 0 |
| Least stride, twelve protected | 33176132891059 | 38316419265982 | 107 | 979 | 0 |
| First joint cap, twelve protected | 30871670460789 | 124597726968286 | 227 | 2048 | 0 |

The three sequences S+Wk are pairwise disjoint, since each pair's difference of starts is nonzero modulo gcd(W_i,W_j). Therefore this run tested **1,344,000,000 distinct starts** with 5,393 survivors after screening through prime 4001. It found no eleven-endpoint hit. These starts are spread across three progressions, not all starts in a magnitude interval; no absence or existence statement is made beyond them. Since each start exceeds the sieve primes, divisibility excludes a candidate outright; the GMP probable-prime test's rejection is also a compositeness check.

Replay the code below with g++ -O3 -fopenmp search.cpp -lgmp -o search. For each row of the table and each (K,R,low)=(4000000,12,0),(20000000,20,48000000), write an input file with W on its first line and `S+W*K*j 0` on line j+2 for 0≤j<R; run `OMP_NUM_THREADS=3 ./search input K R 4001 low`. This uses the same endpoint-screening order as the earlier partial wheels, without claiming to remove overlap with other previously published searches.

```cpp
#include <bits/stdc++.h>
#include <gmp.h>
#include <omp.h>
using namespace std;using U=uint64_t;using WIDE=__uint128_t;
const array<int,11>E={0,60,124,198,274,334,430,490,550,610,670};
WIDE p128(const string&s){WIDE x=0;for(auto c:s)x=x*10+c-'0';return x;}
string s128(WIDE x){if(!x)return "0";string s;while(x){s.push_back('0'+int(x%10));x/=10;}reverse(s.begin(),s.end());return s;}
void set128(mpz_t x,WIDE n){U a[2]={U(n),U(n>>64)};mpz_import(x,2,-1,8,0,0,a);}
bool sp(int a){if(a<2)return false;for(int k=2;k*k<=a;k++)if(a%k==0)return false;return true;}
struct Sieve{int p,re;vector<int> shifts;};
int main(int argc,char**argv){
 ifstream in(argv[1]);int K=stoi(argv[2]), rowmax=stoi(argv[3]), bound=stoi(argv[4]), low=stoi(argv[5]);
 string w; in>>w; WIDE W=p128(w);vector<pair<WIDE,int>>A;
 for(string s;int(A.size())<rowmax && in>>s;){int m;in>>m;A.push_back({p128(s),m});}
 vector<Sieve>D;for(int p=2;p<=bound;p++)if(W%p&&sp(p)){
  int a=int(W%p),i=1;while(a*i%p!=1)i++;
  vector<int>v;for(int e:E)v.push_back((p-int(U(i)*e%p))%p);
  sort(v.begin(),v.end());v.erase(unique(v.begin(),v.end()),v.end());D.push_back({p,i,v});
 }
 U passed=0,tuples=0;int rows=0;bool found=false;
 cerr<<"rows "<<A.size()<<" stride "<<s128(W)<<" width "<<K<<" sieve "<<D.size()<<endl;
 #pragma omp parallel
 {
 mpz_t zz;mpz_init(zz);
 auto prime=[&](WIDE n){set128(zz,n);return mpz_probab_prime_p(zz,1)>0;};
 #pragma omp for schedule(dynamic,4) reduction(+:passed,tuples)
 for(int r=0;r<(int)A.size();r++){
  if(__atomic_load_n(&found,__ATOMIC_RELAXED))continue;
  WIDE s=A[r].first+W*U(low);vector<uint8_t>B(K);
  for(auto&d:D){
   int t=(d.p-U(s%d.p)*d.re%d.p)%d.p;
   for(int h:d.shifts){int i=t+h;if(i>=d.p)i-=d.p;for(;i<K;i+=d.p)B[i]=1;}
  }
  for(int k=0;k<K;k++)if(!B[k]){
   WIDE n=s+W*U(k);if(n<=bound)continue;passed++;
   bool live=true;for(int e:E)if(!prime(n+e)){live=false;break;}if(!live)continue;tuples++;
   vector<int>Q;for(int e=2;e<670;e+=2)if(!binary_search(E.begin(),E.end(),e)&&prime(n+e))Q.push_back(e);
   #pragma omp critical
   {
    if(Q.empty()){cout<<"FOUND "<<s128(n)<<" "<<r<<" "<<k+low<<endl;__atomic_store_n(&found,true,__ATOMIC_RELAXED);}
    else{cout<<"near "<<s128(n)<<" "<<Q.size()<<":";for(int e:Q)cout<<" "<<e;cout<<endl;}
   }
   if(Q.empty())break;
  }
  #pragma omp critical
  {if(++rows%2000==0)cerr<<"rows done "<<rows<<endl;}
 }
 mpz_clear(zz);
 }
 cout<<"END "<<rows<<" "<<passed<<" "<<tuples<<" "<<found<<endl;
}

```
