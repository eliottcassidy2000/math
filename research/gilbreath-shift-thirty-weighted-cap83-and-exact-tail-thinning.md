# Exact tail thinning and a weighted cap-83 prime screen

The [named hazard law](https://github.com/eliottcassidy2000/math/blob/0098951feaef834614ad76cc1493d296eb8957e1/research/gilbreath-shift-thirty-wheel-survivor-hazard-reversals.md) assigns distinct local survival weights to unresolved sites. The sharp complement is an exact condition under which the rest of a finite CRT wheel needs **only the remaining count**, not the addresses.

## A lossless switch from marked masks to one count

Use half-offsets for odd primes, so that the shift-30 eleven-mark packet is E=(0,30,62,99,137,167,215,245,275,305,335). Let R be the current unresolved interior set. Call an odd prime q **collision-free for R** if all residues of R modulo q are distinct and disjoint from the endpoint residues. Among q above a fixed cutoff, mark as active precisely the prime divisors of a nonzero difference in R−R or R−E. Endpoint-to-endpoint differences affect the number (a_q=q-|E\bmod q|) of allowed choices, but not this criterion. In particular all q>335 are collision-free. Once collision-free for R, a prime remains so for every subset of R.

Process the active primes first in any finite secondary wheel (CRT makes the order irrelevant), retaining the actual residual sets or their distribution as needed. Now a collision-free prime q sends count j to j−1 with probability j/a_q, and otherwise leaves it at j. This is exact because each surviving site uses its own legal residue and chooses removal in exactly one physical start class. The obstruction is also exact for a thinning rule required to work for every subset: a singleton colliding with an endpoint has zero loss; two sites colliding with each other can be removed together. Either forbids the claimed kernel. Thus one need not retain addresses forever, or throw them away before the last collision.

From fixed count m, after any collision-free bank Q,
```
E[binom(N,j)] = binom(m,j) ∏_(q∈Q)(1−j/a_q).
P(N=k) = Σ_(j≥k) (−1)^(j−k) binom(j,k) binom(m,j) ∏_(q∈Q)(1−j/a_q).
```
The proof follows each fixed j-subset simultaneously. Numerically prefer the forward pure-death recursion to alternating cancellation. An explicit comparison with independent binomial survival has total variation at most
```
Σ_q (m/a_q) [1−(1−1/a_q)^(m−1)]
  ≤ m(m−1) Σ_q 1/a_q².
```
For one prime the actual deletion vector is categorical (at most one removal); under independent Bernoulli coordinates its total probability at singleton deletion vectors decreases by exactly the displayed summand, and mass at all other vectors increases. Couple prime by prime and map to survivor count; the independent comparison ends in Binomial(m, ∏_q(1−1/a_q)). This is a finite CRT experiment, not a model of actual prime occurrence. For example with m=40, use only primes 335<q≤4001. The live mean is about 28.0473; the exact recursion gives P(N=0) about 1.55·10⁻²² versus 1.04·10⁻²¹ for the independent binomial. Equal first moments need not price rare complete clearance well.

## Actual cap-83 scan

Replace the raw unresolved count in the [earlier beam](https://github.com/eliottcassidy2000/math/blob/956328f9089aa3fd299b26ad6e05690884e2e559/research/gilbreath-shift-fifteen-ten-prime-search-replay-and-shift-thirty.md) by the singleton hazard through odd primes 83<q≤335. Multiplying by a common tail factor does not change ranking. This is a beam heuristic, not an enumeration of wheel optima or a theorem that the weighted order outperforms the old order. Costs below use nearest-integer weights at scale 10^6.

With width 50,000 the cap-83 output contained 50,000 distinct residue classes, with 39, 40, 41 or 42 remaining interior addresses in respectively 1, 211, 12,339 and 37,449 of them. For the first output residue 69,797,929,287,393,764,063,439,298,823,113 modulo 267,064,515,689,275,851,355,624,017,992,790, the 39 residual sites make 29 of the primes 83<q≤2011 active, the last being 293. Of the 253 collision-free primes, 15 are already below 335. Their common survival factor is about 0.719716. Applying the active singleton weights first gives mean 31.9567; applying the exact count tail then gives mean 22.99975. This is one concrete marked-to-count switch, not just a generic estimate.

The 50,000 progressions were screened for their first 260,000 indices: exactly **13,000,000,000 distinct starts within this scan**, with 42,760,202 survivors of the endpoint sieve through prime 2011. None passed all eleven endpoint primality tests. Different residue classes of one modulus are disjoint; no cross-scan deduplication is asserted. This excludes a named family of finite tests, not shift 30 or Gilbreath.

### Replay

Compile the two snippets with `g++ -O3 -march=native beam.cpp -o beam` and `g++ -O3 -fopenmp scan.cpp -lgmp -o scan`. Run `./beam 83 50000 1 575013 > bank` and `OMP_NUM_THREADS=5 ./scan bank 260000 50000 2011 0`. Neither search requires storing the screened starts. The maximum index times the stride fits the 128-bit type.

```cpp
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;using Big=__uint128_t;
const vector<int>E={0,30,62,99,137,167,215,245,275,305,335};
using B=array<U,6>;
struct H{size_t operator()(const B&x)const{U h=0;for(U a:x)h=(h^(a+0x9e3779b97f4a7c15ULL))*0xbf58476d1ce4e5b9ULL;return h;}};
struct Row{B Uc;Big residue;U hash;int cost;};
string str(Big a){if(!a)return "0";string s;while(a){s.push_back('0'+a%10);a/=10;}reverse(s.begin(),s.end());return s;}
int mod(long long x,int p){return (x%p+p)%p;}
int main(int argc,char**argv){
 int maxp=atoi(argv[1]),K=atoi(argv[2]),mode=atoi(argv[3]);U salt=argc>4?stoull(argv[4]):0;
 vector<int>Ps;int w[384]={0};for(int p=3;p<=335;p+=2){
   if(any_of(Ps.begin(),Ps.end(),[&](int q){return p%q==0;}))continue;
   if(p<=maxp)Ps.push_back(p);
 }
 vector<int>tail;for(int p=maxp+1;p<=335;p++){bool ok=true;for(int d=2;d*d<=p;d++)if(p%d==0)ok=false;if(ok)tail.push_back(p);}
 B J{};int sum=0;for(int x=1;x<335;x++)if(!binary_search(E.begin(),E.end(),x)){
   J[x/64]|=1ULL<<(x%64); double z=1;
   if(mode)for(int p:tail){set<int> R;for(int e:E)R.insert(e%p);if(!R.count(x%p))z*=1.0-1.0/(p-R.size());}
   w[x]=llround(1000000*z);sum+=w[x];
 }
 vector<vector<pair<int,B>>>O(Ps.size());
 for(int i=0;i<(int)Ps.size();i++){int p=Ps[i];for(int r=0;r<p;r++){
  if(any_of(E.begin(),E.end(),[&](int e){return e%p==r;}))continue;
  B b{};for(int x=r;x<335;x+=p)if(x>0)b[x/64]|=1ULL<<(x%64);O[i].push_back({r,b});
 }}
 vector<Row>V{{J,1,salt,sum}},N;Big M=2;
 for(int j=0;j<(int)Ps.size();j++){
  int p=Ps[j],inv=1;while(int(M%p)*inv%p!=1)inv++;
  N.clear();for(Row const&v:V)for(auto const&[r,b]:O[j]){
   B x;int z=v.cost;
   for(int i=0;i<6;i++){U q=v.Uc[i]&b[i];x[i]=v.Uc[i]^q;while(q){int l=__builtin_ctzll(q);z-=w[64*i+l];q&=q-1;}}
   Big S=v.residue+M*mod(inv*mod(-2*r-int(v.residue%p),p),p);
   U a=v.hash*0x89da49d2d5f3aa5bull+r*0xa3c183fc2e039a3full+p*0xea0663be19bf860bull;
   a^=a>>29;a*=0xc81eb2762cd7cc1bull;a^=a>>23;
   N.push_back({x,S,a,z});
  }
  auto cmp=[](Row const&a,Row const&b){return a.cost!=b.cost?a.cost<b.cost:a.hash<b.hash;};
  if((int)N.size()>5*K){nth_element(N.begin(),N.begin()+5*K,N.end(),cmp);N.resize(5*K);}
  sort(N.begin(),N.end(),cmp);V.clear();unordered_set<B,H> seen;
  for(Row const&i:N){if(seen.insert(i.Uc).second)V.push_back(i);if((int)V.size()>=K)break;}
  M*=p;cerr<<p<<" "<<V.size()<<" "<<V.front().cost<<" "<<V.back().cost<<endl;
 }
 cout<<str(M)<<"\n";for(Row const&i:V){int cnt=0;for(U a:i.Uc)cnt+=__builtin_popcountll(a);cout<<str(i.residue)<<" "<<cnt<<"\n";}
}

```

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
