# Ternary depth 14: exact 192/91 worst-lift negative inverse policy

26 December 2026. Continue the [depth-13 verified 17/8 policy](https://github.com/eliottcassidy2000/each-problem/commit/f319be5e01525a562b4117843460999ead3399cf). Same negative inverse map y=(2^e u+1)/3 on odd units, action cutoff e<=12, adversary reveals the next trit before the action. Increased memory yields a strictly smaller exact finite-game mean:

    K=14, modulus 4,782,969, unit states 3,188,646,
    f_245 = f_154 + 192 componentwise,
    period 91, exact finite mean 192/91 = 2.10989010989...,
    P=min_(0<=t<91)(91 f_(154+t)-192t),
    min(P)=28372, max(P)=29857, span 1485.
    max over all 9,565,938 state/lift contexts of the best potential excess = 192.

This proves an integer inverse policy with total cost
    s_R <= (192 R+1485)/91.
The original 17/8 result has mean 2.125; this is a strict improvement. For the fresh departure 5->107 and the free-m cost-one continuation construction discussed in the same source, the upper coefficient on extra odd depth for 110 ascents is now
    (2*192/91-3) ln2/ln(3/2)
    = (111/91) ln2/ln(3/2) = 2.08522805868...
times k plus O(1), rather than 2.136889... . This is an existence construction on a congruence progression, not for every fixed positive m. It also does not identify the limiting full-information worst-start mean or the best rate from a single marked germ.

## Exact certificate argument

Define T f(u)=max_{a=0,1,2} min_{legal e<=12} (e+f(y mod 3^K)) using u+a3^K for the actual lift. Every unit/lift has four legal actions in the six parity-compatible exponents. The table starts f_0=0 and uses integer min/max only. Monotonicity and constant-equivariance imply any equality f_(j+p)=f_j+c gives the same drift on all later iterates, hence exact average c/p. The minimum of p normalized layers P as above satisfies the superharmonic inequality (max over lifts, min over legal actions)
    p e+P(y)<=P(u)+c.
Indeed monotonicity bounds the next layer by the minimum of shifted normalized layers, and the periodic end is the starting layer plus c. The direct literal scan of every context also verifies this inequality without relying on the argument about the minimum. Telescope and use the exact span to get the cost bound.

The executed C++ replay below computes packed transitions from literal integer u, tests componentwise equality after sample-hash candidates (the hash is only a search index), and checks the resulting potential with all state/lift contexts. No numerical tolerance enters. A 64-bit product is used to avoid overflow at higher depths. The independently derived [marked endpoint cost atlas](https://github.com/eliottcassidy2000/math/commit/344f83c4df3a5cc26f6dd925d68360a35b964479) still studies a different optimization, the best fresh chain from a fixed germ instead of a uniform worst unit.

```cpp
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
int main(int argc,char**argv){
 int k=argc>1?atoi(argv[1]):14,N=argc>2?atoi(argv[2]):300;
 int m=1;for(int i=0;i<k;i++)m*=3;
 int n=m-m/3; auto ix=[](int x){return x-x/3-1;};
 vector<uint32_t> tr((size_t)n*12);
 #pragma omp parallel for schedule(static)
 for(int s=1;s<m;s++)if(s%3){int at=12*ix(s);
 for(int l=0;l<3;l++){int u=s+l*m,j=0;for(int e=u%3==1?1:2;e<=12;e+=2){long long y=((1LL<<e)*u+1)/3;if(y%3){tr[at++]=16u*ix(y%m)+e;j++;}}if(j!=4)abort();}}
 cerr<<"k="<<k<<" states="<<n<<" transition-ready\n";
 auto T=[&](const vector<uint16_t>& f,vector<uint16_t>&g){
 #pragma omp parallel for schedule(static)
 for(int s=0;s<n;s++){auto t=tr.data()+12LL*s;auto v=[&](int i){uint32_t a=t[i];return int(a&15)+f[a>>4];};
 int a=min(min(v(0),v(1)),min(v(2),v(3))),b=min(min(v(4),v(5)),min(v(6),v(7))),c=min(min(v(8),v(9)),min(v(10),v(11)));g[s]=max(a,max(b,c));}};
 vector<vector<uint16_t>> H;H.push_back(vector<uint16_t>(n));unordered_map<uint64_t,vector<int>> seen;
 auto key=[&](const vector<uint16_t>&f){uint64_t h=0;int anchor=f[0];for(int i=0;i<n;i+=997)h=(h^uint64_t(int(f[i])-anchor+65536))*1099511628211ULL;return h;};seen[key(H[0])].push_back(0);
 int J=-1,I=-1,C=-1;double start=omp_get_wtime();
 double best=17.0/8;int bj=-1,bi=-1,bc=-1;
 for(int i=1;i<=N;i++){
 H.emplace_back(n);T(H[i-1],H[i]);
 auto h=key(H[i]);if(auto it=seen.find(h);it!=seen.end())for(int j:it->second){int d=int(H[i][0])-int(H[j][0]),ok=1;
 #pragma omp parallel for reduction(&:ok) schedule(static)
 for(int s=0;s<n;s++)ok&=int(H[i][s])-int(H[j][s])==d;
 if(ok){J=j;I=i;C=d;break;}}
 seen[h].push_back(i);
 if(i%10==0||J>=0){int lo=65536,hi=0;
 #pragma omp parallel for reduction(min:lo) reduction(max:hi)
 for(int s=0;s<n;s++){lo=min(lo,int(H[i][s]));hi=max(hi,int(H[i][s]));}
 cerr<<"iter="<<i<<" min="<<lo<<" max="<<hi<<" sec="<<omp_get_wtime()-start<<"\n";}
 if(J>=0)break;
 if(i%10==0&&i>=20){for(int j=0;j<=i-20;j+=20){int d=0;
 #pragma omp parallel for reduction(max:d)
 for(int s=0;s<n;s++)d=max(d,int(H[i][s])-int(H[j][s]));
 if(double(d)/(i-j)<best){best=double(d)/(i-j);bj=j;bi=i;bc=d;cerr<<"block j="<<bj<<" i="<<bi<<" c="<<bc<<" rate="<<best<<"\n";}}}
 }
 if(J<0){cout<<"no exact period best "<<bj<<" "<<bi<<" "<<bc<<" "<<setprecision(15)<<best<<"\n";if(bj<0)return 0;J=bj;I=bi;C=bc;}
 int p=I-J;vector<int> P(n);int lo=INT_MAX,hi=INT_MIN;
 #pragma omp parallel for reduction(min:lo) reduction(max:hi)
 for(int s=0;s<n;s++){int v=INT_MAX;for(int t=0;t<p;t++)v=min(v,p*int(H[J+t][s])-C*t);P[s]=v;lo=min(lo,v);hi=max(hi,v);}
 int worst=INT_MIN;
 #pragma omp parallel for reduction(max:worst)
 for(int s=0;s<n;s++)for(int l=0;l<3;l++){int v=INT_MAX;for(int j=0;j<4;j++){auto w=tr[12LL*s+4*l+j];v=min(v,p*int(w&15)+P[w>>4]-P[s]);}worst=max(worst,v);}
 cout<<"k="<<k<<" j="<<J<<" i="<<I<<" c="<<C<<" p="<<p<<" min="<<lo<<" max="<<hi<<" span="<<hi-lo<<" worst="<<worst<<" contexts="<<3LL*n<<"\n";
 if(worst>C)return 1;
}

```

Command: compile with a C++17 compiler and OpenMP, then run with arguments 14 320 (or 14 245). Expected exact output after the period and potential:
```
k=14 j=154 i=245 c=192 p=91 min=28372 max=29857 span=1485 worst=192 contexts=9565938
```
Checkpoints f_i min/max: (10,10,25), (20,30,46), (220,452,468), (230,473,489), (240,494,510), (245,504,521). A separate lower-information counting obstruction and the [memory-limit proof](https://github.com/eliottcassidy2000/each-problem/commit/20d54f929a29b1a67633f02ae607dbcf68d9de75) remain applicable; this is an improved upper rung, not an unrestricted Collatz result.

Archive lenses: the [four-phase anchor compiler](https://github.com/eliottcassidy2000/math/blob/5295677628744dc6cad9fc56fb4ca04017fe4b0a/research/shannon-chan-pak-anchor-chain-complete-reset-smith-four-phase.md) keeps a literal finite-state update; the [signed free inverse-word law](https://github.com/eliottcassidy2000/each-problem/commit/b85314d2bed899d53b6e7f842f417c757f38b6d5) warns that preserving only costs cannot commute named exponents. The policy retains the next lift digit instead of treating the exponent menu as a commutative stock.
