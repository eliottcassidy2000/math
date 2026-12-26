# Ternary depth 16: 52/25 upper policy, 103/50 finite-memory lower bracket

26 December 2026. Extend the [depth-15 one-sided 157/75 upper policy](https://github.com/eliottcassidy2000/math/commit/331358d79ee540cbfc7f2d690f35b789878b123c) with memory-resident sparse checkpoints. The actual finite worst-lift game now has 3^16=43,046,721 residues, 28,697,814 unit states and 86,093,442 state/lift contexts, action cutoff e<=12. Exact C++ integer replay gives

    f_80 + 103 <= f_130 <= f_80 + 104, componentwise.

Both extrema are attained. Unlike exact additive periodicity, this is a two-sided displacement bracket. It proves the finite-memory mean lies in [103/50,104/50]=[2.06,2.08], not the true infinite-information mean.

The constructive upper potential is
    Q = min_(0<=t<50) (50 f_(80+t)-104t),
    min Q=7566, max Q=8470, span 904.
Every entry is even; use P=Q/2. The full literal scan gives max over all lift contexts of the best scaled excess exactly 104 before division, hence
    25 e+P(y)<=52+P(u),  span P=452,
    s_R<=(52 R+452)/25.

For the fresh 5->107 negative departure followed by the positive cost-one congruence-tail construction, this reduces the upper coefficient of extra odd depth to
    (2*52/25-3) ln2/ln(3/2) = (29/25) ln2/ln(3/2)
      = 1.98303309797...
times k plus O(1), below two. This applies to the same free-m subprogression, not all fixed positive m. No global Collatz proof follows.

## Two-sided block comparison and sparse replay

For monotone, constant-equivariant Bellman T, a componentwise inequality f_(j+p)>=f_j+a gives T^(mp)f_j>=f_j+ma by induction. Since f_j is bounded on the finite state set, comparison with the zero initial vector shows limiting worst-state average >=a/p. Likewise the upper one-sided inequality gives the upper bound and the minimum-layer potential as in the earlier result. The lower bound here is for the K=16 cutoff-e game; the limiting full-information optimum can be smaller, as in the [memory-limit theorem](https://github.com/eliottcassidy2000/each-problem/commit/20d54f929a29b1a67633f02ae607dbcf68d9de75).

To avoid storing every Bellman layer, the executed program retained checkpoints every twenty steps and tested componentwise largest differences at every tenth step. Upon obtaining the 80->130 certificate it reconstructed the intervening fifty layers from the saved checkpoint f_80 and accumulated the exact potential minimum, then scanned every context independently. This uses memory for the transition table and sparse checkpoints rather than the complete transient. Native C++ parallel computation was used on the available cloud computer; the proof is the integer inequalities, not a timing benchmark. In particular neither float rounding nor hash collisions are needed for this certificate.

```cpp
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
int main(int argc,char**argv){
 int k=argc>1?atoi(argv[1]):16,N=argc>2?atoi(argv[2]):280;
 int m=1;for(int i=0;i<k;i++)m*=3;int n=m-m/3;
 auto ix=[](int x){return x-x/3-1;};
 vector<uint32_t> tr((size_t)n*12);
 #pragma omp parallel for schedule(static)
 for(int s=1;s<m;s++)if(s%3){int at=12*ix(s);for(int l=0;l<3;l++){int u=s+l*m,j=0;for(int e=u%3==1?1:2;e<=12;e+=2){long long y=((1LL<<e)*u+1)/3;if(y%3){tr[at++]=16u*ix(y%m)+e;j++;}}if(j!=4)abort();}}
 cerr<<"k="<<k<<" states="<<n<<" transition-ready\n";
 auto T=[&](const vector<uint16_t>&f,vector<uint16_t>&g){
 #pragma omp parallel for schedule(static)
 for(int s=0;s<n;s++){auto t=tr.data()+12LL*s;auto v=[&](int i){uint32_t a=t[i];return int(a&15)+f[a>>4];};int a=min(min(v(0),v(1)),min(v(2),v(3))),b=min(min(v(4),v(5)),min(v(6),v(7))),c=min(min(v(8),v(9)),min(v(10),v(11)));g[s]=max(a,max(b,c));}};
 vector<uint16_t> f(n),g(n);map<int,vector<uint16_t>> checkpoints;checkpoints[0]=f;
 int J=-1,I=-1,C=-1;double best=157.0/75,start=omp_get_wtime();
 for(int i=1;i<=N;i++){
 T(f,g);swap(f,g);
 if(i%10==0){int lo=65536,hi=0;
 #pragma omp parallel for reduction(min:lo) reduction(max:hi)
 for(int s=0;s<n;s++){lo=min(lo,int(f[s]));hi=max(hi,int(f[s]));}
 cerr<<"iter="<<i<<" min="<<lo<<" max="<<hi<<" sec="<<omp_get_wtime()-start<<"\n";
 for(auto &[j,old]:checkpoints)if(i-j>=30){int d=0;
 #pragma omp parallel for reduction(max:d)
 for(int s=0;s<n;s++)d=max(d,int(f[s])-int(old[s]));
 if(double(d)/(i-j)<best){best=double(d)/(i-j);J=j;I=i;C=d;cerr<<"block j="<<J<<" i="<<I<<" c="<<C<<" rate="<<setprecision(15)<<best<<"\n";}}
 }
 if(i%20==0)checkpoints[i]=f;
 if(J>=0&&best<=2.085&&i>=150)break;
 }
 if(J<0){cout<<"no improved block\n";return 0;}
 // Best one-sided drift is componentwise certified and reconstruct only the needed p layers.
 int p=I-J;f=checkpoints[J];
 vector<int> P(n,INT_MAX);for(int t=0;t<p;t++){
 #pragma omp parallel for schedule(static)
 for(int s=0;s<n;s++)P[s]=min(P[s],p*int(f[s])-C*t);
 T(f,g);swap(f,g);
 }
 int dmax=0,dmin=INT_MAX,lo=INT_MAX,hi=INT_MIN;
 #pragma omp parallel for reduction(max:dmax,hi) reduction(min:dmin,lo)
 for(int s=0;s<n;s++){int d=int(f[s])-int(checkpoints[J][s]);dmax=max(dmax,d);dmin=min(dmin,d);lo=min(lo,P[s]);hi=max(hi,P[s]);}
 int worst=INT_MIN;
 #pragma omp parallel for reduction(max:worst)
 for(int s=0;s<n;s++)for(int l=0;l<3;l++){int v=INT_MAX;for(int j=0;j<4;j++){auto w=tr[12LL*s+4*l+j];v=min(v,p*int(w&15)+P[w>>4]-P[s]);}worst=max(worst,v);}
 cout<<"k="<<k<<" j="<<J<<" i="<<I<<" c="<<C<<" p="<<p<<" min_drift="<<dmin<<" max_drift="<<dmax<<" min="<<lo<<" max="<<hi<<" span="<<hi-lo<<" worst="<<worst<<" contexts="<<3LL*n<<"\n";
 if(worst>C||dmax>C)return 1;
}

```

Compile with C++17/OpenMP. Arguments 16 280 reproduce the following output (the explicit stopping gate exits at 150, then reconstructs the best block):
```
block j=40 i=100 c=125 rate=2.08333333333333
block j=80 i=130 c=104 rate=2.08
k=16 j=80 i=130 c=104 p=50 min_drift=103 max_drift=104 min=7566 max=8470 span=904 worst=104 contexts=86093442
```
Independent profile checkpoints: f80 min152 max170, f130 min256 max274, f150 min297 max315.

Archive links: [the original fixed-depth uniform policy](https://github.com/eliottcassidy2000/each-problem/commit/619dad6fa7395d1a8228da878e960bd70d95f3e2) keeps a literal lift state; [the marked all-height cost certificate](https://github.com/eliottcassidy2000/math/commit/344f83c4df3a5cc26f6dd925d68360a35b964479) concerns individual negative-cycle germs rather than a worst-unit average; [the new clipped odd-shell law](https://github.com/eliottcassidy2000/math/commit/8ce8592e62eff88d315964957bd44a05a31f937b) tightens the independent physical lower side. The upper rate, finite game lower bracket and physical marked lower side remain distinct.
