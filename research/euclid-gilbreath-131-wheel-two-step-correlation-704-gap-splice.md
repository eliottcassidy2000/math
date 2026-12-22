# Cutoff-131 selected splice certificate: 704 gaps using a two-row correlation

**Finite rigorous advance on the relaxed wheel model.** The [previous indexed interval test](https://github.com/eliottcassidy2000/math/blob/61df6ec63ca13772eac77f4d235a13ede447db57/research/euclid-gilbreath-131-wheel-611-gap-splice-interval-screen.md) certified 611 gaps at all 64 selected hot ranks, with first inconclusive length612 at rank180715. Retain correlation across two successive absolute-difference rows rather than boxing the two intermediate values independently. The same fixed-earliest-prefix splice model now certifies **all 64 ranks and all lengths 1–704, i.e. 45,056 rank-length families**. The next relaxation failure is length705 at rank180719, upper3. At the former bottleneck rank180715 first failure moves to706, upper2. Neither upper bound is an exhibited failing tape.

## Exact local inequality

For real x,y,z,

    ||x−y|−|y−z|| ≤ |x−z|.

This reverse triangle inequality uses the common middle value before forgetting the operands. In the appended-column indexing, let X_{r,j} be the normalized half-gap difference at row r and appended position j. The ordinary recurrence X_{r+1,j}=|X_{r,j}−X_{r,j−1}| gives

    X_{r+1,j} ≤ |X_{r−1,j}−X_{r−1,j−2}|  (r≥1,j≥2).

Retain two previous row boxes. Intersect the ordinary upper bound with max(U_{r−1,j}−L_{r−1,j−2}, U_{r−1,j−2}−L_{r−1,j}). Lower bounds remain the exact independent two-box bound including parity. Both upper bounds hold for every physical tape; selecting the smaller cannot lose a candidate. All these bounds have the required parity. For j=0,1 the simpler replay below uses only the old interval transport. Extending the skip to exact old drivers in these two columns makes no further difference at the old first bottleneck.

Example explaining why this is a *correlation* and not a tighter raw box: x=z=5, y∈{0,2,4}. Each first difference lies in {1,3,5}; independent boxes allow second difference 4, whereas the two-step inequality forces zero. A four-step endpoint-only analogue is false: raw row (2,5,9,3,3) gives fourth difference3, but endpoint distance1.

The frozen reference is checked as before: row120 binary, leading wall all ones up to it, later fixed drivers binary with parity from the indexed bit word. If all remaining appended boxes become binary after that row, they remain binary; the optional early exit prices all remaining apex entries by at most one. Every prior apex is independent of later appended columns, so each length up to the global first inconclusive length is certified for every permitted completion. The proof says nothing about arbitrary earlier completion prefixes or infinite Gilbreath.

## Exact replay

C++17, O3. Use `./replay 850 0 1` for all 64 ranks with the two-row cut, `./replay 700 180715 0` for the previous baseline bottleneck. The all-rank scan gives first global interval failure 705 rank180719, maxU=1 for704, maxU=3 for705; the single-rank replay at180715 gives first failure706. Runtime on the native test was about31 seconds for the 850 all-rank sweep. Output maxU=0 can mean an early binary stop, which is a proof of upper≤1 rather than an exact mass statistic.

```cpp
#include <algorithm>
#include <vector>
#include <iostream>
#include <cstdlib>
#include <cassert>
using namespace std;
int main(int argc,char**argv){
 int m=argc>1?atoi(argv[1]):128, only=argc>2?atoi(argv[2]):0;
 const int N=1<<20,M=16290089,R=120,cut=131;
 vector<unsigned short> f(M+1);vector<int> p,c,E(N+1),L(N+1);
 for(int q=3;q*q<=M;q+=2)if(!f[q])for(int x=q*q;x<=M;x+=2*q)if(!f[x])f[x]=q;
 for(int x=3;x<=M;x+=2){if(!f[x])p.push_back(x);if(!f[x]||f[x]>cut)c.push_back(x);}
 assert(p[N]==M);
 for(int k=1,j=0;k<=N;k++){do{j++;}while((c[j]^p[k])&2);E[k]=j;}
 for(int k=N-1,j=L[N]=c.size()-1;k>=0;k--){do{j--;}while((c[j]^p[k])&2);L[k]=j;}
 auto h=[&](int i){return (c[L[i]]-c[E[i-1]])/2;};
 auto cmp=[&](int i,int j){long long a=1LL*h(i)*j,b=1LL*h(j)*i;return a!=b?a>b:i<j;};
 vector<int>A;for(int a=0;a<N-2;a+=6000){vector<int> z;for(int i=max(1,a);i<min(N-2,a+6000);i++)if(10LL*h(i)>3LL*i)z.push_back(i);sort(z.begin(),z.end(),cmp);for(int k=0;k<min(8,(int)z.size());k++)if(z[k]>100)A.push_back(z[k]);}
 sort(A.begin(),A.end(),cmp);A.resize(64);
 int n=*max_element(A.begin(),A.end())-1;vector<int> row(n);for(int j=0;j<n;j++)row[j]=(c[E[j+1]]-c[E[j]])/2;
 int cap=*max_element(row.begin(),row.end()),wall=1;for(int r=0;r<R;r++){wall=abs(wall-2*row[0]);assert(wall==1);for(int j=0;j<n-r-1;j++)row[j]=abs(row[j]-row[j+1]);}
 assert(cap==63&&*max_element(row.begin(),row.begin()+n-R)<=1);
 vector<int> maxu(m),fail(m); int best=m+1; vector<int> br;
 for(int i:A){if(only&&i!=only)continue;assert(i+m-1<=N);
  int k=i-1,n2=1;while(n2<k)n2*=2;vector<unsigned char>z(n2);
  for(int j=0;j<k;j++)z[j]=((c[E[k-j]]-c[E[k-j-1]])>>1)&1;
  for(int d=1;d<n2;d*=2)for(int j=0;j<n2;j+=2*d)for(int u=0;u<d;u++)z[j+d+u]^=z[j+u];
  vector<int>lo(m),u(m),dr(R),tail(R),prevlo(m),prevhi(m),oldlo(m),oldhi(m); bool skip=argc<=3 || atoi(argv[3]);
  for(int j=0;j<m;j++){
    const int p0=((p[i+j]-p[i+j-1])/2)&1;
    lo[j]=p0?1:2;
    u[j]=h(i+j); assert((u[j]&1)==p0 && lo[j]<=u[j]);
  }
  for(int j=0;j<R;j++)tail[j]=(c[E[k-R+j+1]]-c[E[k-R+j]])/2;
  for(int r=0;r<R;r++){dr[r]=tail[R-r-1];for(int j=0;j<R-r-1;j++)tail[j]=abs(tail[j]-tail[j+1]);}
  int first=m+1;
  for(int r=0;r<k+m;r++){ bool binary=true; for(int j=m-1;j>=max(0,r-k);j--){
    if(r==k+j){
      maxu[j]=max(maxu[j],u[j]);if(u[j]>1){fail[j]++;first=min(first,j+1);}
      continue;
    }
    int d=j?0:(r<R?dr[r]:z[r]);
    int l=j?lo[j-1]:d, v=j?u[j-1]:d;
    int diff=(lo[j]^l)&1;
    int L=max(diff,max(lo[j]-v,l-u[j]));
    int U=max(u[j]-l,v-lo[j]);
    if(skip && r>=1 && j>=2) U=min(U,max(prevhi[j]-prevlo[j-2],prevhi[j-2]-prevlo[j])); assert(L<=U); oldlo[j]=L;oldhi[j]=U; if(U>1) binary=false;
  } lo.swap(prevlo);u.swap(prevhi);lo.swap(oldlo);u.swap(oldhi); if(binary && r>=R) break; }
  if(first<best){best=first;br.clear();}
  if(first==best)br.push_back(i);
  if(only)cerr<<i<<" first interval failure "<<first<<"\n";
 }
 cout<<"first global interval failure "<<best<<" ranks:";for(int i:br)cout<<" "<<i;cout<<"\n";
 for(int j=0;j<m;j++)if(j<8||((j+1)&j)==0||j+1==m||j+1==best||j+2==best)cout<<j+1<<" interval_fail="<<fail[j]<<" maxU="<<maxu[j]<<"\n";
}

```

## Three archival lenses

- [S125 named-port Green matrix](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session125_rooted_forest_numeration_20261031/README.md): even an identical source graph/count and degree-one arrival have different outcomes at the two ports; here the two independently equal interval reports hide the shared middle input.
- [S140 exact displacement versus modular closure](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session140_collatz_hexagonal_geometry_20261102/SYNTHESIS.md): exact cycle summation keeps the endpoints rather than losing them to separately placed arrows. Here the shared operand yields an exact two-step cancellation bound beyond Rule90 parity alone.
- [S141 common directed square-path blocks](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session141_metric_aliquot_square_paths_20261102/SYNTHESIS.md): actual joint block compatibility changes triple response although marginal path counts agree. Likewise adjacent absolute differences are not independent; the shared-middle cut is the first nontrivial joint constraint.

Next objective: propagate named two-distance correlations or exact triple-cell polytopes beyond this simple reverse-triangle skip, then address the remaining actual-prime adjacency issue. No global Gilbreath proof claimed.
