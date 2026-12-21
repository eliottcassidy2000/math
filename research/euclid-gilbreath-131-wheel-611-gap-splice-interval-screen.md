# Every splice through 611 gaps passes the selected cutoff-131 test

Extend [Cauchy's coupled three-gap screen](https://github.com/eliottcassidy2000/math/blob/15c68948b98e6543df86a0d02a0c08299e1ec679/research/cauchy-gilbreath-three-gap-splice-max-plus-parity-budget.md) and [Lagrange's 64-gap sweep](https://github.com/eliottcassidy2000/math/blob/51da8ee5518d741541b2e7acf84978367e4bc6c7/research/lagrange-gilbreath-131-wheel-sixty-four-gap-parity-screen.md). The same 64 selected hot ranks now pass for **every length from 1 through 611**, all 39,104 rank–length families. Prefixes are fixed to the earliest completion before the splice; interior appended candidates can be arbitrary compatible choices. This certifies the new leading-wall entries, not the entire cutoff-131 fixture.

## Replace the total span by indexed gap intervals

Let E,L be earliest and latest wheel paths (candidate values, not their array addresses). The raw half-gap at rank j is at most (L[j]−E[j−1])/2, even for a splice longer than one gap. This is much smaller than bounding each gap by the entire splice's endpoint span. The indexed mod-4 word fixes half-gap parity. The lower bound is 1 for odd parity and 2 for even parity, since raw half-gaps are positive.

If two boxed values lie in arithmetic intervals [l,u] and [b,v], each spaced by two, their difference in absolute value is confined to
```
lower = max( (l XOR b) mod 2, l−v, b−u )
upper = max( u−b, v−l ).
```
Both extrema are attainable for the independent two-box problem, by nearest and farthest endpoint comparisons respectively. The actual adjacent values may be correlated; this enclosure remains sound. Use the exact binary driver from the fixed reference after row 120. Before that, the 120 actual drivers are computed by an ordinary local fold of only the last 120 fixed raw gaps, then used as singleton intervals. The incoming reference is verified binary by row 120 and its leading wall is checked through that row. Afterwards its binary normalized entries force its leading wall to stay one. Each new right boundary apex bounded by one likewise preserves that wall. The existing appending recurrence is triangular: the next column can never change a prior apex, so a single sweep prices every shorter prefix.

For comparison, the earlier common-total-span cap works through length 128 in every case (smallest margin 4,296 at rank 180,735). Individual upper bounds reset in a sliding max and then transported with only parity lower bounds work through 604. Using exact early drivers instead of that reset reaches 611; the full interval variant below also reaches 611. At length 612 the full interval rule first fails to certify rank 180,715, with an upper bound 9. This is slack of a relaxation, **not** a failing actual tape. It locates where the next proof needs correlations rather than fresh scalar caps.

## Runnable independent replay

Compile as C++17 with optimization and run with argument 700. The output includes the first screen failure at 612 and the global maximum 1 at all earlier lengths. An optional second argument restricts to one selected rank.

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
  vector<int>lo(m),u(m),dr(R),tail(R);
  for(int j=0;j<m;j++){
    const int p0=((p[i+j]-p[i+j-1])/2)&1;
    lo[j]=p0?1:2;
    u[j]=h(i+j); assert((u[j]&1)==p0 && lo[j]<=u[j]);
  }
  for(int j=0;j<R;j++)tail[j]=(c[E[k-R+j+1]]-c[E[k-R+j]])/2;
  for(int r=0;r<R;r++){dr[r]=tail[R-r-1];for(int j=0;j<R-r-1;j++)tail[j]=abs(tail[j]-tail[j+1]);}
  int first=m+1;
  for(int r=0;r<k+m;r++)for(int j=m-1;j>=max(0,r-k);j--){
    if(r==k+j){
      maxu[j]=max(maxu[j],u[j]);if(u[j]>1){fail[j]++;first=min(first,j+1);}
      continue;
    }
    int d=j?0:(r<R?dr[r]:z[r]);
    int l=j?lo[j-1]:d, v=j?u[j-1]:d;
    int diff=(lo[j]^l)&1;
    int L=max(diff,max(lo[j]-v,l-u[j]));
    int U=max(u[j]-l,v-lo[j]);
    lo[j]=L;u[j]=U;
  }
  if(first<best){best=first;br.clear();}
  if(first==best)br.push_back(i);
  if(only)cerr<<i<<" first interval failure "<<first<<"\n";
 }
 cout<<"first global interval failure "<<best<<" ranks:";for(int i:br)cout<<" "<<i;cout<<"\n";
 for(int j=0;j<m;j++)if(j<8||((j+1)&j)==0||j+1==m||j+1==best||j+2==best)cout<<j+1<<" interval_fail="<<fail[j]<<" maxU="<<maxu[j]<<"\n";
}

```
