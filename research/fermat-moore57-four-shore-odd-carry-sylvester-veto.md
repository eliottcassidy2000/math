# Small odd opposite shores fail the Moore-57 four-vertex-shore carry test

**Conditional marked-support exclusion.** In the balanced branch marking at a root of a hypothetical Moore(57,2) graph, there is no bipartite diameter-four mixed component with a distance-four pair on a shore of size four, at least two universal vertices on that shore, and opposite shore size 3, 5 or 7. This excludes the first odd-order exceptions permitted by the [local carry kernel](https://github.com/eliottcassidy2000/math/blob/716a5f06301c6e809bea09fc3bd104318b977672/research/ramanujan-moore57-bipartite-diameter-four-carry-kernel.md) and [mod-two leakage Gram](https://github.com/eliottcassidy2000/math/blob/b52377343f18bf98bb18bfbc17568a74b472fed5/research/moore57-bipartite-even-component-carry-gram-veto.md), including the zero-second-carry branch on these same supports. This is not a Moore-57 nonexistence proof. The degree context is [Hoffman and Singleton](https://www.mathpuzzle.com/MAA/29-HoffmanSingleton/Venn%20Diagrams/ibmrd0405H.pdf).

## Fix the support and keep the entire cross matrix

The two vertices at distance four have disjoint nonempty opposite neighborhoods, of sizes k,l. Neither is universal, so the other two vertices are exactly the two universal vertices. Order the shores so the first two rows of the mixed cross matrix are supported on the first k columns and the following l columns, respectively. Their order can be chosen k≤l. All remaining positions in the bottom two rows are mixed. These are precisely 2, 6 and 12 abstract supports for opposite shore sizes 3, 5 and 7 (only partitions of the column labels are involved).

The component is nonspanning. The first exchange digit vanishes on it by the far-transport argument. For the second digit, the local kernel says either all exchanges are multiples of four or the edges incident with both universal vertices have exchange 2 modulo four. In both cases the first two rows have mixed correlation numerators (over 7) in {±1,±3,±5}, all nonzero modulo 7. In the bottom rows the permissible values are those same odd numerators in the zero branch and {0,±2,±4,±6} in the nonzero branch. A mixed edge can have correlation 0; do not force the bottom rows nonzero in the first screen.

Let S,T be the symmetric zero-diagonal matrices of clean signs within the two shores. Let X be the rectangle of mixed numerators, zero at clean cross positions. Every cross pair has no common mixed neighbor. Its one-mixed-route equation, after multiplying by 7 and reducing mod 7, is exactly

    X + S X + X T = 0.

Outside the component both steps are clean and vanish in this reduction. Switching each branch's marked sign conjugates S,T and acts on the corresponding row/column of X without changing zeros. Normalize the first row of each sign matrix to all plus off the diagonal. For each pair of normalized sign matrices, solve the homogeneous linear system with the prescribed zero positions. If a mandatory coordinate (first two rows on their support) is the zero functional on the kernel, reject. This is a necessary test over the whole kernel, not a check on just one generator.

For opposite size 3 and 5 no sign pair passes. For 7 only (k,l)=(2,5) passes, for one normalized sign pair, mask 261895 in the code below. Its kernel has dimension two; the two free coordinates have zero-based positions 15 and 20 in the ordered list of mixed edges, and are called s,t. The displayed residual formulas check all three things independently: those two coordinates are free, the formula gives a solution for each parameter pair, and the elimination gives dimension two. For size 3 there is also a spectral shortcut: a signed K3 switches to a constant sign. Its two-dimensional eigenspace would require an eigenvalue 1 or −1 for I+S. The switched K4 sign classes have spectra for I+S given by {4,0,0,0}, {−2,2,2,2}, and {0,2,1±√5}, none admitting 1 or −1 over F7. Hence all rows of X live on the full-support constant-sign line or are zero. This cannot realize either partially supported mandatory row.

## The last kernel is incompatible with actual leakage

Within the surviving sign pair, the allowed parity determines a unique signed representative of every permitted residue. This gives 24 vectors in the zero-carry case and 42 in the nonzero case. Fill the seven unmarked cross positions with arbitrary ±7 to obtain C=7A_H. The two disjoint-neighborhood vertices have no common mixed neighbor; the same one-mixed-route condition for that pair leaves 240 and 420 sign completions respectively.

Let K=49G_H, for the leakage Gram G of the balanced compression. Its entries are integers: globally G=56I−A−A², and 7A on every row meeting H is integral. It commutes with C because G is block diagonal over mixed components and commutes with A. Its diagonal at i is the sum of 49−x² over the mixed edges out of i, and off-diagonal positions can be nonzero only for a common mixed target. This follows by taking the inner products of the one-step leakage into each named branch. Cross positions are therefore zero, as is the pair of disjoint-neighborhood vertices. Leave the remaining 26 off-diagonals as entirely free integer variables. The full commutator CK−KC is linear in them. It is inconsistent for all 240 and all 420 completions already modulo 101, and the replay independently obtains the same result modulo 103. Even positivity is unnecessary for this exclusion.

The portable step is that a support-and-digit exception is first a constrained intertwiner, not an independent choice of edge residues. The linear compatibility test eliminates almost all sign choices before carrying integer diagonal data into the leakage commutator. This does not handle larger opposite shores, larger active shores, or components outside the stated hypothesis.

## Replay

Compile the first block with C++17 and invoke with each of 3, 5, 7. The normalized sign-pair counts per support are 16, 512 and 262144. Then run the standalone Node block for the one residual mask.

```cpp
#include <bits/stdc++.h>
using namespace std;
int main(int argc,char**argv){
 int b=argc==2?atoi(argv[1]):5,a=4;
 const int inv[]={0,1,4,5,2,3,6};
 auto md=[](int x){int y=x%7;return y<0?y+7:y;};
 for(int k=1;k<=b;k++)for(int l=k;k+l<=b;l++){
  vector<pair<int,int>> E;
  for(int j=0;j<k;j++)E.push_back({0,j});
  for(int j=k;j<k+l;j++)E.push_back({1,j});
  int m=E.size();for(int i:{2,3})for(int j=0;j<b;j++)E.push_back({i,j});
  long long z[30]={},pass=0;
  for(unsigned mask=0;mask<(1u<<(3+(b-1)*(b-2)/2));mask++){
   int L[4][4]={},R[7][7]={},p=0;
   for(int i=0;i<a;i++)for(int j=i+1;j<a;j++)L[i][j]=L[j][i]=(i==0||(mask>>p++&1))?1:-1;
   for(int i=0;i<b;i++)for(int j=i+1;j<b;j++)R[i][j]=R[j][i]=(i==0||(mask>>p++&1))?1:-1;
   int M[28][28]={},piv[28]={},used[28]={},d=E.size(),q=0;
   for(int i=0;i<a;i++)for(int j=0;j<b;j++)for(int h=0;h<d;h++){
    auto [s,t]=E[h];M[i*b+j][h]=md((i==s&&j==t)+(j==t?L[i][s]:0)+(i==s?R[t][j]:0));
   }
   for(int h=0;h<d;h++){
    int w=q;while(w<a*b&&!M[w][h])w++;if(w==a*b)continue;
    for(int s=h;s<d;s++)swap(M[w][s],M[q][s]);
    int f=inv[M[q][h]];for(int s=h;s<d;s++)M[q][s]=md(f*M[q][s]);
    for(int i=0;i<a*b;i++)if(i!=q&&M[i][h]){
     int g=M[i][h];for(int s=h;s<d;s++)M[i][s]=md(M[i][s]-g*M[q][s]);}
    used[h]=1;piv[q++]=h;
   }
   z[d-q]++;bool bad=false;
   for(int w=0;w<q;w++)if(piv[w]<m){
    bool forced=true;for(int f=0;f<d;f++)if(!used[f]&&M[w][f])forced=false;
    if(forced)bad=true;}
   if(!bad){pass++; assert(b==7&&k==2&&l==5&&mask==261895&&d-q==2);}
  }
  assert(pass==(b==7&&k==2&&l==5));
  cout<<b<<" "<<k<<" "<<l<<" pass "<<pass<<" dim:";
  for(int u=0;u<30;u++)if(z[u])cout<<" "<<u<<":"<<z[u];
  cout<<endl;
 }
}

```

```js

const mask=261895,a=4,b=7,n=a+b;
const E=[[0,0],[0,1],...Array.from({length:5},(_,j)=>[1,j+2]),...Array.from({length:7},(_,j)=>[2,j]),...Array.from({length:7},(_,j)=>[3,j])];
const Miss=[];for(let i=0;i<a;i++)for(let j=0;j<b;j++)if(!E.some(([k,l])=>i===k&&j===l))Miss.push([i,j]);
let p=0;
function signed(n){let D=Array.from({length:n},()=>Array(n).fill(0));for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)D[i][j]=D[j][i]=i===0||(mask>>p++&1)?1:-1;return D;}
let A=signed(a),B=signed(b),r7=x=>((x%7)+7)%7;
const GPos=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if((i<a)===(j<a)&&!(i===0&&j===1))GPos.push([i,j]);
function scan(P,carry){
 const mod=x=>((x%P)+P)%P, inv=Array(P).fill(0);
 for(let i=1;i<P;i++)for(let j=1;j<P;j++)if(i*j%P===1)inv[i]=j;
 function ok(C,diag){
 let M=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  let row=GPos.map(([u,v])=>+(j===u)*C[i][v]+(j===v)*C[i][u]-(i===u)*C[v][j]-(i===v)*C[u][j]);
  row.push(C[i][j]*(diag[i]-diag[j]));M.push(row.map(mod));
 }
 let q=0,d=GPos.length;
 for(let h=0;h<d;h++){
  let w=M.findIndex((r,i)=>i>=q&&r[h]);if(w<0)continue;[M[w],M[q]]=[M[q],M[w]];
  let R=M[q++],f=inv[R[h]];for(let k=h;k<=d;k++)R[k]=mod(R[k]*f);
  for(let j=q;j<M.length;j++)if(M[j][h]){let W=M[j],g=W[h];for(let k=h;k<=d;k++)W[k]=mod(W[k]-g*R[k]);}
 }
 return !M.slice(q).some(r=>r[d]);
 }
 const G=()=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i<a&&j<a?7*A[i][j]:i>=a&&j>=a?7*B[i-a][j-a]:0));
 let kept=0,total=0,zeroRoute=0,after=0,recs=[];
 for(let s=0;s<7;s++)for(let t=0;t<7;t++){
  let x=[-s-5*t,-6*s-2*t,...Array(5).fill(-4*s-6*t),-6*s,-s,...Array(5).fill(-s-6*t),-s,s,...Array(4).fill(-6*t),t].map(r7);
  if(!(carry?x.slice(0,7):x).every(Boolean))continue;
  // Independently check the complete Sylvester equation against the printed kernel.
  let X=Array.from({length:a},()=>Array(b).fill(0));
  E.forEach(([i,j],k)=>X[i][j]=x[k]);
  for(let i=0;i<a;i++)for(let j=0;j<b;j++){
    let c=X[i][j];for(let k=0;k<a;k++)c+=A[i][k]*X[k][j];for(let k=0;k<b;k++)c+=X[i][k]*B[k][j];if(r7(c))throw Error('kernel');
  }
  x=x.map((z,i)=>z%2===(i<7||!carry?1:0)?z:z-7);
  const C=G(),diag=Array(n).fill(0);
  E.forEach(([i,j],k)=>{C[i][j+a]=C[j+a][i]=x[k];diag[i]+=49-x[k]**2;diag[j+a]+=49-x[k]**2;});
  kept++;
  for(let c=0;c<1<<Miss.length;c++){
   total++;Miss.forEach(([i,j],k)=>C[i][j+a]=C[j+a][i]=(c>>k&1)?7:-7);
   if(r7(C[0][1]+C[0].reduce((s,z,k)=>s+z*C[k][1]/7,0)))continue;
   zeroRoute++;if(ok(C,diag)){after++;recs.push([s,t,c]);}
  }
 }
 return {P,kept,total,zeroRoute,after,recs};
}
for(const P of [101,103])for(const z of [0,1]){
 const a=scan(P,z), got=[a.kept,a.total,a.zeroRoute,a.after].join();
 if(got!==(z?'42,5376,420,0':'24,3072,240,0'))throw Error(got);
 console.log(z,a);
}

```
