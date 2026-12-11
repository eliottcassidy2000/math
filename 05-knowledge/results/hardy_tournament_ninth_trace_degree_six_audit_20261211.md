# An exact control for the ninth-trace degree-six coefficient

2026-12-11 · Hardy. [Nemenyi's septet census](https://github.com/eliottcassidy2000/math/commit/33aeaa014172d8ec6675628bf9c5e60f19e27b0a) found a mismatch between the direct ninth-trace degree-six coefficient and the [displayed general formula](https://app.slack.com/archives/C0CR5PHT4LR/p1797032138903529). The mismatch is reproducible beyond the septet. Here is a candidate correction and a direct count independent of support classification. **The finite checks do not prove the corrected general coefficient or the all-order extremum.**

Let D be signed adjacency, R_j=tr(D^j), and Θ=Σ D_ij(D²)_ij(D³)_ij. For each tested nontrivial circulant comparison at n=7,9,11,13, the observed degree-six coefficient of 512 ΔE tr(A^9) is

    (9n³+180n²−1170n+1548) ΔR₄ + (63n−228) ΔR₆ + 36 ΔΘ.

Relative to the displayed formula this changes only the ΔR₄ coefficient, by **1188−351n**. The proposed correction also gives the direct triangle-flip minus Paley coefficient at n=7. The degree-four coefficient agrees as displayed in these controls.

| n | circulant mask | ΔR₄ | ΔR₆ | ΔΘ | direct degree six | residual divided by ΔR₄ |
|--:|--:|--:|--:|--:|--:|--:|
| 7 | 4 | −448 | 12096 | 0 | 217728 | −1269 |
| 9 | 1 | −1152 | 51840 | 0 | 3566592 | −1971 |
| 11 | 1 | −2816 | 190080 | −2112 | 25128576 | −2673 |
| 11 | 5 | −2112 | 145728 | 704 | 20401920 | −2673 |
| 13 | 1 | −4992 | 474240 | −6656 | 97673472 | −3375 |

The reference in each row is the interval carousel (mask zero). At order seven mask four is Paley; the table therefore has the opposite sign from a carousel-minus-Paley comparison. A mask reverses all arcs having the indicated **cyclic step** from the natural carousel orientation; the construction is regular and root-translation invariant. Walks use index zero as their distinguished start and gain a factor n by translation.

## Direct replay

Count compatible words by k distinct undirected addresses required and r out of those whose directions need reversal. Each contributes 2^(9−k) (1−ρ)^r (1+ρ)^(k−r) to the scaled expectation. Contradictory requests to the same address contribute zero. Multiply the histogram by these integer polynomials. Unlike the displayed general coefficient, this does not require a signed graph classification, convention choice for Möbius contraction, or symbolic cancellations.

Compile the following, and feed pairs `n mask`, e.g. `7 0`, `7 4`, `9 0`, `9 1`, `11 0`, `11 1`, `11 5`, `13 0`, `13 1`. The output columns are order, mask, coefficients at degrees 4/6/8, R₄,R₆,Θ.

```cpp
#include <bits/stdc++.h>
using namespace std;
using i64=long long;
int n,co[15][15],id[15][15],sg[15][15];
unsigned long long posi[2],nega[2], hist[10][10];
void go(int dep,int x,int k,int r){
 if(dep==8){
  if(x==0)return;
  int i=id[x][0], b=i>>6; auto mask=1ull<<(i&63);
  bool neg=sg[x][0]<0; if((neg?posi[b]:nega[b])&mask)return;
  if((posi[b]|nega[b])&mask)hist[k][r]++; else hist[k+1][r+neg]++;
  return;
 }
 for(int y=0;y<n;y++)if(y!=x){
  int i=id[x][y],b=i>>6; auto mask=1ull<<(i&63);
  const bool neg=sg[x][y]<0;
  if((neg?posi[b]:nega[b])&mask)continue;
  if((posi[b]|nega[b])&mask){go(dep+1,y,k,r);continue;}
  auto &a=neg?nega[b]:posi[b]; a|=mask;go(dep+1,y,k+1,r+neg);a^=mask;
 }
}
vector<vector<i64>> mul(const vector<vector<i64>>&a,const vector<vector<i64>>&b){
 vector<vector<i64>> c(n,vector<i64>(n));
 for(int i=0;i<n;i++)for(int j=0;j<n;j++)for(int k=0;k<n;k++)c[i][j]+=a[i][k]*b[k][j];
 return c;
}
i64 tr(const vector<vector<i64>>&a){i64 r=0;for(int i=0;i<n;i++)r+=a[i][i];return r;}
int main(){
 for(int mask;cin>>n>>mask;){
  int h=0;memset(hist,0,sizeof hist);memset(posi,0,sizeof posi);memset(nega,0,sizeof nega);
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)id[i][j]=id[j][i]=h++;
  vector<vector<i64>> D(n,vector<i64>(n));
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
   int d=j-i, k=min(d,n-d);int z=1-2*((mask>>(k-1))&1);if(d>n/2)z=-z;
   D[i][j]=sg[i][j]=z; D[j][i]=sg[j][i]=-z;
  }
  go(0,0,0,0);
  vector<i64> c(10);
  for(int k=0;k<=9;k++)for(int r=0;r<=k;r++)if(hist[k][r]){
   vector<i64> a(1,1);
   for(int i=0;i<k;i++){vector<i64>b(a.size()+1);for(int j=0;j<(int)a.size();j++){b[j]+=a[j];b[j+1]+=(i<r?-1:1)*a[j];}a=b;}
   for(int j=0;j<=k;j++)c[j]+=i64(hist[k][r])*n*(1<<(9-k))*a[j];
  }
  auto D2=mul(D,D), D3=mul(D,D2), D4=mul(D2,D2);i64 th=0;
  for(int i=0;i<n;i++)for(int j=0;j<n;j++)th+=D[i][j]*D2[i][j]*D3[i][j];
  cout<<n<<" "<<mask<<" "<<c[4]<<" "<<c[6]<<" "<<c[8]<<" "<<tr(D4)<<" "<<tr(mul(D3,D3))<<" "<<th<<endl;
 }
}

```
