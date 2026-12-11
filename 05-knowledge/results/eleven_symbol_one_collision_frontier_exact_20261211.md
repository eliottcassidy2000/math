# Eleven symbols: the affine edit wins among all one-collision slices

Continue [the general affine-edit path spectrum](prime_frontier_affine_single_defect_path_spectrum_20261211.md). At radius one over \(\mathbb F_{11}\), among all maps with image size exactly ten, the sharp frontier rate is
\[
 \frac{9+2\cos(\pi/11)}{11}.
\]
All maximizing maps are single edits of slope \(+1\) or \(-1\) affine permutations; there are exactly **2420** labeled maps. This tests the full one-collision family, not just mapped affine permutations. Maps with image size nine or less, and mixtures of different bad slices at higher radius, are not included.

## Quotient the one-collision problem without changing the spectrum

Such a map has one repeated output, exactly two preimages for it, and one absent output. Translate that repeated value to zero. Put its two preimages at 0 and 1 using an affine change of input and the *same* scaling on output differences, so the folded increment matrix is conjugated by a permutation. Interchanging the preimages permits simultaneous negation of their original increment and the absent output. Thus the absent value can be chosen in \(1,\ldots,5\). Every normalized case is obtained by permuting the other nine allowed values on the remaining nine positions. This gives exactly \(5\cdot9!=1,814,400\) finite cases.

For each normalized map form the \(5\times5\) integer matrix of increments folded up to sign. The search uses threshold \(1091/100\) **before dividing by 11**. There are two exact certificates below this threshold:

* For 1,813,880 maps, one of the first ten row-sum vectors \(A^j\mathbf1\) has all entries \(<(1091/100)^j\), which bounds the spectral radius by a power of the maximal row-sum norm.
* For 518 further maps, every principal minor of \(1091 I-100A\) is positive. This matrix has nonpositive off-diagonal entries. Inductively eliminating a positive pivot preserves this property and gives positive principal minors in the Schur complement, hence a nonnegative inverse. Applying the inverse to \(\mathbf1\) gives a positive Perron comparison vector, so again the radius is below the threshold.

The remaining maps are exactly \((0,0,2,3,\ldots,10)\) and \((0,0,10,9,\ldots,2)\), the two affine-slope types. Their shared matrix is the killed/reflected path with diagonal \((9,9,9,9,10)\) and adjacent entries 1. Its Perron value \(9+2\cos(\pi/11)\) exceeds \(1091/100\) and is exact by the path recurrence. Undoing the normalization gives the claimed two slopes, eleven intercepts, eleven edit positions and ten nonzero displacements; the affine source is unique. All rejection computations below are integer operations with no floating-point eigenvalue comparisons.

```cpp
#include <cstdio>
#include <cstdint>
#include <array>
#include <vector>
#include <algorithm>
using I=__int128_t;
constexpr int p=11,h=(p-1)/2;
constexpr int num=1091,den=100;
I det(I a[h][h],int k) {
 I prev=1,s=1;
 for(int j=0;j+1<k;j++){
  if(!a[j][j]){int t=j+1;while(t<k&&!a[t][j])t++;if(t==k)return 0;for(int l=j;l<k;l++)std::swap(a[j][l],a[t][l]);s=-s;}
  I piv=a[j][j];
  for(int i=j+1;i<k;i++)for(int l=j+1;l<k;l++)a[i][l]=(a[i][l]*piv-a[i][j]*a[j][l])/prev;
  prev=piv;
 }
 return s*a[k-1][k-1];
}
int main(){
 uint64_t tested=0,fast=0,minor=0,surv=0;
 for(int miss=1;miss<=h;miss++){
  std::array<int,p> g{};int a=2;for(int x=1;x<p;x++)if(x!=miss)g[a++]=x;
  do{
   tested++;int A[h][h]{};
   for(int j=1;j<=h;j++)for(int i=0;i<p;i++){
    int y=(g[(i+j)%p]-g[i]+p)%p;
    if(y)++A[j-1][std::min(y,p-y)-1];
   }
   uint64_t v[h],w[h];for(auto &x:v)x=1;
   I n=1,d=1;bool done=false;
   for(int t=1;t<=10;t++){
    for(int i=0;i<h;i++){w[i]=0;for(int j=0;j<h;j++)w[i]+=A[i][j]*v[j];}
    n*=num;d*=den;uint64_t hi=0;
    for(int i=0;i<h;i++){v[i]=w[i];if(hi<v[i])hi=v[i];}
    if(d*hi<n){fast++;done=true;break;}
   }
   if(done)continue;
   bool all=true;
   for(int S=1;S<(1<<h)&&all;S++){
    int c[h],k=0;for(int i=0;i<h;i++)if(S>>i&1)c[k++]=i;
    I B[h][h]{};for(int i=0;i<k;i++)for(int j=0;j<k;j++)B[i][j]=(i==j?num:0)-den*A[c[i]][c[j]];
    if(det(B,k)<=0)all=false;
   }
   if(all){minor++;continue;}
   surv++;printf("survivor: ");for(auto x:g)printf("%d ",x);printf("\n");
   for(auto &row:A){for(auto x:row)printf("%d ",x);printf("\n");}
  }while(std::next_permutation(g.begin()+2,g.end()));
 }
 printf("tested=%llu fast=%llu minor=%llu survivors=%llu\n",(unsigned long long)tested,(unsigned long long)fast,(unsigned long long)minor,(unsigned long long)surv);
}
```
