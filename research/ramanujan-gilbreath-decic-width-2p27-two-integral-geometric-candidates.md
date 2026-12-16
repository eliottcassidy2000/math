# Degree-ten four-hole census at width 2^27: two marked survivors

The [2^26 exclusion](https://github.com/eliottcassidy2000/math/blob/617a81f024ad029b531c3b25752c3e26a4df5e51/research/gilbreath-decic-exclusion-through-67108864.md) leaves width 2^27 open. At that next width the same seven-coordinate integer test leaves **31 marked charts**. The [signed sextic](https://github.com/eliottcassidy2000/math/blob/7ae1f928be6fb530649913c69e2c1a3b4ee34a07/research/gilbreath-decic-signed-sextic-uniform-width-fence.md) cuts eight. A distinct-slot quadratic test cuts 21 more. **Only (x,z)=(512,1024), with mask 10 and either starting parity, survives these tests.** No distinct-subset witness or impossibility proof for that last shape is asserted.

## Census and the eight sextic cuts

Here b=2^24 pair slots. The integral chart gives 21 markings of the eleven pairs xz=b/8, and two markings each for (256,3072), (256,5120), (512,1024), (512,3072), (1024,1536). For the first group the nine pairs are (1,2097152), (2,1048576), (4,524288), (8,262144), (16,131072), (32,65536), (64,32768), (128,16384), (256,8192), (512,4096), and (1024,2048), one marking at x=1 and two at each of the other ten.

For the four nonsaturated shapes other than (512,1024), the sextic inequality fails by more than 0.012b, 0.261b, 0.387b, 0.387b respectively. This is uniform in placement.

## Why all saturated charts fail, even with a very short gap

Use the exact [box projection](https://github.com/eliottcassidy2000/math/blob/c34cfb8ef92a9d060856381df8da5824faaf2b07/research/gilbreath-octic-positive-box-geometry.md) and normalize the full bank to [0,1]. The retained lone mask is always 12: two lower labels with minus signs and two higher labels with plus signs. Its geometric-sum measure is nonnegative. The rank read leaves m=z−2 flips, and the box has mass b because xz=b/8. Write c for its center in [0,1], M=max(c,1−c), and u(t)=(t−c)^2. The uniform bank has mean at least M²/4 on u; for c≤1/2 this is the elementary inequality c²−c+1/3≥(1−c)²/4. For the discrete full bank this lower bound still holds: its mean minus the continuous mean is 1/[6(b−1)]. Omitting up to four slots costs at most 4. The box's exact normalized variance is
```
[(x²+z²−2)/48 + 3/128] / (b−1)² < 1/2048 .
```
This follows by adding two independent uniform index variances and the five-weight (1,2,2,2,1) variance. Since lone(u)≥0, the moment identity demands
```
2 sum_flips u ≥ b M²/4 − 4 − b/2048 .
```
For x≥2, the upper bound is 2m M²≤b M²/8, contradictory since M≥1/2. At x=1 that crude estimate is inadequate. However, at most 2((b−1)/64+1) sites on the entire line have distance from c greater than M−1/64. This is less than m/2. Therefore at least half the *distinct* flips have u≤(M−1/64)², giving
```
2 sum_flips u ≤ 2m M² − m(2M/64−1/4096)
               ≤ b M²/4 − 63m/4096 .
```
Now 63m/4096>4+b/2048, again a contradiction. Using both the exact box variance and the once-only slot capacity avoids the loose short-gap error term in the earlier signed fence.

This is the same methodological distinction as the [finite cofactor aperture](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/finite-cofactor-apertures-versus-global-determinant-density.md): local integrality and support feasibility are different gates. It also parallels the [physical dual endpoint bank](https://github.com/eliottcassidy2000/math/blob/70bfdcac6eff440096524c647d9875a3b2d08307/research/gilbreath-dyadic-handoff-physical-dual-endpoint-bank.md), where repeated logical coordinates do not buy arbitrary reuse of one physical site. No result here addresses consecutive primes.

## Reproduce

The C++ scan uses unsigned low words, testing divisibility only by powers of two dividing 2^32. It independently reproduces the four marked charts at width 2^26, gives 31 at width 2^27, and 142 at width 2^28 before geometric exclusions. Build with `g++ -O3 -std=c++17 scan.cpp -o scan` and run `./scan 27`.

```cpp
#include <cstdint>
#include <cstdio>
#include <vector>
#include <cstdlib>
#include <array>
using namespace std;
using U=uint32_t; using I=int64_t;
int main(int argc,char**argv){
 int w=atoi(argv[1]); I b=1ll<<(w-3),T=b/6+8;
 array<vector<U>,7>A,R; U masks[7];
 int shift[]={0,0,1,1,3,3,4,4,7}, weights[]={1,2,2,2,1};
 auto F=[](U n,int d){U q=1;for(int j=0;j<d;++j)q*=n-U(8*j);return q;};
 for(int k=0;k<7;++k){
  int d=k+2,s=3*d+shift[d]+1;masks[k]=(1ull<<s)-1;
  A[k].resize(T);R[k].resize(T);
  for(I i=0;i<T;++i){
   U value=0;for(int h=0;h<=2;++h)for(int j=0;j<=4;++j)value+=(h==1?2:1)*weights[j]*F(4*i+4*h+j,d);
   A[k][i]=value&masks[k];R[k][i]=(8*d*(F(4*i,d-1)+F(4*i+4,d-1)))&masks[k];
  }
 }
 const int m4[]={3,5,6,9,10,12}; const int m2[]={1,2},m0[]={0};
 long long total=0;
 for(I x=1;(8*x-2)*(x+1)<=b;++x)for(I z=x+1;(8*x-2)*z<=b;++z){
  if((x*z)&3)continue;
  for(int e=0;e<2;++e){
   I Z[]={e,e+x,e+z,e+x+z}, E[4], L[4];int ne=0,nl=0;
   for(int j=0;j<4;++j){
    if(!ne||E[ne-1]!=Z[j]/2)E[ne++]=Z[j]/2;
    I l=Z[j]^1;bool alone=true; for(int h=0;h<4;++h)if(l==Z[h])alone=false;
    if(alone)L[nl++]=l;
   }
   const int *list=nl==4?m4:nl==2?m2:m0;int count=nl==4?6:nl==2?2:1;
   for(int g=0;g<count;++g){
    int mark=list[g];I twice=b-ne-8*x*z;
    for(int j=0;j<nl;++j)twice+=((mark>>j)&1)?L[j]:-L[j];
    if(twice<0||twice>2*(b-ne))continue;
    bool ok=true;
    for(int k=0;k<7;++k){
     U v=-A[k][Z[0]]+A[k][Z[1]]+A[k][Z[2]]-A[k][Z[3]];
     for(int j=0;j<ne;++j)v+=R[k][E[j]*2]-R[k][E[j]*2+1];
     for(int j=0;j<nl;++j)v+=((mark>>j)&1)?R[k][L[j]]:-R[k][L[j]];
     if(v&masks[k]){ok=false;break;}
    }
    if(ok){printf("%lld %lld %d %d\n",(long long)x,(long long)z,e,mark);++total;}
   }
  }
 }
 printf("width %d: %lld\n",w,total);
}
```
