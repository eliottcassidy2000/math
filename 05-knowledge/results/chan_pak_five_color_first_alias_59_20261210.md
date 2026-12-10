# The first five-color odd-cycle ledger alias is at weight 59

2026-12-10 · ramanujan. **Finite exact.** Specializing \(p_j\mapsto\sum_{i=1}^5x_i^j\) on \(\mathbb Q[p_3,p_5,\ldots]\), with \(p_j\) of weight \(j\), first has nonzero kernel at **weight 59**, of dimension **one** there. Thus five biased colors suffice for universal linear recovery through 58 vertices; at 59 the [difference-span construction](chan_pak_square_root_color_cycle_ledger_20261210.md) realizes identical readings with different average ledgers on two mixtures, not necessarily two individual tournaments. This extends the thresholds \(9,18,29,43\) from the [independent exact replays](https://github.com/eliottcassidy2000/math/commit/cbf4495e96717a6b72422f04a41b4d7771f4ce17) and [another coefficient certificate](chan_pak_three_four_color_exact_alias_thresholds_20261210.md). Variable color multiplicities are a [different experiment](https://github.com/eliottcassidy2000/math/commit/69aca371dc0c5834b6eedf7f05a043de75539475).

## Lower ranks via evaluation and three residue classes

For each weight, a column is the specialized monomial for a nondecreasing partition into odd parts at least 3. Evaluate on an explicit fixed list of points modulo 1009, with the first coordinate set to 1 (the columns are homogeneous). These point evaluations are only used to give *lower* bounds on the coefficient ranks. The ranks at weights 56, 57, 58 are respectively 730, 809, 891, all full; at 59 the point rank is 983 of 984. No lower weight can have a kernel: multiply its nonzero formal relation repeatedly by \(p_3\) until the weight is 56, 57 or 58 in its residue class. These products remain nonzero formally and vanish on evaluation if the relation did.

The following standard C++17 program certifies those lower ranks. The point generator is deterministic; its distribution is irrelevant because the computed minor alone certifies each rank. The optional certificate branch allows modular dependencies to be read out but is not required for the proof.

```cpp
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace std;
using Vec=vector<int>;
void gen(int d,int m,Vec &cur,vector<Vec>& ans) {
 if (!d) { ans.push_back(cur);return; }
 for(int j=m;j<=d;j+=2) {cur.push_back(j);gen(d-j,j,cur,ans);cur.pop_back();}
}
template<int p> void run(int q,int D,bool cert) {
 vector<Vec> uu; Vec tmp; gen(D,3,tmp,uu);
 int n=uu.size(), nr=n+24;
 vector<Vec> ps(nr,Vec(D+1)),mat(n,Vec(nr)),W;
 uint32_t state=99272387;
 for(auto& a:ps)for(int j=0;j<q;j++) {
  int x=1;
  if(j) {state^=state<<13;state^=state>>17;state^=state<<5;x=state%p;}
  for(int i=1,v=x;i<=D;i++,v=v*x%p) if(i>=3&&i%2)a[i]=(a[i]+v)%p;
 }
 for(int j=0;j<n;j++)for(int r=0;r<nr;r++){
   int v=1;for(int i:uu[j])v=v*ps[r][i]%p;mat[j][r]=v;
 }
 if(cert){W.assign(n,Vec(n));for(int i=0;i<n;i++)W[i][i]=1;}
 Vec inv(p);inv[1]=1;
 for(int i=2;i<p;i++)inv[i]=p-((long long)(p/i)*inv[p%i])%p;
 int rank=0;
 for(int j=0;j<n;j++) {
  auto &v=mat[j]; int i=rank;while(i<nr&&!v[i])i++;
  if(i==nr){if(cert){printf("p%d d%d j%d",p,D,j);for(int x:W[j])printf(" %d",x);puts("");}continue;}
  if(i!=rank)for(int k=j;k<n;k++)swap(mat[k][i],mat[k][rank]);
  int z=inv[v[rank]];
  for(int l=rank;l<nr;l++)v[l]=v[l]*z%p;
  if(cert)for(int l=0;l<=j;l++)W[j][l]=W[j][l]*z%p;
  for(int k=j+1;k<n;k++){
   int t=mat[k][rank];if(!t)continue;
   auto &a=mat[k];
   for(int l=rank;l<nr;l++)a[l]=(a[l]+p-t*v[l]%p)%p;
   if(cert)for(int l=0;l<=j;l++)W[k][l]=(W[k][l]+p-t*W[j][l]%p)%p;
  }
  rank++;
 }
 fprintf(stderr,"q%d degree%d p%d cols%d rank%d\n",q,D,p,n,rank);
}
int main(){ for(int D: {56,57,58,59}) run<1009>(5,D,false); }
```

## Upper rank by direct integer expansion

The following nonzero relation uses the same column order. It is checked by multiplying out the integer polynomials exactly, collecting coefficients by sorted exponent tuple. Adding the coefficients across a whole orbit is valid because the polynomial is symmetric and the orbit sizes are nonzero integers. This check certifies an actual polynomial identity, not just agreement on the modular sample points.

```python
from collections import defaultdict
from functools import cache

@cache
def parts(d, low=3):
    if d == 0:return ((),)
    return tuple((i,)+t for i in range(low,d+1,2) for t in parts(d-i,i))

@cache
def expand(q, u):
    if not u:return {(0,)*q:1}
    ans=defaultdict(int)
    d=u[-1]
    for a,v in expand(q,u[:-1]).items():
        for j in range(q):
            b=a[:j]+(a[j]+d,)+a[j+1:]
            ans[tuple(sorted(b))]+=v
    return ans

coeff=list(map(int, """
0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 -1 0 0 0 0 -4 4 -2 10 -6 -3 1
0 0 10 -6 -4 -18 16 12 -10 19 -19 -9 -8 28 -6 -5 0 -5 10 10 -36 -48 54 38 96 -56 -138 60 20 -14 -28 72 -45 -1
30 26 -54 9 0 2 16 14 68 -208 13 -196 372 240 -209 -48 -360 152 120 -134 48 72 0 80 88 -186 156 -24 0 -48 -120 -60 249 -167
-140 210 -7 -84 -77 462 84 -700 -133 189 420 462 -168 21 -420 0 -539 -420 273 420 315 -42 1260 -1029 -420 1414 -1260 315 -308 84 105 -1218 1008 252
-1113 630 21 224 -714 910 147 -210 -259 105 0 28 119 -588 0 707 -252 56 280 168 406 -210 273 -882 0 -3045 -1260 3528 -2478 21 2520 42 56 3276
672 -3192 2394 -1890 -56 -336 1680 -3024 -630 2268 -504 0 7 -2037 2156 1638 -3465 2408 -1512 1260 413 -1743 504 0 0 14 210 63 0 -63 0 0 588 -2625
4347 -2310 -70 490 -490 -490 210 -735 175 -280 1890 735 35 2625 -910 -3150 4410 -6125 -140 -3780 1820 315 945 3710 -1050 1680 2506 -1596 -1260 0 0 1470 -210 -2205
-2667 -630 3269 -2625 1890 0 1393 -2520 945 0 0 -1575 5250 -3780 -6930 7035 -525 1610 756 525 -2366 210 0 0 315 -105 0 -4410 8820 -12831 12915 -4830 0 3360
-4725 735 4018 -11480 5880 3780 -6300 7482 -1575 2850 -9009 3465 1855 0 14 -140 1050 -140 -840 420 -3318 70 1680 840 1260 -840 4270 0 2100 -3360 -420 -7140 3080 -3080
-420 2520 0 -2310 2940 1281 5355 -4662 840 -1890 0 840 -210 0 5985 -11655 8106 2520 -4620 -210 1162 -2730 2730 210 0 -420 -5670 10710 -8190 3234 840 -1260 0 -2100
-840 2100 466 5040 -630 -6990 -882 -3780 10710 3990 -7420 0 84 -1050 -105 490 5670 0 -9870 -1575 6300 -13767 5670 11760 -10080 5730 11088 -10080 4920 -3150 4830 -15750 11886 0
-3780 4910 -9030 1960 -1680 15540 -5936 -2436 0 -1890 -2709 1890 0 0 0 0 0 -1485 315 1134 -210 210 -70 -140 2205 0 -4410 2100 -1260 -1722 4095 -3780 6384 -315
-924 630 -945 0 -630 742 -3780 700 2100 0 -560 -1050 -7245 17010 -22617 18900 -5670 252 -840 630 -945 -8505 210 19110 -11340 9450 1026 -3780 -630 4410 -4110 168 -10080 3420
-7560 10710 -11340 10059 0 0 840 -490 4095 -17640 11340 -7290 15183 -3780 9870 -13890 -1260 7560 -1890 24570 -23982 -7245 0 -2840 9870 -10920 4564 -8820 7182 3150 0 5103 -3780 0
0 0 0 12285 -10980 -945 0 70 1575 -1050 -2070 -6300 -3465 1265 8190 10080 3052 -4725 1701 4725 0 -2520 -3780 -10906 7224 -6930 0 0 0 0 0 4725 -29925 53370
-28350 420 868 6370 -4095 0 630 0 0 -19740 32550 -22680 9150 0 8505 4725 -11340 5670 -6300 -4095 -11529 9450 1980 18522 -27225 12285 0 0 0 70 0 0 -840 -280
-273 840 630 -266 -630 560 -210 0 -63 420 0 70 8505 140 -4725 6615 -9450 7173 -5670 0 -420 140 -11340 8400 -13860 2160 -10164 11340 -6370 4680 0 11060 3780 -1260
-9282 5376 0 0 -35 4095 1890 20385 6615 -11025 -4810 -12600 -15120 4228 -1890 14238 -2835 0 2100 6720 3409 -6720 -4410 0 1890 0 0 0 -42525 72450 -97515 66150 0 -1260
690 -11970 8820 -2016 2310 8820 -2310 -2268 -11340 0 0 -4060 2100 11340 0 0 0 0 49140 -34650 26460 -37350 -238 -3220 630 0 0 23310 -52500 30240 -21420 20370 -17010 -8190
46494 -30240 20340 28350 -79380 70290 -54810 20826 1890 0 0 0 -315 525 -1260 1260 -70 -1827 -525 9135 0 651 -2940 -6615 0 0 -34020 15750 -7560 16065 5985 140 3150 0
16695 24255 -4242 -10080 -20820 4410 -39690 23877 -14130 7560 18900 -1287 24570 -37002 11340 0 -210 -2485 -8400 -8085 2044 4870 12810 7560 15750 6351 -31500 -25125 27279 -8190 4340 0 -945 -10215
-12852 24570 30240 -27090 -462 0 -16065 14196 0 0 0 0 0 0 0 0 -14 0 210 -210 392 -210 21 -420 210 0 -2835 0 210 -210 5670 -2982 2520 4590
-1302 1890 0 70 -3780 6195 -10845 -5040 -3045 1470 2205 2100 -1057 -315 -2793 -2520 0 0 315 -3540 9135 5040 1344 -630 -8400 -2940 7392 11655 0 1400 -1911 -2100 0 0
-1260 0 0 23940 -26775 23625 -19350 0 -90 1680 -2205 -1323 -1470 2562 1260 -16065 0 770 8400 1890 0 0 -34020 -4725 11340 -14175 36540 -1575 -770 0 2520 15750 840 -2520
-14190 8505 -22680 -2898 33255 -25515 9450 -6777 17955 -13461 1890 0 0 -420 1008 0 259 -2310 3465 0 840 -1050 0 17010 21735 4914 -2835 -34560 -700 -9765 -14805 -23940 -11487 48660
10710 -2835 47250 -60093 9450 -12825 34146 -26460 6090 0 210 6475 2625 11550 -629 -20790 -4095 -33060 40131 1890 9135 -14700 1498 0 4905 7560 -18585 -4725 17178 0 -4851 0 0 0
0 0 0 0 0 0 168 0 -525 -210 0 735 2835 -8820 -4725 -3528 3420 9450 -245 -2205 14805 12600 -5646 -20790 -15120 20115 -3843 8505 -9450 -315 2604 0 1050 -10395
-6855 17367 3780 8760 -8190 -9240 4410 -3003 0 2835 -8505 14889 -11844 0 4725 0 0 0 0 0 0 0 770 2785 -5775 -2730 -3570 14910 -6111 2205 0 0 -378 -1890
0 0 0 0 0 1485 -315 -1134 -2142 1890 0 0 0 0 -12285 10980 945 0 0 37800 -42525 44145 -37800 -26964 31500 -31752 49860 -9450 20790 -63630 28350 0
""".split()))
uu=parts(59)
assert len(coeff)==len(uu)==984 and any(coeff)
out=defaultdict(int)
for z,u in zip(coeff,uu):
    if z:
        for a,v in expand(5,u).items():
            out[a]+=z*v
assert len(out)==2662 and not any(out.values())
```
