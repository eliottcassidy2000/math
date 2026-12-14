# All 768 maximum punctures at the mixed Fermat quotient ceiling

Take the [mixed endpoint](https://github.com/eliottcassidy2000/math/blob/5e8a5952f4f53e0a2a94cacc4b368a20da69acf2/research/fermat_phase_physical_ceiling_critical_cycle_packing_erdos_20261214.md): recover the quotient at 68,400 wrong replies, with distinct slots and twelve mandatory large reads. A maximum-size large-bank deletion is slot 0 plus a pair of nonconstant cuts disjoint on lag 28. The exhaustive census below classifies **all 768** such unordered pairs, as twelve orbits under simultaneous raw multiplication by 4. No rotation in any of the twelve orbits hits a mandatory slot.

Crucially, every one of those pairs intersects on **each parity component of lag 14**. Thus every maximum large-slot deletion forces **81 small separations in both opposite-residue rectangles**; the lower bound of **162 small slots** was not peculiar to the original pair `257,95373`. The [210-slot certificate](https://github.com/eliottcassidy2000/math/blob/dedb9614c1d124d0d17297ce5b72cb76143ddf69/research/fermat_mixed_quotient_210_small_slots_exchange_erdos_20261214.md) shows that the optimum, even allowing any maximum large-bank puncture, lies in **162–210**.

There is one exceptional orbit for the adjacent rectangles. Representative `873,95041` requires 44,45,44,45 on adjacent CRT residues cyclically, instead of 45 throughout, up to simultaneous rotation of residues. The 210-slot construction has at least 73 on adjacent rectangles and works for all twelve types. Below that upper bound it is not known whether the exceptional type actually improves the optimum.

## Transfer of the new 169–209 bracket

The [169 lower certificate and 209-slot witness](https://github.com/eliottcassidy2000/math/blob/1de0f0167127095efe954efbe51abddb7e251c1f/research/fermat_mixed_ceiling_small_bank_169_to_209_20261214.md) were stated for the chosen deletion pair 257,95373, but both transfer to **every** maximum-size large puncture. The lower certificate assigns weights only to opposite-residue pairs, which have the same required 81 throughout the census. The upper witness satisfies 45 on every adjacent rectangle and 81 on every opposite one, hence satisfies also the exceptional alternating adjacent profile. Thus the universal bracket is **169–209**; the 162–210 provenance below is retained as the earlier bound.

## Why the cross-lag obstruction matters

For raw slot k write (M_h(k)) for the starting phases j whose replies differ between j and j+h. Along the lag-14 cycles, the lag-28 mask is the XOR of two consecutive lag-14 cuts. If two slots are disjoint at lag 14, color each lag-14 edge blank, A or B. They are disjoint at lag 28 as well exactly when A and B are never adjacent in those cyclic words. The census gives a stronger failure: a lag-28-disjoint pair necessarily shares a lag-14 edge in each of the two parity cycles.

The large distances at lags 14 and 9 are respectively 136722 and 136758. For each opposite-residue rectangle, lag 14 has a pair spending both deleted slots, so the deficit to 136801 is 81. For neighboring residues lag 9 is the unique minimizing lag up to reversal, and the census says where one or two deletions are spent there. All other lags of the corresponding CRT types have larger full distance by more than two. The rectangles are exact because either bank's local minimizing pair can be combined independently with a compatible minimizing pair in the other bank.

With one nonconstant omission, every nonzero slot cuts both parity components at lag 14, so the opposite deficit is 80. With no nonconstant omission it is 79. The [small cut capacity computation](https://github.com/eliottcassidy2000/math/blob/40612e3fb7461e18737447a2c1740c432e003cee/research/fermat_mixed_ceiling_small_rail_158_213_20261214.md) has 2,084,381 retained opposite-rectangle cuts and at most 99,548 per new slot. Summing the opposite demands gives small-slot lower bounds 158, 160 and 162 for zero, one and two nonconstant omissions respectively.

## Global budget across zero, one, or two nonconstant omissions

The same two weighted ledgers proving 169 at demand 81 can be reused unchanged at demands 79 and 80. In the published small-bank replay, parameterize `certify(W, limited, total, target)`, replace `81*105` by `target*105`, and replace `M=147` by `M=total-21`. Do not change either weight vector or the split at six versus seven additions from the orbit of raw slot 2. The exact residual demand after paying the maximal allowed charge is:

| Opposite demand | Ruled-out total small slots | Deficit, ≤6 orbit additions | Deficit, ≥7 orbit additions |
|---:|---:|---:|---:|
| 79 | 163 | 89426766 | 91577015 |
| 80 | 165 | 97431082 | 98874969 |
| 81 | 168 | 435376 | 1172940 |

The number of nonconstant large deletions can only be 0, 1, or 2. Treat slot 0 as removed, since it is constant. Adding the retained large bank sizes 274176, 274175 and 274174 to the respective small-prime lower bounds 164, 166 and 169 gives branch totals **274340**, **274341** and **274343**. Thus the global minimum is at least **274340**, regardless of how many large slots are kept. The 209 small-slot witness with two nonconstant large omissions gives **274383** total, equal to the [independent 207-slot small bank with no nonconstant large omissions](https://github.com/eliottcassidy2000/abstract-structures/blob/1f8fd83fe0e94c31ee4ec6b45c67f6584ee52032/abstract-concepts/fermat-phase-quotient/mixed-ceiling-global-budget-and-omission-types.md). The global fixed-bank bracket is **274340–274383**.

## Exact replay

Enumerate the first raw cut up to rotation, then test each nonzero second slot for disjointness on lag 28. Normalize unordered pairs by rotating both cut slots. The bit board at local phase j tests whether ((2+2^{19}4^j k)^2-2) is a square mod 274177, including zero. The claim concerns the exact finite bank, not a primality conjecture.

```cpp
#include <cstdio>
#include <cstdint>
#include <vector>
#include <array>
#include <set>
#include <algorithm>
using namespace std;
const int p=274177;
int main(){
 vector<int> sq(p), seen(p);for(int64_t i=0;i<p;i++)sq[i*i%p]=1;
 vector<uint64_t> A(p),B(p),C(p);
 for(int k=0;k<p;k++){
   uint64_t u=0,v=0;int64_t c=524288%p;
   for(int j=0;j<64;j++,c=4*c%p){int64_t x=(c*k+2)%p;u|=uint64_t(sq[(x*x+p-2)%p])<<j;}
   A[k]=u^(u>>14|u<<50);B[k]=u^(u>>28|u<<36);C[k]=u^(u>>9|u<<55);
 }
 int exam=0, alt=0;
 set<pair<int,int>> reps, fine;
 set<int> old={230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026};
 for(int k=1;k<p;k++)if(!(A[k]&0x5555555555555555ull)||!(A[k]&0xaaaaaaaaaaaaaaaaull))return 1;
 for(int k=1;k<p;k++)if(!seen[k]){
    int x=k;do{seen[x]=1;x=x*4%p;}while(x!=k);
    for(int l=1;l<p;l++)if(!(B[k]&B[l])){
      exam++; int a=k,b=l;
 pair<int,int> canon={p,p};
 for(int j=0;j<64;j++,a=a*4%p,b=b*4%p){
   canon=min(canon,make_pair(min(a,b),max(a,b)));
   if(!old.count(a)&&!old.count(b))fine.insert(make_pair(min(a,b),max(a,b)));
 }
 reps.insert(canon);
 auto u=A[k]&A[l],v=C[k]&C[l],w=C[k]|C[l];
       if(!(u&0x5555555555555555ull)||!(u&0xaaaaaaaaaaaaaaaaull)) return 2;
       int mask=0;
       for(int r=0;r<4;r++){
         uint64_t q=0x1111111111111111ull<<r;
         if(!(w&q))return 3;
         if(v&q)mask|=1<<r;
       }
       if(mask!=15){if(mask!=5&&mask!=10)return 4;alt++;}

    }
 }
 if(exam!=24||reps.size()!=12||fine.size()!=768||alt!=2)return 5;
 printf("ordered normalized %d; unordered orbits %zu; allowed pairs %zu; alternating ordered %d\n",exam,reps.size(),fine.size(),alt); for (auto [a,b]:reps)printf("%d %d\n",a,b);
}
```
