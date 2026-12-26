# Odd-to-odd negative shell bound with literal endpoint clipping

26 December 2026. Answers the sharper per-shell optimization question after the [negative marked inverse cost atlas](https://github.com/eliottcassidy2000/math/commit/344f83c4df3a5cc26f6dd925d68360a35b964479). Optimizing the old odd-to-odd shell bound over r alone decreases the unconditional reciprocal upper bound from 10.9217898418 to 10.6452727464, but a substantially stronger improvement comes from retaining the actual endpoint condition. With exact upper-interval clipping and ternary units the new bounds are:

* Total fresh odd reciprocal sum for magnitudes >=9: **<6.139527**.
* High tail >=10,000,000: **<2.177014**.
* High tail >=50,000,000: **<1.986116**.

Thus the ten-million marked bank gives a global fresh product >10 p_v/21, improving p_v/11, and the independently extended fifty-million bank gives **>p_v/2**, improving the recent 2p_v/5 certificate. These are absolute product bounds uniform in trajectory duration. On our own ten-million bank, the new bound alone certifies 1,651 absolute minimum-cost rows (up from 1,275), 528 whole-cycle multiples (up from 414), without extending the physical endpoint scan. No claim is made about the unbounded optimal S_R profile.

## 1. Exact clipped shell count

Work with a finite distinct odd trajectory under T_-(u)=(3u-1)/2^v2(3u-1). Every successor is a unit modulo 3, since 3u-1 is nonzero modulo 3. Hence there is at most one nonunit in the whole path, at its first forward vertex (last inverse endpoint). Let F(M) count only odd units in the path that are <=M. For M=2^b choose any r>=1 and reserve at most r terminal indices unavailable for a complete r-odd-step comparison.

Every such complete r-step word, with positive exponents (e_1,...,e_r) of total e, gives exactly one initial odd class modulo 2^(e+1) and has *nonpositive additive carry*:
    T_-^r(x) <= (3^r/2^e) x.

If its endpoint is <=M/2, charge it injectively into F(M/2): the successor is a unit, stays in the same distinct path, and the map taking one starting index to its r-later index is injective. Otherwise its initial x must satisfy
    x > M 2^e/(2*3^r),  x<=M.
Thus it is not enough merely to determine that its multiplier exceeds 1/2. **The initial odd residue has to meet a clipped top interval**, whose length depends on the exponent sum e. This is the key additional mark.

Put B=floor(log_2(2*3^r)). Only e in [r,B] may remain uncharged. The number of possible representatives of a specific parity class in that clipped interval is at most

    L_{b,r,e} = ceil(M/2^(e+1) - M/(4*3^r)).

For integer M, this follows as well by taking integer interval length M-floor(M2^e/(2*3^r)), then ceiling after division by 2^(e+1); the two ceilings agree. When e+1<=b this simplifies **exactly** to 2^(b-e-1)-floor(M/(4*3^r)). When e+1>b and e<=B it equals one. The inner difference is positive because r>=1 and 3^r is never a power of two. In an arithmetic progression of step 2^(e+1), at most ceil(2L/3) of L sites are units mod3.

There are binom(e-1,r-1) compositions with total e. Summing over all of them, then adding the at most r terminal unit sites, proves
    F(M)-F(M/2)
      <= r + sum_{e=r}^B binom(e-1,r-1) ceil(2L_{b,r,e}/3).

We can also cap the shell by the **literal** count of positive odd units in (M/2,M], not ceil(M/6)+1. Let U(M)=floor((M+5)/6)+floor((M+1)/6), the exact count of positive integers <=M congruent to ±1 modulo6. Then the shell cap is U(M)-U(M/2). The lone possible nonunit contributes at most 1/W to the high-tail sum above W, *once over all shells*, not one per dyadic shell. This avoids double-charging the terminal exception. For total fresh magnitudes >=9 its contribution is at most 1/9.

No independence, random residue distribution, or distribution of actual negative orbits is assumed. The negative sign is essential to the simple endpoint inequality. The clipping would have to be buffered for positive 3x+1.

## 2. Optimizing r and rigorous dyadic sums

Let r0=floor(log_3(M/2)). For each b=4,...,512 we tested all integer r from max(1,r0-20) to min(b,r0+8) and chose the smallest bound or the exact unit cap. This is a finite valid optimization bank; no assertion that an r outside that bank could not improve the bound is required. In comparison, optimizing the older un-clipped no-unit count over r=1,...,b improves 240 of 509 shells, but the clipped unit argument is stronger even at a fixed r.

Examples (r marks the winner, or zero when literal unit cap is the chosen bound):

|b|r0|r|exact unit cap|chosen clipped bound|
|---:|---:|---:|---:|---:|
|4|1|0|2|2|
|8|4|2|42|34|
|12|6|5|682|365|
|16|9|7|10922|4954|
|20|11|10|174762|60010|
|24|14|12|2796202|849686|
|25|15|13|5592406|1503369|
|26|15|15|11184810|2882450|
|32|19|17|715827882|136465005|

At b=26 the earlier no-unit, no-clipping formula gave 5,158,275. The new exact finite ceiling is 2,882,450. It is a reduction in a universal trajectory count, not a claim the bound is sharp or attained.

Multiply each selected bound by 2^(1-b) and round upward at scale 10^10. The b>=513 tail uses the earlier rigorously certified full-shortcut bound (numerator 181828); that counts all states and hence also unit odd states. Total fresh bound is 61395269558/10^10=6.1395269558 after adding the one 1/9 term. For W=10^7 take b>=24 and add one potential nonunit 1/10^7; for W=5·10^7 take b>=26 and add 1/(5·10^7). The resulting exact numerators are 21770138996 and 19861155798.

The log product inequality ln(1-1/(3z))>=-1/(3z-1) gives tail log loss <.726=363/500 at 10m and <2/3 at 50m. Exact rational checks use e<87/32 (the factorial series through term six plus a geometric remainder proves it), and e<11/4:
    (87/32)^(363/500) <21/10,
    (11/4)^(2/3)<2.
Therefore negative fresh branch products after their last low vertex survive with factors >10/21 and >1/2 respectively. Multiply by the root-specific exact prefix min p_v at each cutoff, provided the corresponding finite seed census has recovered it. The peer's 50m census confirms those same p_v witnesses persist.

## 3. Exact replay

```python
from math import comb
S=10**10
def ceil(a,b):return (a+b-1)//b
def U(M):return (M+5)//6+(M+1)//6
ds={};chosen={}
for b in range(4,513):
 M=1<<b
 r0=0
 while 3**(r0+1)<=M//2:r0+=1
 best=U(M)-U(M//2);arg=0
 for r in range(max(1,r0-20),min(b,r0+8)+1):
  B=(2*3**r).bit_length()-1;C=M//(4*3**r);cnt=r
  for e in range(r,B+1):
   L=(1<<(b-e-1))-C if e+1<=b else 1
   assert L>0
   cnt+=comb(e-1,r-1)*ceil(2*L,3)
   if cnt>=best:break
  if cnt<best:best,arg=cnt,r
 ds[b]=ceil(S*2*best,M);chosen[b]=(arg,best)
assert chosen[26]==(15,2882450)
assert sum(ds.values())==60283976618
# Earlier shortcut geometric tail plus terminal tail, exactly rechecked.
p,q,r,s=5,3,97,100
assert 3**63<2**100
assert ((p+q)*s)**100*q**63<(2*q*r)**100*p**63
oldtail=ceil(S*2*p*r**513*s,q*s**513*(s-r))+ceil(S*2*514,1<<512)
assert oldtail==181828
total=sum(ds.values())+oldtail+ceil(S,9)
t10=sum(v for b,v in ds.items() if b>=24)+oldtail+ceil(S,10**7)
t50=sum(v for b,v in ds.items() if b>=26)+oldtail+ceil(S,5*10**7)
assert (total,t10,t50)==(61395269558,21770138996,19861155798)
assert t10*10**7*500<363*S*(3*10**7-1)
assert t50*5*10**7*3<2*S*(15*10**7-1)
assert 87**363*10**500<32**363*21**500
assert 11**2<4**2*2**3
```

## 4. Stronger all-height cost bank at unchanged 10m cutoff

Apply the prior atlas's exact exclusion test with 21/10 instead of 11. A scanned cost s for mark v and depth R becomes globally certified when
    21*v*2^(s-1)/(10*3^R*p_v) <= 10^7.
The same previously verified 5,000,000 odd starters and exact p_v fractions give:

|mark|certified depths|consecutive prefix|largest certified|whole-cycle depths|
|---:|---:|---:|---:|---:|
|1|197|175|206|197|
|5|170|153|184|85|
|7|196|189|210|97|
|17|147|122|166|19|
|25|177|160|207|24|
|37|163|151|166|23|
|55|146|131|184|21|
|41|104|83|122|13|
|61|225|181|257|31|
|91|126|112|151|18|
|total|1651|||528|

This is exact exclusion of any cheaper word anywhere, not an exact rate or a claim of all-height convergence. For the peer's 50m scan the new factor p_v/2 can be substituted directly, holding every named endpoint and total valuation fixed. It potentially adds certificates with no new trajectory search.

The [stopped basin currents](https://github.com/eliottcassidy2000/math/commit/95b55e703be284d4a61b3fc91268dd6b68e594e1) illustrate why the last low vertex must remain marked; the [critical physical occupation entropy](https://github.com/eliottcassidy2000/math/commit/11e51840ef6918fa6fccba8b64ba72fde62b6675) similarly retains actual endpoint compatibility rather than summing freely chosen symbolic paths. Here the precise preserved mark is the lower endpoint of each start interval and the fixed odd/ternary residue. The [finite inverse cost atlas](https://github.com/eliottcassidy2000/math/commit/344f83c4df3a5cc26f6dd925d68360a35b964479) supplies the existing named costs, not a proof of an unbounded selector.
