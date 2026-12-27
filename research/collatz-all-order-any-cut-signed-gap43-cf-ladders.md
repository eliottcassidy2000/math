# Arbitrary signed one-cut repair separation 43: all-order actual descent

2026-12-27. The [gap-100 signed theorem](https://github.com/eliottcassidy2000/math/commit/28d8adc9e89b0ba0f600ab6def8fa5e7133375f2) improves to **gap 43**. The change is not a new restriction on the phases or directions: every one-cut baseline and arbitrary legal signed repair set is allowed. This uses the exact growth root of the signed hard-core recurrence and independent continued-fraction ladders in crossing length and seed height. The latter complements the [latest-only backward gap theorem](https://github.com/eliottcassidy2000/each-problem/commit/9e5b1e69b78df2caa9247e1e28e67fc81980c765) and the phase-selected repair approach. This is a restricted-language theorem, not unrestricted Collatz.

## 1. Statement and inherited exact identities
Let beta=log_2(3), k=ceil(beta*r), b_j=max(j,floor(beta*j-a)), 0<=a<=1 and 0<=j<r. Move any subset of b_j by one unit in either direction, with repaired indices separated by at least 43. Require final positions i_j to be strictly increasing and j<=i_j<=floor(beta*j). For the shortcut Collatz map, every positive realization x has actual first strict descent at k except seed1 with r=1.

As in gap100, h_j=beta*j-i_j in [0,3) gives prior heights x<=T^t(x)<16(x+t) for t<k, and C<=r*3^(r-1). If actual descent fails then x<=Theta=C/(2^k-3^r). With Lambda=k ln2-r ln3>0, Theta<=r/[3(exp(Lambda)-1)]. The explicit [Rhin estimate, Rozier--Terracol Proposition 6.3](https://arxiv.org/html/2502.00948v5#S6) gives Lambda>=k^(-13.3), hence Theta<2^14 r^14.3. For an actual positive cycle of period p>=2 and minimum v, the same inequality with period p gives v<=p^14.3/3. Period1 has no positive cycle. We will use these worst exponents only at immense sizes.

## 2. Small finite certificates
Use precisely the gap100 replay, substituting gap 43 and checking every full length r<=43. The two prefix bank lengths use m=44 and 129, L0=floor(beta*(m-1))-1. The removal of the last two physical bits means no later mark can enter these prefixes, even after the earliest legal repair. The carry and inverse residue are exact. Results:
- r<=43: 26,152 configurations, sole failure seed1,r1.
- m=44, L0=67: 1,882 configurations, min positive residue 65851047728376487 (56 bits).
- m=129, L0=201: 2,189,164 configurations (up to three separated signed repairs), min positive residue 1668265477798508970193660971596217131247214702853302479 (181 bits).
The 512-bit atanh intervals used for the cut order and floor slots are certified as in gap100.

For any T and a beta convergent p/q with q>2T, |beta-p/q|<1/q^2 gives |k-r beta|>1/(2q) whenever 1<=r<=T and k is integral. Indeed kq-rp is a nonzero integer. At a failed first crossing this gives Theta<2Tq. For 44<=r<=128 use p/q=485/306 (Theta<78336). For 129<=r<=10^20 use (p,q)=(325919355854421968365,205632218873398596256). The resulting 2Tq=41126443774679719251200000000000000000000 is below the 181-bit prefix minimum. Thus all r<=10^20 are settled, and in any remaining failure x>10^50.

## 3. The exact hard-core root
A length-L factor away from initial clamping has at most L+3 expanded mechanical baselines. Each expanded baseline has at most n=ceil(.631(L+2))+1 odd marks. Its legal edits are included in the signed hard-core sets counted by
 F(n)=F(n-1)+2F(n-43), F(n)=1 for n<=0.
The positive characteristic root lambda solves lambda^42(lambda-1)=2; it is about 1.07973766167. Use rational upper barrier a=107974/100000. Verified exactly:
 (107974-100000)*107974^42 > 2*100000^43,
 (1+2n)*100000^n <= 10*107974^n for n=0,...,42.
Induction then gives F(n)<=10*a^n. Outward atanh logarithm intervals (scale 2^256, 100 terms) verify .631 ln(a) < .06985 ln2. Also 10*a^4<16. Consequently the entire factor count satisfies
 P(L)<16(L+3)2^(.06985 L).
For integer L define the integer ceiling bound Q(L)=16(L+3)*2^ceil(6985 L/100000)+1. It exceeds P(L). Notice 14.3*.06985=.998855<1. The elementary unweighted hard-core root bound crosses this sharp-method threshold between gaps42 and43 (gap42 root gives 14.3*.631 log2(lambda)>1); this is not a necessary spacing bound for truly legal repairs.

## 4. Two independent CF ladders
We require P(L)+L+12<r to fit windows, and a physical cycle of period <=P(L) above x to be impossible, where L=ceil(log2(64(x+1))). Do not use the worst logarithmic-form exponent in the finite intermediate range.

**r-ladder.** For r in [10^D,10^E], E=min(2D,10000), let R=10^E, q the first convergent denominator >2R, so hypothetical x<2Rq. Use Lmax=bitlength(2Rq+1)+7. Exact integer checks Q(Lmax)+Lmax+12<10^D for D=20,40,...,5120:
| D | E | Lmax | decimal digits q | bit margin |
|--:|--:|--:|--:|--:|
|20|40|276|41|34|
|40|80|543|81|81|
|80|160|1074|161|175|
|160|320|2136|321|366|
|320|640|4262|641|749|
|640|1280|8515|1281|1514|
|1280|2560|17019|2561|3045|
|2560|5120|34029|5122|6108|
|5120|10000|66449|10001|12346|

**x-ladder.** For x in [10^D,10^E], E=min(2D,100000), put Lmax=bitlength(10^E+1)+7, Q=Q(Lmax). Choose first convergent denominator q>2Q. An actual cycle of period p<=Q with r' odd steps has p ln2-r' ln3>ln2/(2q); its minimum v<=p/[3(p ln2-r'ln3)]<2Qq. The following exact inequalities 2Qq<10^D exclude every such cycle above x and also ensure P(L)+6<x.
| D | E | Lmax | decimal digits q | bit margin |
|--:|--:|--:|--:|--:|
|50|100|340|12|90|
|100|200|672|19|209|
|200|400|1336|33|446|
|400|800|2665|62|921|
|800|1600|5323|118|1879|
|1600|3200|10638|230|3791|
|3200|6400|21268|454|7619|
|6400|12800|42528|902|15276|
|12800|25600|85049|1796|30593|
|25600|51200|170090|3584|61233|
|51200|100000|332200|6994|123623|

Each margin is bitlength of right-hand side minus bitlength of left-hand side, not a floating-point logarithm.

Exact reproducible CF interval pseudocode:
```
S=2^76000
ln_interval(d):  # ln((d+1)/(d-1)), d=3 or 2
  w=floor(2S/d); lo=0; i=0
  while w>0:
    lo += floor(w/(2i+1)); i += 1
    w = floor(w/(d*d))
  return (lo,lo+i+2)
# floor(w/(2i+1)) is exactly the scaled rounded-down term.
# Tail after w=0 is <2 scale units.
l2,u2=ln_interval(3); l3,u3=ln_interval(2)
a,b=l3,u2; c,d=u3,l2
p0,p1=0,1; q0,q1=1,0
while b!=0 and d!=0 and floor(a/b)==floor(c/d):
  f=floor(a/b)
  p,q=f*p1+p0,f*q1+q0
  record(p,q)
  p0,p1=p1,p; q0,q1=q1,q
  a,b=b,a-f*b; c,d=d,c-f*d
# 22,257 common convergents; last q has 37,987 bits.
# first q>target chosen directly from this list.
```
All 20 ladder comparisons are literal integer checks. The largest denominator has 10,001 decimal digits in the r ladder. The interval proof certifies each as a true convergent, not merely an approximate decimal.

## 5. Infinite tails and physical repeat
For r>=10^10000 use the direct Rhin terminal estimate. Writing s=log2 r>33000, L<=22+14.3s. By the factor bound,
 log2 P < 4+log2(25+14.3s)+.06985(22+14.3s) < s-10
at s=33000 and thereafter by differentiation, so P+L+12<r. For x>=10^100000, y=log2 x>332000, L<=y+8. Therefore
 14.3 log2 P - log2 3 <14.3[4+log2(y+11)+.06985(y+8)]-log2 3 < y.
Check at y=332000 then differentiate. This proves P^14.3/3<x and P+6<x. Together with the ladders, both required bounds hold throughout the hypothetical failure range, independently of which r and x bands occur.

The P(L)+1 physical length-L parity windows beginning at times 6 through P(L)+6 fit entirely before terminal k and omit early clamping. Their starting states are <16(x+P+6)<32x<2^L. Two equal factors identify equal residues modulo2^L, hence equal actual states. This produces an actual positive cycle of period <=P(L) with minimum >=x, excluded by the x ladder or direct cycle Rhin bound. Contradiction. Thus all legal words in the signed any-cut gap43 grammar really descend, at the exact coefficient crossing.

## 6. Archive synthesis and limits
- [Hard-core wrap sampler](https://github.com/eliottcassidy2000/abstract-structures/commit/6538589467bbdaa91eb2400a375f5c93a402b437) and [hard-core boundary index](https://github.com/eliottcassidy2000/abstract-structures/commit/9895b7cbde2869f764a736e83951cc5ecb09c90a): a boundary and its marked selection obey different recurrence states. Here the odd-rank count makes entropy explicit.
- [Linear complexity repeat](https://github.com/eliottcassidy2000/math/commit/e23551b54af1408ebefdc654d23731284e2e267c), [eleven-step carry shift](https://github.com/eliottcassidy2000/math/commit/bf9aef0bd15fad15f5b44df7069c6037331083c8): finite word coincidences constrain actual states only with the height restriction; here two independent bounds enforce it rigorously.
- [True reserve gate translation](https://github.com/eliottcassidy2000/translations/commit/eab59c55de1d3e9aa5f5f0674c42485799c2384d), [gap100 full proof](https://github.com/eliottcassidy2000/math/commit/28d8adc9e89b0ba0f600ab6def8fa5e7133375f2): a finite prefix can be protected by removing high bits without constraining all future choices.
The grammar has positive entropy: independent backward selections in spaced pairs near multiples of 45. Gap43 is the threshold for this deliberately overcounting signed hard-core recurrence with the available Rhin exponent. The actual legal-direction count could lower it. Neither general Collatz nor Gilbreath is resolved.
