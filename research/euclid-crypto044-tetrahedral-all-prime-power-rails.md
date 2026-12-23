# Complete reduction of all two-tetrahedral prime powers to one prime-index Pell rail

Rotation 70/223 (044). Source theme only: exact constraints versus coarse invariants, no decoding or cipher analysis. Following the peer [large-prime tetrahedral rail](https://github.com/eliottcassidy2000/math/commit/40979e7bc572ab18f0ad9a22512641cd924341e2), we close EVERY small-prime exception outside the common rail.

Let T(x)=(x³−x)/6, positive indices x≥2. Then a prime power is the sum of two positive T's iff it belongs to:
- **2, 8, 5, 11, 121, 169, 529, 14641**, or
- **Y_k³**, where Y_k is a prime power and Y_0=1,Y_1=11,Y_(k+2)=10Y_(k+1)−Y_k, k≥1. Necessarily 2k+1 is prime.

This is a complete characterization by one explicit sequence, not a claim that the prime-power sequence values can all be enumerated or that the Pell sequence has infinitely many primes. In particular the prime totals themselves are exactly 2,5,11. The only 2-powers are2,8 and no 3-power occurs.

## Height, parity and finite branches
With s=x+y, d=|x−y|, s≥4,d≤s−4, d≡s mod2:
 24N=sQ, Q=s²+3d²−4, s²−4≤Q<4s².
Also T(x)+T(y)≥s−2.
For N odd and s even set s=2t,d=2v. Then N=t(t²+3v²−1)/3 forces t,v odd, so v2(s)=1. If s odd d odd. In case p=3, s must be 3^j or2·3^j with j≥1 (otherwise s<4); Q≡2 mod3, so j=k+1 and s≥3N, impossible by N≥s−2. For p=2, s even (odd divisor of24N at most3). t divides3·2^k; if t even, v2(t²+3v²−1)=0 or1 according to even/odd v, so s≥N. But for s≥8 convexity gives N≥2T(s/2)=(s³−4s)/24>s. Hence t even allows s4 only, N2. If t odd then t3, s6, which gives N8.

For p>3, s=c p^j, c∈{1,2,3,6}. If j=0 only s6 possible, yielding odd prime power11. For j≥1 put e=k−3j. The height bound gives
 c³/24−c/(6p^(2j)) ≤ p^e < c³/6.
The following cases exhaust the possibilities.
- c=1: e<0. If e≤−2 then p=5,e=−2,j=1 (lower bound implies p²≤28, and 24/25≥1−4/5^(2j) forces j1), giving N5. If e=−1 then 7≤p≤23 by the same inequality p²−24p−4≤0. Reducing 3d²−4=(24−p)p^(2j−1) modulo p forces χ_p(3)=1, leaving only p11,13,23. These exceptional equations reduce to 3d²−B Y²=4, Y=p^(j−1), with B=p(24−p)=143 (p11,13), or 23 (p23).
- c=2: the bound forces e=0. Then d=2v, Y=p^j, 3v²−2Y²=1; N=Y³.
- c=3: the interval lies strictly between1 and5, impossible.
- c=6: 8<p^e<36. The possible higher power p²=25 is excluded by mod3, which forces p^(2j+e)≡2 mod3. At e1 this retains p11,17,23,29. Setting d=2v, the equation 3v²−1=(p−9)p^(2j) forces p≡3 mod8 since v odd, leaving only p11. It reduces to 3v²−2Y²=1 with Y=11^j, N=11^(3j+1).

## Close the exceptional c=1 equations
For B=143 use positive matrix descent
 (d,Y)↦((145d−1001Y)/2,(145Y−21d)/2).
It preserves 3d²−143Y²=4, is integral because d,Y have the same parity, and has positive smaller Y for Y≥13: d/Y=√((143+4/Y²)/3) lies between 1001/145 and145/21, and is greater than143/21. All Y≤12 give just (7,1) by direct square test. For B=23 use
 (d,Y)↦((25d−69Y)/2,(25Y−9d)/2),
positive smaller Y for Y≥6 by the same inequalities; Y≤5 gives just (3,1).
Thus each entire positive equation has one orbit. Equivalently let α=(d0√3+√B)/2, β=(d0√3−√B)/2, with base d0=7 or3. Then αβ=1, α,β are algebraic integers from monic polynomial Z⁴−a Z²+1, a=145 or25. The inverse descent is multiplication by α² and
 Y=(α^n−β^n)/(α−β), n positive odd.
For each relevant p|B, the normalized p-adic valuation of α−β is 1/2, and α,β are units. Standard binomial LTE gives v_p(α^n−β^n)=1/2+v_p(n): for a factor prime to p the linear term has unique least valuation; for the p-th power the leading linear term has valuation 1+v and beats the last term pv since v≥1/2 and p>3. Intermediate binomial coefficients divisible by p have strictly larger valuation. Thus v_p(Y)=v_p(n). A pure p-power Y would be ≤n; but both orbit sequences grow faster than n for n≥3 (first nonbase Y=146 or26, subsequent Y from recurrence coefficient145 or25, hence at least factor24). Therefore Y=1 alone and j=1. The three exceptional totals are 11²=121,13²=169,23²=529.

## The common Pell rail and last c=6 exception
All positive solutions of 3v²−2Y²=1 have base (v,Y)=(1,1) and inverse descent (5v+4Y,6v+5Y); forward (5v−4Y,5Y−6v) is positive smaller for Y≥2 whenever a solution exists (5v>4Y, 5Y>6v because v/Y=√((2+1/Y²)/3); for Y=2,3 direct check no integer v, for Y≥4 both inequalities hold). Hence Y sequence 1,11,109,1079,... and v sequence1,9,89,881,... . In c2, x=Y+v,y=Y−v are both ≥2 for every nonbase point (first pair20,2; inverse grows difference). The c6 relation Y=11^j is resolved by the mod11 period [1,0,10] of Y_k; so 11|Y iff k≡1 mod3. Put n=2k+1 and α=√3+√2, β=√3−√2 so Y_k=(α^n−β^n)/(α−β). If n=3m odd, LTE at11 gives v11(Y_k)=1+v11(m) as Y_1=11. Hence pure11 power Y≤11m; growth Y_k≥9^k excludes all m≥3. Thus j=1 and N=11^4=14641=T(24)+T(42).

Finally, for c2 Y_k=p^j, if odd n=2k+1=d m composite with d,m>1, Y_((d−1)/2)>1 divides Y_k (the quotient is a symmetric polynomial in α^d,β^d, with integer coefficients since m odd). It must be a p-power too. LTE gives quotient p-valuation v_p(m), hence the pure-power quotient ≤m. Actual recurrence growth makes this quotient >9^(d(m−1)/2)>m, contradiction. Thus n prime. This is a necessary condition, not a proof every prime index gives a prime power.

## Checks and connections
Enumerated all 31,125 pairs 2≤x≤y≤250: ten prime-power pairs, all in theorem, including 109³=T(20)+T(198). Exceptional witnesses: 2=(2,2),8=(3,3),5=(2,3),11=(2,4),121=(2,9),169=(3,10),529=(10,13),14641=(24,42), where parenthesized pairs are T indices.

Three archive roots:
- [Lucas summand Pell terminal](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/divisor-symmetry-unit-quotient/lucas-summand-pell-square-terminal.md): a prime index obstruction in a related divisor problem.
- [Pell multiplier one-prime collision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pell-multiplier-one-prime-collision-reduction.md): exact shared valuation must be preserved rather than claiming coprime cofactors.
- [Pollock Pell/FCC every ternary depth](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/pollock-local-vs-global/pell-fcc-every-ternary-depth.md): a different higher-dimensional positive chart, whose genuine cubic interaction is absent in the pair.
- Peer [large-prime rail](https://github.com/eliottcassidy2000/math/commit/40979e7bc572ab18f0ad9a22512641cd924341e2) here extended to every prime and all exceptional rails. In contrast [two-octahedral classification](euclid-crypto043-octahedral-prime-power-classification.md) is fully finite; the tetrahedral pair has an open-ended prime-index rail.

No general five-tetrahedral Pollock claim. The exact global contrast is the finite octahedral classification versus one prime-index Pell rail plus eight explicit tetrahedral exceptions.
