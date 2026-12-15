# Fermat offsets: a uniform square-root sieve and exact signed dyadic rails

Use M=2^(2^(r−1))=S² and F_r=M²+1 (r≥2). An offset has to satisfy b²=1+2Mh−h²=F_r−(h−M)². The [neighbor sieve in the seminar](https://app.slack.com/archives/C0CR5PHT4LR/p1797366197556419) uses the equations at h=0,±1. The entire square predicate gives a stronger uniform upper bound.

## All square offsets in an interval of length H: O(√H)

For an odd prime ℓ not dividing F_r, put χ=Legendre and t=1+χ(F_r), the number of roots of z²=F_r modulo ℓ. The circle z²+b²=F_r has ℓ−χ(−1) points: if −1 is square, factor and count nonzero product pairs; if not, count the norm fiber from the quadratic field. The number ν(ℓ) of offset residues admitting b is therefore
```
ν(ℓ)=(ℓ−χ(−1)+t)/2 ≤ (ℓ+3)/2.
```
Indeed the t residues with b=0 count once and the others count twice. This reads the quadratic character at **every** offset, not just at the two neighboring residues.

For a set A of such offsets in an interval of length H≥2 write Z=|A|. For each good ℓ≤Q, Cauchy gives at least Z²/ν(ℓ)−Z ordered distinct collisions modulo ℓ. On the other hand for any ordered distinct pair, the sum of log ℓ over primes dividing its difference is at most log H. This is [Gallagher's larger sieve](https://matwbn.icm.edu.pl/ksiazki/aa/aa18/aa1819.pdf):
```
 Z (Σ_good log ℓ/ν(ℓ) − log H) ≤ Σ_good log ℓ − log H.
```
The discarded primes have **uniformly bounded** cost. If ℓ divides F_r then ord_ℓ(2)=2^(r+1), so ℓ≥2^(r+1)+1. Consequently
```
Σ_(ℓ|F_r) log ℓ/ℓ ≤ log F_r/(2^(r+1)+1) < log 2.
```
This uses only the order bound, not the primality of F_r or any distribution in arithmetic progressions. Since 1/ν(ℓ)≥2/(ℓ+3), Mertens' sum Σ_(ℓ≤Q) log ℓ/ℓ=log Q+O(1) gives Σ_good log ℓ/ν(ℓ)≥2 log Q−O(1), with an absolute constant even as r changes. Take Q=C√H for a sufficiently large absolute C. The denominator is bounded below by a positive constant and Chebyshev bounds the numerator by O(Q). This proves O(√H) for every translate of an interval, with no height restriction. It is an upper bound on candidates, not a second sum-of-squares representation.

## Exact prime-power read counts

For good ℓ the residues with b nonzero lift in all ℓ^(k−1) ways as offsets modulo ℓ^k, by the unit derivative in b. At each of the t roots of b=0, the map z↦F_r−z² sends that residue class bijectively to the multiples of ℓ modulo ℓ^k (the derivative in z is a unit). Square values there are zero and the values of valuations 2j, with 1≤j≤floor((k−1)/2). Hence the exact number of good offsets modulo ℓ^k is
```
((ℓ−χ(−1)−t)/2) ℓ^(k−1)
 + t (1 + ((ℓ−1)/2) Σ_{j=1}^{floor((k−1)/2)} ℓ^(k−2j−1)).
```
The extra term is the singular branch missed if one simply multiplies a mod-ℓ square count by ℓ^(k−1). The primes dividing F_r are excluded from this formula.

## What the marked Collatz table does and does not retain

In the [signed table archive](https://github.com/eliottcassidy2000/math/blob/460f9edf3b5f6bc28a510af68401b680c936e510/05-knowledge/results/chanpak_collatz_norm_clock_20261115/TABLES.md), an odd modulus m=4x+ε has central representatives x and y=3x+ε. With m≡±1 mod 8, x=2d and y=6d+ε; hence d=(y−ε)/6, where the numerator uses the **midpoint y, not the modulus m**. This is the exact two-halving signed Collatz read from m to y. The signs on the table are χ_(−1)(m)=ε and χ₂(m)=(−1)^x, and χ_(−2)=χ_(−1)χ₂.

For each ℓ^k dividing h−1, χ₂(ℓ)=+1, so its table is always on the shallow two-halving sheet. If ℓ≡1 mod8 its sign is always plus; if ℓ≡7 mod8 it alternates minus/plus at odd/even k. For each ℓ^k dividing h+1, χ_(−2)(ℓ)=+1 instead. The class 1 stays shallow plus; the class 3 is the *raw minus* sheet on odd k and shallow plus on even k. Thus the **marked prime** matters: an even exponent alone can make the visible table look like class 1. These two independent characters give the V₄ of odd unit classes mod 8. This is a stable two-bit character bank and a two-step prime-power clock, not [real eightfold Bott periodicity](https://www.dma.ens.fr/~benoist/refs/ABS.pdf) or a Collatz convergence argument. The [prior Bott comparison](https://github.com/eliottcassidy2000/math/blob/460f9edf3b5f6bc28a510af68401b680c936e510/05-knowledge/results/mrb_7_8_bott_phase_ladder_20261205/README.md) likewise distinguishes the marked operator from an observed repeat.

## Dyadic density: 7/24 for the full square test, then 13/96 with the two signed neighbor reads

Write M=2^K. On the Fermat rungs r≥4, K is even and at least 8. Let A=√(1+M²) in Z₂, chosen congruent to 1 mod4; v₂(A−1)=2K−1. Under the translation and unit scaling u=(h−M)/A, the square test is 1−u² a square, so Haar measure is unchanged.

On even u, the admissible ones are exactly u=0 mod4, density 1/4. On odd u write u=s+2^c w, s=±1 chosen by u mod4 and w odd. An odd c≥3 is necessary, since the valuation of 1−u² is c+1. At c=3 the normalized odd part is −s w−4 mod8, and at c≥5 it is −s w mod8. In either case one class of w mod8 passes. Summing the two signs and c=3,5,… gives 1/24 more. This proves 7/24 (the zero square has measure zero).

Now additionally require that the signed odd part of h−1 have χ₂=+1 and that the signed odd part of h+1 have χ_(−2)=+1. These are aggregate *necessary* reads for the stronger odd-prime sieve when h>1, not a substitute for that sieve.

- On even h the square test permits h=0 or 4 mod8; both neighbor reads keep exactly h=0 mod8. This removes density 1/8.
- On odd h with c=3, the other neighbor has odd part 5 mod8 when s=+1, or 3 mod8 when s=−1. It fails the required character. This removes density 1/32.
- For all remaining odd square-admissible h, the two neighbor reads pass automatically. To check lifts including those very close to the true roots, write h=M+sA+2^c w with c odd≥5. Then w≡−s mod8. For c≤K−3 the odd part of h−s is w mod8; at c=K−1 it is w+2; at c=K+1 it is 1+2w; for c≥K+3 it is 1. These are exactly the cases since K is even. On the plus side the list lies in {1,7} and on the minus side in {1,3}; the other odd neighbor part is always 1 on the plus side or 7 on the minus side. The shift s(A−1) vanishes in each normalized mod-eight calculation because its valuation is 2K−1.

The resulting Haar density is 7/24−1/8−1/32=13/96. For a direct check, scanning 2≤h<200,000 at K=8,16,32 gave respectively 27,084, 27,086 and 27,083 passes of this local combined test, with the exclusion rule matching every dyadic square-admissible offset inspected. None of these local tests forces an integral b or a second orientation.

### Reflection and the ternary address

The reflected offset g=2M−h exchanges s,w with −s,−w at the same dyadic root-distance c. It preserves the even case h=0 mod8 and the odd exclusion c=3, so requiring the two aggregate neighbor reads in both wings does not further reduce 13/96. This is consistent with the [reflected dimension-two odd-prime sieve](https://github.com/eliottcassidy2000/math/blob/05f4db46d24b92e8c682a8f040e5b30b641b4375/research/fermat-offset-reflected-sieve-and-signed-table-bridge.md): its additional thinning happens on the odd-prime side.

Since M=1 mod3, the square test permits h=0,2 mod3 and excludes h=1. The combined 2-adic / signed-neighbor / mod-3 density is therefore 13/144 by CRT. Among its odd offsets the four remaining classes mod24 are 9,15,17,23 and have equal local density: the two root signs have equal dyadic measure, and the two allowed ternary residues are independent of them. Of these just 23 is the aligned (h+1)/6 rail; the aligned positive rail h=1 is absent. Reflection is g=8−h mod24, exchanging 9 with 23 and 15 with 17. Thus exactly one wing is on the aligned minus rail in half of the surviving **odd** local mass; neither wing is in the other half. This proportion is for the specified local gates, not for integral square offsets.
