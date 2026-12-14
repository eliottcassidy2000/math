# Five ramps reach the full coefficient 5/2 unconditionally along a subsequence

For every ε>0, infinitely many even full-gap caps B admit wheel-admissible words with at least **(5/2−ε)B** cold comparisons on five unit-step ramps, followed by a first hot half-difference 4. Thus the limsup over caps reaches the geometric ceiling 5/2 for this five-ramp problem. This upgrades the logarithmic fifth extension in [Gauss's parabolic construction](https://github.com/eliottcassidy2000/math/blob/6bdfe915d10ef4de0b884562244b78d9273b1428/research/gilbreath_parabolic_norm_equal_ramps_logarithmic_fifth_tail_20261214.md) and uses [Hadamard's short-chart idea](https://github.com/eliottcassidy2000/math/blob/479d3aac36c5f09957c7d03f66c31153171a3f4a/research/gilbreath_unbounded_fifth_ramp_and_schinzel_many_ramps_20261214.md) at just one prime. It is unconditional for admissibility, not for occurrence on consecutive primes.

## Separate the first peak from the exceptional prime

Use half-gaps
```
1,...,a ; a−1,...,1 ; 2,...,b ; b−1,...,1 ; 2,...,u ; u−4,
```
where a/b will be as close to 1 from below as desired and u/b also tends to 1 from below. Let α(x)=2x²+1/2. As in the two-mountain center calculation, the five centers (signs +,−,+,−,+) are
```
A=−1/4, D=A+α(a), C=D−α(1), E=C+α(b), F=E−α(1).
```
The center rule at each turn is checked by subtracting or adding the two square offsets at the turning gap. The six opposite-center differences, up to sign, are α(a), α(b), α(1) twice, E−A=2(a²+b²−1)+1/2, and D−F=(9−4b²)/2.

Choose fixed coprime odd positive integers r,s with 1<s/r<1+sqrt(2), as close to the upper endpoint as desired. Require r,s invertible modulo 2M and s/r≡1 mod 2M, where M is a fixed product of all odd primes below a sufficiently large absolute threshold (include 5). Such r,s exist by approximating the desired ratio with numerators and denominators both 1 mod 2M, then dividing by their common divisor. Require b≡−1 mod r, b≡1 mod s and b≡1 mod M. Set
```
w+a=s(b+1)/r,     w−a=r(b−1)/s.
```
For odd b these two values are even integers. Thus w,a are integral, w²−a²=b²−1, a≡1 mod M, and a/b tends to ((s/r)−(r/s))/2<1. This protects E−A by the same norm α(w) at every prime.

Now insist that P=2b−3 is prime and that P+6=2b+3 is 5 times a **primitive** sum of two squares. This is a direct specialization of [Fuchs–Hsu–Rickards–Schindler–Stange, Theorem 1.1](https://www.math.ucdavis.edu/~efuchs/PrimitiveShiftedPrimes.pdf), with f(x,y)=x²+y², A_shift=−6 and B_multiplier=5. Here is the congruence audit. Set m=(M/5)rs, which is coprime to 2·5 and to the discriminant −4. In the progression for P use P≡−1 mod (M/5)s and P≡−5 mod r. Both the residue and its shift by +6 are units mod m: on the first group they are −1 and 5; on the second they are −5 and 1. The groups are coprime because r,s are coprime and both are units mod M. The theorem supplies infinitely many such primes represented primitively by 5(x²+y²)−6. Primality gives P odd; then the primitive sum is odd and is 1 mod 4. Hence P≡3 mod 4 and b=(P+3)/2 is odd. Also P≡−6 mod 5 forces b≡1 mod 5. Thus all the needed congruences on b, and hence on a, hold. Primitivity ensures **no** prime 3 mod 4 divides P+6, not just that such divisors have even exponent. Therefore among primes 3 mod 4 the only possible incompatible coincidence of any opposite-center pair is at the single prime P, where D=F.

## All ordinary wheels

Select any fixed η>0 (small) and let u be the largest integer congruent to 4 mod M with u≤(1−η)b. The fifth cold ascent reaches u and the final gap u−4 gives half-difference exactly 4. All half-gaps are at most b for large b, so the actual cap is B=2b. At the small odd primes dividing M, a,b≡1 makes the five charts just the two seed charts with center difference 5/2. They have a nonempty complement: check p=3,5 directly, and for p≥7 the two nonsquare demands have at least (p−5)/4 common holes when centers differ. The final half-gap adds a multiple of M, so no hole is lost there. Prime 2 is automatic.

Except at P, merge harmless repeated demands. At all sufficiently large odd primes the complete square-chart union of at most five compatible distinct centers leaves more than one hole. To see this, expand the product of the nonsquare indicators: the character sums of the nonempty products of distinct linear factors are O(sqrt(p)) by the [Weil bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/); there are at most 31 products and at most five excluded roots. The main term is at least p/32. Choose the fixed threshold defining M large enough that more than one hole remains, then pay one hole for the hot endpoint.

## At P, use the *unvisited arguments* of the partial fifth ramp

Modulo P the new positive center F equals the old negative center D. The complete images of these two opposite signs would fill the field, but the fifth ramp does not use the complete image. Its actual cold labels have coordinates F+(j+1/2)² with 2≤j≤u; any boundary at j=1 is already an old label.

Look instead at j in the interval [u+1, (P−3)/2]. Its length is ηb+O(M), positive and linear in b. Its reflected values P−1−j also lie outside the visited interval, so x(j)=D+(j+1/2)² is not a fifth-ramp label. These x(j) are distinct and none equals D. Since P≡3 mod4 they are all absent from the old descending chart D−Q. It remains to avoid the three other old charts centered at A,C,E.

For each remaining signed chart the nonsquare test at x(j) is the character of a signed quadratic polynomial in j, with two simple roots over the algebraic closure. Its constant after shifting j by 1/2 is nonzero because no remaining center equals D. After merging identical harmless demands, distinct centers give disjoint root sets, so every nonempty product is squarefree. Complete these interval sums additively; the [mixed Weil bound for each additive twist](https://math.ucr.edu/~mcc/paper/Char060113.pdf), and the O(log P) L1 completion cost, give O(sqrt(P) log P) for each nonempty term. Thus among this interval at least |I|/8−O(sqrt(P)log P) of the distinct values avoid all the old charts. This tends to infinity. The one final hot endpoint cannot spend them all. This argument uses the incomplete fifth chart only at P; that is the difference from trying to certify five complete images at all primes.

## Length and scope

The cold length is 2a+2b+u−5. Choose the ratio a/b and the ascent fraction u/b within arbitrarily small fixed distances of 1 to reach (5/2−ε)B on infinitely many of the primes above. Alternatively, once r,s are fixed, the interval proof permits u=b−O(sqrt(b)log b), with a suitable absolute constant and the fixed congruence adjustment. No five unit-step ramps can have more than 5(B/2−1) cold comparisons. This is therefore a sharp leading limsup in the five-ramp model. Quantitatively, for each fixed ε the same primitive shifted-prime theorem gives at least c_ε X/(log X)^(3/2) distinct even caps B≤X with this property: P maps injectively to B=P+3, and only finitely many small P are lost. Its upper bound on the parameter primes also gives that order of good caps in [X/C_ε,X] for some sufficiently large fixed C_ε (not necessarily 2); choose C_ε so the upper bound on excluded smaller primes is less than half the lower bound at X. The only primes whose infinitude is invoked are the exceptional parameter primes P, not the labels in the constructed offset word. Realization of all labels consecutively as primes would still require a separate prime-pattern theorem.
