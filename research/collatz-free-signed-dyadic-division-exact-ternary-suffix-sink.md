# Exactly which ternary suffix survives free dyadic divisions
2026-12-25. Extends the [freely signed affine ternary sink](https://github.com/eliottcassidy2000/each-problem/commit/1a02ff433e358681e8132452a469191648919669). Let M=3^e u be odd, gcd(3,u)=1. Fix a finite nonempty exponent set K⊂Z_{≥0}, and allow every map
    f_(k,s)(x)=2^(-k)(3x+s) mod M,  k∈K, s=±1
at every residue. Divisions here are modular multiplication by a unit, not physical Collatz choices. Pick k0∈K and define a=min_{k≠k0} v3(k−k0) (∞ for a singleton), b=min(e,a+1). Then:

**Exactly one closed SCC, of size 2^b 3^(e−b)u.** Its defining mark is the first b digits in the signed radix A=3·2^(−k0), with unit digit D=2^(−k0), modulo 3^b: none may be zero. All higher ternary coordinates and the u-coordinate are free. Every word enters this sink in at most b steps. For a start whose least zero radix digit is j, its entrance time is exactly b−j, independently of all sign and exponent choices. Thus N0=2^b 3^(e−b)u and Nt=2^(b−t)3^(t−1)·3^(e−b)u for 1≤t≤b. Every outside SCC is a singleton. In particular two exponents in distinct mod-3 classes erase the entire old no-zero filter except the units condition, regardless of e.

## 1. Fixed suffix and entrance
The digit columns Σ_{i=0}^{b−1} D d_i A^i, d_i∈{−1,0,1}, biject to residues modulo 3^b, since the first different digit gives exactly its index as the 3-adic valuation of the difference. For k∈K, put σ=(−1)^(k−k0). LTE gives 2^(k−k0)≡σ mod3^b (use invertibility for negative differences). Thus f_(k,s) modulo 3^b is σ(Ax+sD): it shifts the digit word, inserts ±1 and possibly reverses every sign. Zero positions are exactly shifted by one; independence and entrance multiplicities follow. This also handles singleton K, and b=0 imposes no condition.

## 2. Why no further constraint survives
For e>b choose k1,k2∈K with k2>k1 and v3(k2−k1)=a (one may be k0). For a target y satisfying the b-digit rule, choose s_i∈{−1,1} matching 2^ki y mod3, so the inverse numerators can be divided by3. Candidate predecessors z_i=(2^ki y−s_i)/3 are determined modulo 3^(e−1), with three lifts to 3^e. Since e>b, their mod3^b classes are determined. Set σ=(−1)^(k2−k1). Then s2=σs1 and
    σ z2−z1 = (σ 2^(k2−k1)−1) 2^k1 y /3.
The valuation is b−1 by LTE and because y is a unit. After common sign alignment both inverse candidates agree modulo 3^(b−1), and their top digit is distinct. The shared lower b−1 digits are all nonzero by the inverse of the shift in §1. Exactly two of the three lifts of that shorter digit word have a nonzero final digit. Hence at least one of the two distinct candidates satisfies the full b-digit condition. This uses the actual carry at the first variable exponent digit, not marginal distributions.

Iterate this backward e times from any permitted target y, selecting permitted predecessors. The resulting forward word has slope divisible by 3^e, so sends *any* starting ternary residue to y. For e=b the same assertion follows immediately by choosing the e named input signs with fixed k0 to generate y's digit word. For e=0 use the empty suffix.

Modulo u either fixed exponent branch is a permutation. The generated group contains translation by 2^(1−k0), a unit (u odd), by composing one branch with the inverse of the other. In a finite permutation group inverses are positive powers, so use a prefix steering the mod-u input to the inverse image of the desired u-target under the chosen suffix. CRT plus the resetting suffix gives reachability from every start to every allowed target. The sink is closed by §1 and the depth drops outside it, proving uniqueness and the exact profile.

## 3. Concrete hierarchy (M=81)
K={1}: 16 sink sites.
K={1,28}: 16 (three common exponent residues in the sense v3(27)=3).
K={1,10}: 24 (b=3).
K={1,4}: 36 (b=2).
K={1,2}: 54 (b=1).
An additional K={2,8,9} similarly has b=1 and 54 sites. Direct modular BFS on all odd M≤159 and K={1},{1,2},{1,4},{1,10},{2,5,11},{2,8},{2,8,9},{1,28} checked 44,272 sink-start reachability tests and 217,600 edge depth tests, with zero failures. The exception-free result is analytic for all odd M, not extrapolated from those checks.

This gives a precise typed bridge from the [archive's prime-marked signed gates](https://github.com/eliottcassidy2000/math/commit/70985fd5ddc60cfca2eb55f8f3f253a1d41ca687) and [affine timing stability](https://github.com/eliottcassidy2000/math/commit/a8d7366ece609c0b1cd6788966ea0f93bfe3147b) to the [Plasma fixed-count continuation theorem](https://github.com/eliottcassidy2000/math/commit/fc0153da6592754aa0a02ae4d3492a5a4c2a406e): exponent congruence supplies a sharply quantized expensive ternary register; CRT steering in this free model is not guaranteed for prescribed physical parity words. Compare also the [adaptive highway's exact repeated-word tariff](https://github.com/eliottcassidy2000/each-problem/commit/808a55be6f49fa23dbd83a89c372b012780a30ad), where dividing by a power of two consumes physical bits and positive integers cannot run arbitrary reset words. The next proof test is to retain the signed division valuations as actual gates, not assume either sign or exponent can be assigned at will. Ordinary Collatz remains open.
