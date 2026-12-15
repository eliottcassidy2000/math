# A large family survives the Fermat offset wheel, with exact transport of its root signs

Use the [angular offset sieve](https://github.com/eliottcassidy2000/math/blob/cf9c344ded6711e2dc74c00f808821dddfaa71f2/research/fermat-second-orientation-uniform-angular-exclusion.md). Write
```
S=2^(2^(n−2)), M=S²,  f_M(h)=1+2Mh−h²,
```
so a second primitive Pythagorean address at the Fermat hypotenuse would require f_M(h) to be a square. The prime-power neighbor conditions test 2 on h−1, −2 on h+1, and the sign ±1 on h. Here are two consequences: exact marked transport when the rung changes, and a quantitative obstruction to obtaining an eventual exclusion from these neighbors and any finite supplemental wheel.

## A positive family that survives every named neighbor power

For any fixed positive integer W, there are **at least H^(1/2−o(1)) distinct positive offsets h≤H** such that:
- h is divisible by 24W;
- every odd prime of h−1 is 1 or 7 mod 8, and every odd prime of h+1 is 1 or 3 mod 8;
- at every odd prime dividing h(h−1)(h+1) or W, and at 2, f_M(h) is a square in the corresponding local integers for every n≥2.

This does not assert squarehood at unnamed primes. It does show that the exact neighbor sieve, even with arbitrarily many *fixed* supplementary primes and their powers, leaves an unbounded, quantitatively large, rung-independent set of offsets.

Take positive x,y with x≡1 and y≡0 mod 24W, and put
```
a=(x²+y²+1)/2,   c=a−2,   h=a²−2x²+1.
h−1=a²−2x²,      h+1=c²+2y².
```
The last equality follows from x²+y²=2a−1. Both directions are made primitive by requiring gcd(a,x)=gcd(c,y)=1. The congruence makes a≡1 and c≡−1 mod 24W, since a−1=(x²−1+y²)/2 is a multiple of 24W. Thus h≡0 at the supplemental wheel. For each odd prime of either primitive norm, the second coordinate is invertible modulo that prime; dividing proves the advertised quadratic character. These residues lift at all its powers because the proposed square roots are units. At primes of h or W, f_M(h)≡1, and the dyadic value is 1 mod 8. Each is locally a square. With x=1,y=2t this already gives the explicit one-parameter spine h=4t²(t²+1), with t chosen divisible by 24W if desired.

For the quantitative bound let x,y range through a box [X/2,X] in the fixed progressions. For odd p not dividing 24W, the two bad conditions are
```
x=0 and y²=−1 (mod p),       y=0 and x²=3 (mod p).
```
They remove at most four of p² classes. Primes in 24W are harmless. For any finite cutoff P, CRT gives a box density bounded below independently of P, since the product of (1−4/p²) over odd primes is positive. For p>P and p≤X, there are O(X²/p²+X/p) bad pairs, by first counting the variable divisible by p. Summing this upper bound over all integers in the range gives O(X²/P+X log X). Larger primes cannot divide x or y. Choose P large for the fixed progressions, then X large, to obtain Ω_W(X²) primitive pairs.

They give positive h=O(X⁴). A given h arises at most 2^ω(h+1) times: the positive primitive pair (c,y) defines c/y mod h+1, a root of −2. It is unique given that root, since the determinant of two candidate pairs is a multiple of h+1 but has absolute value at most (h+1)/√2 upon scaling their second coordinates by √2. The two vectors are then proportional and have the same norm. The remaining positive x is determined by c,y. Since the odd prime-power roots are at most two per prime and 2^ω(N)=N^o(1), the asserted lower bound follows by taking X a small constant times H^(1/4).

## The two Collatz table addresses actually coincide on this family

With h divisible by 24, the neighboring moduli sit in the requested charts: h+1≡1 mod 8 and h−1≡7 mod 8. Moreover the two integer folds give the same address:
```
((h+1)−1)/6 = h/6 = ((h−1)+1)/6.
```
The mod-3 condition is needed for these particular folds; mod 8 alone would not imply integrality. Passing the same address in both signed multiplication tables does not merge the two square-root tests: they are charts for 2 and −2, respectively. This is an arithmetic address equality, not a Collatz orbit or stopping-time proof.

## Bott-rung transport and its first missing digit

The [Bott doubling comparison](https://github.com/eliottcassidy2000/math/blob/8ee13e71f68aed5d2cf78c50dd4e42897061bfed/05-knowledge/results/fermat_bott_doubling_gaussian_petersen_spin_20261209.md) sends S to S² and M to M². At an odd prime ℓ of h±1 put k=v_ℓ(h±1). The two normalized roots B/S retain their signs under this step. At full local precision the transport on B is multiplication by
```
S · sqrt( [2h+(1−h²)/M²] / [2h+(1−h²)/M] ),
```
where the square root is the unique one congruent to 1 modulo ℓ. At an odd ℓ dividing h, the transport is instead multiplication by sqrt(f_(M²)(h)/f_M(h)), again with the principal sign. Each formula maps the full ℓ-adic roots and composes by the uniqueness of the principal square root.

On a side neighbor, the principal correction relative to the bare factor S differs from 1 at valuation **k+v_ℓ(M−1)**; on the middle neighbor the same formula holds relative to the bare factor 1, now k=v_ℓ(h). This is an equality: the normalized difference is a product of (1−h²) and (1−M), or of h and (M−1), times units. Division by the sum of the square root and 1 preserves the valuation at odd ℓ. Thus the multiplication table captures the first k digits and the marked sign, while this correction identifies exactly where an unmarked square-step transport first fails.

On the uncorrected side bank modulo q, the actual bare phase S_n=2^(2^(n−2)) has preperiod cutoff n≥2+v₂(ord_q(2)), then period ord_oddpart(ord_q(2))(2), taking period one when that odd part is one. This follows by looking at doubled exponents modulo ord_q(2). At prime powers in the 7 mod 8 sector the 2-adic transient is zero; in the 3 mod 8 sector it is one, since ord_p(2) there has 2-adic valuation one. Lifting the modulus to an odd prime power only multiplies its order by an odd prime power. Neither stable phase nor the corrected root bank asserts the existence of a global second orientation.
