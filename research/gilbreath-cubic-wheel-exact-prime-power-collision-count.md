# Cubic wheel support stays fixed, but collision counts see the critical points

2026-12-14. The [prime fiber count](https://github.com/eliottcassidy2000/math/blob/cdc20614b380cea65454bdc5bf33790e092bc906/research/hadamard_gilbreath_cubic_wheel_exact_fibers_20261214.md), [marked critical lift](https://github.com/eliottcassidy2000/abstract-structures/blob/9c64011ecc48b9a9bee5cace45b9be47d8aa8448/abstract-concepts/gilbreath-cubic-wheel-all-prime-powers.md), and [generic support theorem](https://github.com/eliottcassidy2000/math/blob/7dab9b8427c04a019c6292159a83be76faabe9b2/research/gilbreath_cubic_pascal_wheel_generic_universality_20261214.md) distinguish image support from named roots. Here one can discard all root marks and still recover the missing derivative-square bit: count **ordered input pairs with equal outputs**. The exponent of the wheel prime now matters.

Let C_e be the number of (x,y) modulo p^e with F(x)=F(y), including diagonal pairs. For a cubic of good reduction at p≥5, write it after affine changes as x³+Ax+B, A a p-adic unit. Put χ=(−3/p) and let d be the number of rational critical points modulo p, either 0 or 2. Then
```
C_e = p^(e−1) · [(2−d)p − χ + d e(p−1)].
```
Thus the support fraction is the same for the two derivative types, but the normalized collision count C_e/p^(e−1) has slope 0 or 2(p−1). At p=7, x³+x and x³+3x both occupy 35 residues modulo 49, yet give 161 and 91 ordered collisions respectively.

For the Pascal cubic F(x)=x²(x+1), d=2 for every p≥5. Modulo powers of 3 the answer is 3^(e−1)(2e+3). Modulo powers of 2 it is 4,10,20,56,112 at e=1,…,5 and
```
C_e = (4e−13)2^(e−1)   (e≥6).
```
The counts multiply over coprime moduli by CRT. To interpret as a probability divide by the squared modulus. A prime-power collision moment is not an estimate for the frequency of prime labels.

## Odd primes: the two local coordinates

At p≥5 put U=x−y, V=x²+xy+y²+A. The collision equation is UV=0. The conic V=0 is smooth and has p−χ points: use s=x+y, t=x−y to get t²+3s²=−4A, a nonzero-level binary quadratic. The character sum follows by factoring (s−z)(s+z) at a nonzero level. The diagonal intersects the conic at the d roots of 3x²+A. At an intersection the determinant of the Jacobian for (U,V) is 6x, a unit; repeated digit lifting makes (U,V) genuine independent local coordinates. Away from their intersections one factor is a unit and the other has nonzero gradient, so each such residue pair contributes p^(e−1). There are 2p−χ−2d such pairs.

In an intersection disk, both U,V are multiples of p. For e≥2 divide by p in both coordinates and count products zero modulo p^(e−2), retaining one free digit each. Among pairs modulo p^s, the product-zero count is p^s+s(p−1)p^(s−1), by summing over the valuation of the first entry; for s=0 it is 1. An intersection disk therefore contributes p^(e−1)[p+(e−2)(p−1)], also 1 at e=1. Combining terms gives the formula.

At p=3 the Pascal conic is (x−y)²+x+y=0 modulo 3, so has exactly three points and is smooth. Its one intersection with the diagonal (0,0) is transverse: the Jacobian has determinant 2. There are four ordinary residue pairs and one crossing disk, giving 3^(e−1)(2e+3).

## At 2: separate parity before lifting

On odd inputs F is a bijection to the even outputs at every precision, by the simple derivative. Whenever at least one input is odd, the conditional collision probability is 2^(1−e). These parity blocks have combined weight 3/4.

For two even inputs x=2u and y=2v, factor F(2u)−F(2v)=4(u−v)[u+v+2(u²+uv+v²)]. If u−v is odd the valuation is exactly 2. Otherwise write u=v+2w, z=v+w, and the difference is 16w[z+3z²+w²]. For odd w the valuation is exactly 4. If w is even, write w=2a; independently of a, the bracket divided by 2 is uniform in Z₂. Indeed z↦z+3z² has two simple roots at every even target (one in each parity), and w² is even. Thus on this last event the valuation is 6+v₂(a)+v₂(b) for independent uniform a,b in Z₂. The three conditional event weights among even-even inputs are 1/2, 1/4, 1/4. With s≥0, the last two geometric valuations satisfy Pr(v₂(a)+v₂(b)≥s)=(s+2)/2^(s+1). Adding the parity blocks gives the stated count.

## Replay and cross-reads

Direct fiber arrays verify 65 Pascal prime powers p^e≤100000 for p in {2,3,5,7,11,13,17,19,23,29,31,37}, and 198 depressed cubics (all nonzero A at p=5,7,11,13,17,19, e=1,2,3). Image support is a different invariant from the second moment. Classical finite-field image sizes for the Dickson family are treated by [Chou–Gomez-Calderon–Mullen](https://www.sciencedirect.com/science/article/pii/0022314X88900066); the count above instead lifts the two-variable equality relation.

- [Prime-power Mersenne phase fields](https://github.com/eliottcassidy2000/math/blob/6c0d18265a66b6f4f401f4bcb7020f460a950a62/research/gilbreath-mersenne-phase-exact-prime-power-conductor-fields.md): coarse Fourier magnitudes omit a conductor layer; here the omitted lift layer is recovered by a collision count.
- [Catalan prime-budget compression](https://github.com/eliottcassidy2000/math/blob/4d7ba7da7a1a13c503d0807ecfa44b77b75a6646/research/catalan-signed-class-prime-budget-and-unbounded-examples.md): a different instance where primewise data survive only with the right readout and CRT combines rather than averages them.
- [3-adic Collatz trunk](https://github.com/eliottcassidy2000/math/blob/c6b38b11261ad186080cc1a23f6ff8f9fb8ed37d/05-knowledge/results/collatz_procgen_20260923_trunk_rh.md): an exact local chart transports valuations, but does not imply a real orbit theorem. Here the crossing chart transports valuations into a product-zero count and does not certify prime occurrence.
