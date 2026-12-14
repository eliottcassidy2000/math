# Coexisting dyadic gate interactions erase the one-gate odd defect

The [single-gate Smith lattice](https://github.com/eliottcassidy2000/math/blob/4242955f4b433fbc986c0135ae09a6844100d077/research/gilbreath_signed_wall_single_gate_integral_transport_lattice_20261214.md) leaves odd torsion on the minimal Boolean layer bank of the signed wall. The [same bank is a physical Boolean cube in its first correction bit](https://github.com/eliottcassidy2000/abstract-structures/blob/80b38c24384efdf9f77c3a343823cded919cc28f/cards/marked-ray-escape/gilbreath-dyadic-maximal-layer-cube-repair.md). The full integer span of its simultaneous board variations is nevertheless saturated. In this statement the span is over realized *frozen signed boards*, not one actual prime tape and not one physical sign pattern for every desired vector.

## Exact interaction coefficients in the same reference frame

Use the flat comparison reference and the source sign gauge from the single-gate lattice note. A set of toggles F multiplies a path by ∏_{g on path}(1−2·1[g∈F]); a path uses one gate at each backward depth. In the response divided by −2, the coefficient of a nonempty subset S of toggles equals zero unless its gates form a directed path chain. For a chain (a_1,j_1),...,(a_t,j_t) in strictly increasing layers it is
```
(−2)^(t−1) binom(a_1,j_1)
  ∏_{v=2}^t binom(a_v−a_(v−1),j_v−j_(v−1))
  · x^(j_t)(1+x)^(N−a_t).
```
No path counting assumption is hidden in the product: between specified gates every ordinary Pascal segment is free. Boolean finite differences extract every displayed chain coefficient as an alternating integer sum of the board responses. Conversely expanding a board expresses it as a sum of these coefficients. Thus the two generated integer lattices coincide, including when interaction order is truncated.

More explicitly, for chosen layer set A write d_(a,j) for the gcd of the integer scalars of all chains ending at gate (a,j). Then
```
d_(a,j) = gcd(binom(a,j),
              { 2 d_(b,i) binom(a−b,j−i) : b<a, b∈A, 0≤i≤b }).
```
An invalid binomial is zero. For chains of length at most t replace predecessor d by the order-(t−1) gcd; order one is just binom(a,j). These d_(a,j) times the endpoint polynomial are exact lattice generators. This gives a finite marked recurrence for higher interactions without enumerating all boards. Example: integer-rank reduction mod 3 at depth 127 gives ranks 78, 113, 127 at interaction orders one, two and three, respectively (checked by Pascal generation and elimination); pair interactions alone are not universally sufficient.

## At the minimal dyadic bank the full span is integral

Let N=2^s−1, s≥2, and choose exactly the s Boolean-required layers a=N−2^b, b=0,...,s−1. In increasing order their first layer is B=2^(s−1)−1 and their successive spacings are 2^(s−2),...,1. The last layer is 2B=N−1. To reach **any** gate at address j there, choose each intervening displacement to be either zero or the full spacing, and choose the first address to be either 0 or B. The powers of two alone represent all integers 0 through B, so together these choices reach every j from 0 through 2B. All the Pascal segment binomials for this chain equal 1. Hence every x^j(1+x) at the final layer is present multiplied by 2^(s−1) in the full interaction lattice. These polynomials form an integer basis of the full target (polynomials divisible by 1+x of degree≤N). But the single-gate bank already has full rank modulo 2 in this target. Therefore the full integer span has index dividing a power of 2 and coprime to 2, so it is exactly saturated. In particular no odd defect of the first-order Smith bank survives all interaction orders.

The specifically missing coordinate i=N−3 is already repaired at interaction order two. Use earlier layer B at address B and last layer 2B at address i=2B−2; the two-mark scalar (up to sign) is 2 binom(B,2)=B(B−1). In the unimodular Bernstein frame this gives that scalar at degree i, with only degrees i+1 and i+2 also present. The latter two axes are already integral units in the one-gate bank (their own layers are selected), so subtract them. The old degree-i multiplier was N−2=2B−1, coprime to B(B−1). This gives an explicit same-frame repair of the previously exhibited defect, not just rational saturation.

## Scope and archive transfers

The argument uses exact multi-gate responses, but taking their integer span does not mean each recovered integer vector equals a single board's response. The distinction is essential for the actual prime wall or any absolute-shtuka analogy: one still needs to specify which coexisting comparisons are physically realized on the same prime tape and how large the resulting corrections are. The odd torsion and its repair are finite chart theorems, not a bound on the final wall remainder.

- [Krenn pairing and the no-cancellation grammar](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/krenn-pairing-and-the-no-cancellation-grammar-kps-S136.md): extract one desired mixed sector without treating incompatible choices as independent; here finite differences do it exactly.
- [Factorial max-ridge / rank-drop locus](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/fc3-decisive-max-ridge-is-the-fold-equals-kps-rank-drop-locus-opus-S4.md): a rank loss must be located in its actual local carrier before claiming it persists. Here the odd rank loss is genuine at first order but disappears after the full marked chain is allowed.
- [Applications roadmap and high-leverage comparisons](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/applications-roadmap.md): distinguish an individual comparison's ambiguity from the observable created by the same comparisons jointly. The recurrence supplies that distinction for the wall chart rather than ranking any contest.
