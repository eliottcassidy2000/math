# The first false square-sum edges are Pell clocks, and almost all scales have long induced windows

Start from [Euler's CRT criterion](https://github.com/eliottcassidy2000/math/blob/58dc94576bb90ed2d61ee011a522bb8812f79998/research/square-sum-odd-scale-lift-crt-first-false-edge.md) for the odd-scale alternating lifts
`F_±(x)=m²x±(m²−1)/2`, with odd m>1. Cross-shore sums remain exactly m² times the original sum, so all failures below concern **same-shore** edges.

## Earliest possible loss: 15 and 17 are the first two Pell marks

A false edge from source labels with sum s has a root z satisfying
```
minus shore: z² − (s−1)m² = 1,
 plus shore: z² − (s+1)m² = −1.
```
Because m is odd, either equation implies z²≡s mod 8. Distinct positive labels have s≥3, and 3 is impossible. Thus no odd scale loses the full induced window at H=2, and the very first possible false edge is the pair {1,3} (s=4).

- On the **minus** shore this happens exactly when z+m√3=(2+√3)^(2r+1), r≥1. The first marks m are 15,209,2911,…. The generator 2+√3 is the least positive norm-one unit above 1 in ℤ[√3]; modulo 2 its multiplication interchanges the two coefficient parities, so exactly odd powers give odd m. The first nontrivial scale is m=15 with z=26, as in the CRT example.
- On the **plus** shore this happens exactly when z+m√5=(2+√5)^(2r+1), r≥1. The marks start 17,305,5473,…. The least positive norm-minus-one element above 1 in ℤ[√5] is 2+√5 and the norm-one generator is 9+4√5; multiplying by it generates all positive norm-minus-one solutions. Again odd powers give odd m. The first nontrivial scale is m=17 with z=38.

Thus 15 versus 17 is an exact arithmetic difference between the two shores; it is not a discrepancy in the cross-shore map. The two earliest-edge clocks intersect in only finitely many m (not claiming here that the intersection is empty beyond m=1). Indeed, equality of m gives a linear form in (log(2+sqrt3),log(2+sqrt5),log(3/5)) of size O(m^(-2)) by the displayed Pell expressions. It is nonzero: a zero would identify a quotient of algebraic units with (sqrt{3/5}), which is not an algebraic integer. The [lower bound for such nonzero logarithmic forms](https://www.mathnet.ru/links/5646f8921f46364ead641a660a874d86/im314_eng.pdf) is a negative power of the exponents, whereas m grows exponentially in them. Therefore the union of odd scales m≤X attaining the earliest loss has size
```
(1/[2 log(2+√3)] + 1/[2 log(2+√5)]) log X + O(1).
```

## A growing window survives for density one of the scales

For H≥3 consider every source label 1,…,H on each shore. All possible false sums are 3≤s≤2H−1. For each shore and s the Pell coefficient D=s±1 is fixed. If D is a perfect square, the product (z−√D m)(z+√D m)=±1 gives no m>1. Otherwise the positive integral solutions of norm +1 are powers of one fundamental Pell unit; norm −1, if solvable, is one coset. This is in the order ℤ[√D], so the unit used has integer coefficients and its size is at least √D. For m≤X, the associated unit norm-expression size is O(√D X). It follows that a single coefficient D contributes O(1+log X/log(2D)) possible m, uniformly in D. Dropping the oddness restriction only enlarges this count.

Summing over the two shores (there are at most two appearances of any D) and splitting at D=√H gives
```
#{odd m≤X: the doubled window [1,H] is not induced}
   = O(H + H log X/log(2H)).
```
In particular, for every fixed 0<δ<1, the window H=⌊m^(1−δ)⌋ is induced apart from O_δ(X^(1−δ)) odd scales m≤X. Even H=⌊m/log(2m)⌋ works apart from O(X/log X) exceptions. These are **growing** windows on a density-one set, in contrast with the exact but sparse Pell clocks whose windows already fail at H=3. No claim is made about an induced unbounded lift at a generic fixed composite scale.

The [trefoil 3:1 Pell rail](https://github.com/eliottcassidy2000/math/blob/70250fa1a08a2f581d72dec58bcf2d972b84f72c/05-knowledge/results/trefoil_3_to_1_pell_carry_and_moore_56_chart_20261209.md) is the prior example of a square-block constraint turning into a single marked norm orbit. The [odd Zeckendorf wrap gap](https://github.com/eliottcassidy2000/math/blob/890aacf3ed81cf2da17c461462b16cd5d7727a94/05-knowledge/results/cauchy_zeckendorf_wrap_global_odd_noise_and_fixed_cycle_ferrers_20261212.md) likewise distinguishes an extremal first gap from typical behavior. And the [integral Beal flags](https://github.com/eliottcassidy2000/math/blob/9fdd8d043a789a6e9cb27113a5a78e110d3c296f/research/beal-six-flag-modular-j-integral-reduction.md) are a separate example where identical rational geometry does not fix the arithmetic seam.
