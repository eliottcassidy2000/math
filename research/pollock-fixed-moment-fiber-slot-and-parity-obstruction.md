# Fixed-moment Pollock intervals need at least six slots at cube-root height

The [parity-cube bit bank](https://github.com/eliottcassidy2000/math/blob/504fa11b1aee14da167a879dbc38e1e1b7c4491f/research/pollock-fixed-two-moment-cube-root-bit-bank.md) constructs genuine intervals, at optimal height order if its slot budget can grow. Here is a barrier to compressing it into the five Pollock slots **while keeping both moments fixed**.

For k≥3 fixed, take nonnegative integer indices with prescribed sum S and squared sum Q. In an interval of index diameter W, their number, hence the number of distinct cubic totals, is
```
O_(k,ε)((1+W)^(k−3+ε)).
```
In particular five slots cannot generate an interval of length M in a single two-moment fiber with total index O(M^(1/3)); they need index sum M^(1/2−o(1)). In any fixed number of slots, a cube-root-height construction of an interval therefore needs **at least six**. This says nothing against five tetrahedra with varying moment fibers.

**Proof.** Translate the common index interval so the remaining indices lie between 0 and W. Translation changes the specified moment values deterministically and does not change the number of lists. Freeze k−3 indices. Let the remaining triple have fixed sum s and square sum q. Put X=3x−s, Y=3y−s and Z=−X−Y. Then
```
X²+XY+Y²=(9q−3s²)/2.
```
At zero the triple is unique; otherwise this is a positive Eisenstein norm of size O(W²), with O_ε(W^ε) representations. Indeed Z[ω] is norm-Euclidean, ω³=1, ω≠1. A rational prime splitting there offers at most e+1 choices of split valuations for norm exponent e; an inert or ramified prime offers at most one, and there are six units. Thus the number is at most 6τ((9q−3s²)/2), and the ordinary divisor bound suffices. The congruence restrictions X,Y≡−s mod 3 only decrease the count. Multiply by the number of frozen indices. At nonnegative total index S, one can take W≤S.

## A parity bit that genuinely survives

Write F(x)=(x³−x)/6. For a marked list let o be the number of odd indices and b the number congruent to 2 modulo 4. Then
```
Q ≡ o+4b mod 8,      Σ(x³−x) ≡ −2b mod 4.
```
For two lists with the same Q (and, in our application, also the same S), the exact parity relation is
```
Δ ΣF(x) ≡ Δo / 4 mod 2 .
```
Thus an odd Pollock switch needs a change of four odd slots modulo eight. With three slots the odd count cannot change by four, so the one-bit gap is impossible. This proves the bit-bank's three-slot obstruction directly: the intermediate polynomial congruence sometimes used for it, x³≡3x²−2x mod 4, is false at x=3, but the conclusion is correct. For five slots with Q≡2 or 3 mod 4 the odd count is uniquely determined and **no consecutive interval even of length two** lies in that fiber. With six slots the same obstruction holds at Q≡3 mod 4.

In the degree-two Moore direction, the last three indices collapse to a single binary norm; the two-moment carrier is much thinner than the unrestricted cubic summation domain. The [marked pairing-plane mass](https://github.com/eliottcassidy2000/math/blob/e933cc67a7166df4be856a8071aeac3ecebb60f8/research/pollock-petersen-pairing-planes-exact-neighborhood-mass.md) similarly separates a quadratic read from the transverse cubic directions. The [three-direction square-box height law](https://github.com/eliottcassidy2000/math/blob/26a8f8e7e6ad3528392022a39c12a8bd450087a5/research/pollock-moore-two-three-direction-square-box-height-law.md) obtains actual seven-term representations by retaining an extra direction and a variable moment. The [two-rail fixed-height construction](https://github.com/eliottcassidy2000/math/blob/7276ee092d9a83fc99f497d21a6d77f7f35dc5f3/research/pollock-petersen-two-rails-fixed-height-square-root-dyadic.md) fixes the *sum* only; fixing the square sum too would remove the capacity it needs. These are specific limits and design constraints on the approach, not a proof or disproof of the open five-term conjecture.
