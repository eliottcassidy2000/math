# Fixed-rung Pell square joins: the sharp log-height survival law

[Gauss's dyadic isometry](https://github.com/eliottcassidy2000/math/blob/5b089f778bb2c8ed9cb4c24f68b60a4c141bc993/research/collatz-sharp-square-join-every-rung-dyadic-isometry.md) keeps the same two raw-square length-32 rivals on a fixed repeated-110 rung while allowing every finite parity extension. This gives an exact distribution on **actual integer Pell witnesses**, not just arbitrary binary tapes. It answers how much freedom in the first crossing survives when the joins and a real height ceiling are all retained.

Fix k≥12. Use Gauss's one progression of Pell exponents on rung k, omitting any fixed finite initial part needed for its legality inequalities. Let M(H) count its seeds n≤H. Write d₀=3k+3 for the fixed word length and let F_k(H,L) be the number of those seeds that have *no actual strict first drop through d₀+L*. Put α=log₂(2)/log₂(3) and let A_k(L) be the number of binary length-L extensions for which the **coefficient** has no strictly contracting prefix through d₀+L. Then
```
M(H) ~ κ_k log H,  κ_k>0,
F_k(H,L) = M(H)·A_k(L)/2^L + O(A_k(L) + k+L+1),
log₂ A_k(L) = H₂(α)L + O_k(log(2+L)).
```
In particular, as H,L→∞ with L≤(1−ε)log₂ log H for any fixed ε>0,
```
log₂ [ F_k(H,L) / M(H) ] = −(1−H₂(α))L + O_k(log(2+L)).
```
Thus two identical early joins leave an exponentially thinning but exponentially large family of finite-length delay tapes, as read in real height. The exponent counts finite horizons; it does not show that any survivor persists forever.

## Exact address accounting before taking asymptotics

The rung condition selects one exponent-index progression. After renumbering its nonnegative indices, Gauss's isometry implies that a length-L extension selects exactly one residue class modulo 2^L among those indices. This assertion is stronger than density: each residue appears once in each full block of 2^L successive indices. Real height increases monotonically in the index for the branch in use, and grows as exp(c_k j+O_k(1)) since the real Pell eigenvalue is 5+2√6 and the height is a positive constant times the square of a Pell coordinate plus a constant. Hence the cutoff H selects an initial interval of M(H) indices, giving the main term with error at most A_k(L) for coefficient survival.

Actual survival cannot fail when coefficient survival holds: the carry is nonnegative. For the converse write the return at the first coefficient crossing at depth j≤d₀+L as (3^h n+b)/2^j. Every earlier ratio is at least one, so for each odd summand at position i<j with h_i previous odds, 2^i≤3^h_i. Thus b≤h·3^(h−1), and 2^j−3^h is an integer at least one. Any disagreement with actual strict descent requires n≤(d₀+L)2^(d₀+L)/3. Only O_k(k+L+1) witnesses of the Pell progression are that small. This proves the finite estimate without rereading a different Pell lift at different depths.

## The elementary entropy exponent on the fixed rung

The word (110)^k001 never contracts for k≥12 and ends with a fixed positive coefficient surplus, measured as odd count minus α times time. Consequently a coefficient-surviving extension of length L must end with at least αL−O_k(1) odds. A binomial tail gives the upper bound 2^(H₂(α)L+O_k(log(2+L))). For the lower bound, take words with exactly ceil(αL) odds. Rotate each word at a minimum of its cumulative increments (odd indicator minus α). Its total increment is nonnegative, so every prefix of the rotation is nonnegative, including after wrapping. Thus at least binom(L,ceil(αL))/L distinct words are admissible extensions. This is the finite ballot rotation behind the [symbolic survivor dimension](https://github.com/eliottcassidy2000/math/blob/381096e60b5b80a1a1f5cd78e31ed29d7a30a3f0/research/collatz-certified-cylinder-residual-exact-dimension.md), now applied to the actual height-ordered witnesses on a single Pell progression. The relative rounding error is O(2^L/M(H)); the absolute arithmetic error O_k(k+L+1) is also negligible in the stated mesoscopic range.
