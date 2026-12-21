# Gilbreath wall comparison relations have unique triangular fillings

Continue the [three-divisor wall tensor](gilbreath-arithmetic-tensor-wall-patch-rank-and-divisor-gluing.md) and Euler's [many-patch saturation](https://github.com/eliottcassidy2000/math/blob/01f0c2f6dd371d5c304fbecb5dbcb863251ee62e/research/euler-gilbreath-wall-many-patch-saturation.md). We distinguish relations visible in local/dyadic comparison patches from true relations that require a signed virtual filling through omitted gates.

## 1. Exact chain complex for the full comparison triangle
Fix a finite wall horizon N. Let C₀ have one F₂ coordinate per formal gate (r,i), r≥1,i≥0,r+i≤N. The linear read W sends it to the wall time polynomial g_(r,i)=z^(r+i)/(1−z)^(i+1) modulo z^(N+1). Let C₁ have one coordinate per gate with i≥1. Its boundary is
```
∂(r,i) = (r,i)+(r+1,i−1)+(r+1,i),
```
dropping the last term if its first arrival exceeds N. The exact identity of generating functions is g_(r,i)=g_(r+1,i−1)+g_(r+1,i).

These boundaries are independent: choose the smallest r present in a nonempty linear combination, then its distinct parent coordinates cannot be canceled by another face. There are |C₀|−N faces; the wall gates i=0 have distinct leading powers z^r and span all N output times. Hence the sequence
```
0 → C₁ --∂→ C₀ --W→ F₂^N → 0
```
is exact. **Every relation has a unique filling by marked elementary triangles.** This is the precise virtual completion: if only a subset S of gates is supplied, every true linear dependency among them is a unique full-triangle filling whose boundary vanishes outside S. In particular the dependency space on S is the kernel of the unmarked-vertex restriction of ∂. The faces fully contained in S are only a subspace; omitted vertices may cancel inside a filling without erasing its boundary.

## 2. Higher dyadic relays and exact pair collisions
For any m≥1 and i≥m, expansion of (z+(1−z))^m gives
```
g_(r,i)= Σ_{j submask m} g_(r+m,i−j)
```
with terms arriving after N omitted. Powers of two use exactly two descendant terms. All such relations have unique elementary fillings by §1, but the long relay may avoid requiring intermediate *marked* gates. This mirrors the true finite relay distinction between serial cost and the already compressed endpoint.

Two individual gate columns are equal through N iff they have equal first arrival n=r+i and their i-addresses agree modulo the least power of two strictly larger than N−n. Proof: their quotient as formal series is (1−z)^(i'−i), whose first nonconstant term has degree 2^v₂(i'−i), by Frobenius, also for negative exponents via inversion. Moreover at one arrival diagonal, after removing z^n, the coefficient at time n+t is binom(i+t,t) mod 2=1{i&t=0}, a Boolean monomial evaluation on the low binary address bits. This is a tensor of one-bit comparison factors; duplicate addresses can be compressed only down to the stated modulus.

## 3. Exact remaining nonlocal dimensions on the true prime lower charts
Use the same consecutive-prime half-gap charts from 3 as the preceding rank theorem. Mark q=H/2 mod H. Compute W rank, and exhaustively list every stride m≥1 whose full higher relation has all nonvanishing terms marked, including the finite-horizon shortened ones. Gaussian elimination over F₂ gives the span rank of these explicitly realizable marked relations:

```
N      H      marks    kernel dim   local elementary rank   all strides rank   unexplained by these strides
256    4       381       151           37                       68                      83
512    4       901       415           72                      138                     277
1024   4      2121      1123          178                      342                     781
1024   8       574        33           18                       22                      11
1024  16        88         3            1                        2                       1
```
At depth 1024, mod 4 the dyadic-stride-only span is rank 334, so the nondyadic submask relays add another eight dimensions. The identical-column equivalence test leaves 2,115 of 2,121 distinct columns (just six duplicates); at mod 8 and mod 16 every column is distinct. In particular higher order global relations cannot be summarized by pair collisions or adjacent diamonds, even on the actual prime mark geometry. At H=16 one entire dependency remains outside *all* full marked-stride relations, despite only 88 active marks. Its elementary filling necessarily uses canceled unmarked coordinates.

These tests enumerate the formal mark dependency matrix of the true situated lower chart, not independent physical sign choices. The physical prime comparisons are still constrained by actual integer magnitudes. The finite rank geometry isolates exactly where a joint certificate needs nonlocal fillings rather than duplicating all local gates.

## Transfer
Arithmetic tensor geometry: the three-divisor polynomial presentation of the wall and the chain presentation above are exact dual descriptions of the same finite object. Young staircases supply the local faces, Ferrers dyadic jumps give their coarse grouped fillings, and the remaining nonlocal kernel is a precise gluing excess, not lost information. The tournament tetrahedron's fourth mixed corner is the difference between a full marked-path relation and its unique virtual filling through canceled coordinates. This is a structural tool toward a prime-side certificate, not a proof of Gilbreath itself.
