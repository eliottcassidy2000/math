# Sharp logarithmic Turán guard prices at every width

Extend [Shannon's triple-packet exception theorem](https://github.com/eliottcassidy2000/math/commit/8a89c56d948395f8bdcdd58fca90a31a1a5fba4c) and [Hadamard's weighted exact-coverage reduction](https://github.com/eliottcassidy2000/math/commit/dc161c7154121b23691e92b390dda336ad144f64). Fix 2≤r<k, π=π(K_k^(r)), and disjoint diffuse prime packets with reciprocal mass s_j=c j^(−1/r)+O(j^(−2)), s_j≤1/2 and largest individual reciprocal O(j^(−2)). One can choose these by accumulating each packet sufficiently far out in a divergent bank. In a disjoint divergent private prime bank U, take a row of modulus q∏T for each q∈U and k-set T in a packet, with coherent packet digits and activation at the modulus. Buy nonunit divisor guards of width at most r. The exception is the Haar union of original rows that lack a containing guard, or whose containing fractional guards sum to less than one.

**Theorem.** For required exception at most ε, as ε→0 the optimal costs are
```
C_integral(ε)   = (c^r/r!) · r/(k−r) · (1−π)       · log(1/ε) + O(1),
C_fractional(ε) = (c^r/r!) · r/(k−r) / binom(k,r) · log(1/ε) + O(1).
```
For r=2,k=3 the integral coefficient is c²/2. For r=3,k=4 it is c³(1−π)/2, so the value 2c³/9 is equivalent to the tetrahedron Turán conjecture. This concerns narrow certificates on a fixed board, not unrestricted Erdős #25.

## Reduce to pure packet guards

If the total pure fractional guard weight for T falls below one by d>0, every certified private row for q must receive at least d weight from private guards containing that row. Those guards specify q uniquely and each costs at least 1/(q∏T). Hence at finite total cost the q certified this way are reciprocal-summable, and the uncertified q-rows fill the whole packet cylinder T up to null sets. The same argument for integral guards uses d=1. This holds simultaneously by countability. Replacing each pure guard of width below r by all its r-extensions preserves certification and does not increase cost since s_j≤1/2. In the fractional case clamp weights at one after any accumulation.

Let U_j be the sum of reciprocal products of uncertified k-sets in packet j. Mutually disjoint events in which exactly one such set of packet primes hits show that its exceptional cylinder probability is at least exp(−2s_j)U_j≥U_j/e. Packet events are independent, so Σ_j U_j≤e[−log(1−ε)]=O(ε).

## Sample, delete, and sum

For an arbitrary weighted r-graph write ρ for the probability that r independent weighted draws form an edge, and t for the probability that k form a clique; repeated original vertices cannot form a clique. Make an ordinary graph on N independently sampled slots and delete at most one edge per clique. Taking expectations gives
```
ρ ≤ ex(N,K_k^(r))/binom(N,r) + [binom(N,k)/binom(N,r)] t.
```
A balanced blow-up of an extremal N-vertex free graph remains free and has limiting density ((N)_r/N^r) times its finite edge density. Thus the first term is ≤π+O_r(1/N). Taking N of order t^(−1/(k−r+1)), or N→∞ at t=0, gives ρ≤π+O_(r,k)(t^γ) for γ=1/(k−r+1).

In a packet apply this to the unbought r-edges, with t=k!U_j/s_j^k. The bill is at least (1−π)s_j^r/r! minus a summable repeated-draw error O(max_{p∈P_j}(1/p)·s_j^(r−1)) and minus O(U_j^γ s_j^(r−kγ)). Put J=floor(ε^(−r/(k−r))). Hölder bounds the total of the latter errors by
```
(Σ U_j)^γ (Σ_(j≤J) s_j^((r−kγ)/(1−γ)))^(1−γ)
 = O(ε^γ J^(γ(k−r)/r)) = O(1).
```
For fractional guards, directly sample k slots. On every distinct certified k-tuple the sum of weights of its r-guards is at least one. Taking expectations lower bounds the fractional bill by s_j^r/[r! binom(k,r)], minus the summable repeated-draw error and O(U_j s_j^(r−k)). The latter sum is O(ε J^((k−r)/r))=O(1). In both cases Σ_(j≤J)s_j^r=c^r log J+O(1).

For the upper bounds use exact integral guard banks up to J using Hadamard's estimate with summable diffuse error; for the fractional banks set every r-guard to 1/binom(k,r). The uncovered tail has measure ≤Σ_(j>J)s_j^k/k!=O(J^((r−k)/r)). A large fixed multiple of ε^(−r/(k−r)) for J suffices with only an O(1) change in the bill. The full board itself has a finite total of k-guard costs, so the result on narrow guard pricing is not a divergence result for the board's density.

Archive draws: [Ehrhart coloring of the tournament independence polynomial](https://github.com/eliottcassidy2000/math/commit/3f5ab0a26cc0669a8c435ae72f7fad995469d43a) suggests using labeled slots for weighted counts; [weighted entropy on the optimal pentagon](https://github.com/eliottcassidy2000/math/commit/43d3d593f7e021418d926a23b28661370d670834) separates a tilted cost from the unweighted population; [lonely-runner desert localization](https://github.com/eliottcassidy2000/math/commit/18012009f98f47e576352d4c9495a87a6c11e4dd) suggests charging exceptional witnesses where they occur before summing. None is an input estimate.
