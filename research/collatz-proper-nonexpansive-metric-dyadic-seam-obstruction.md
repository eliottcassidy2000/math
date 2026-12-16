# Nonexpansive Collatz metrics must tear apart adjacent dyadic seams

A faithful analytic or smooth ambient realization is not the same as a nonexpansive model. There are exact and quite different tests on the intrinsic marked graph and on the ambient space.

## Proper metrics on the marked integers

A proper nonexpansive metric compatible with the discrete topology on the positive integers exists **if and only if every positive Collatz orbit is bounded**. Necessity follows by comparing to the known two-cycle: the distance to the corresponding alternating iterate is at most the starting distance. The union of the two resulting closed balls is compact and hence finite in the discrete topology.

Conversely, if every orbit is bounded, put
```
d(a,b) = sup_{j≥0} d₀(T^j a,T^j b),
d₀(a,b) = 0 if a=b, and max(a,b) otherwise.
```
The supremum is finite. The base is an ultrametric, and the supremum of its pullbacks is again an ultrametric, because the j=0 term separates points. It dominates d₀, so bounded balls are finite and each point is isolated. Shift the index to see nonexpansiveness. This construction is conditional on boundedness; it does not exclude unknown cycles.

If the known cycle is collapsed to one point *, then for any prescribed 0<q<1, a proper q-contractive metric on this quotient exists **if and only if Collatz holds**. Use the same formula with q^(−j) multiplying the jth term, and give * base weight 0. On the other classes the weight remains the integer label. If Collatz holds, each pair of trajectories agrees at * after finite time, and the weighted supremum is finite. The index shift gives the factor q. Conversely the distance to * tends to zero under contraction, and * is isolated in the compatible discrete topology. It must be hit.

## An unconditional seam obstruction

For each k≥1 the shortcut satisfies
```
T^k(2^k−1)=3^k−1,          T^k(2^k)=1.
```
The first word is k odds, the second k evens. Therefore any proper compatible nonexpansive metric must obey
```
d(2^k−1,2^k) ≥ d(3^k−1,1) → ∞.
```
Even uniformly bounded Lipschitz constants for all iterates force the same divergence, up to that fixed constant. In particular adjacent seam distances cannot stay bounded as they do in the [log-height plus Cantor-address chart](https://github.com/eliottcassidy2000/math/blob/ef0160a8af58b2b654faf23b16ece02bf19e271d/research/collatz-marked-smooth-realization-with-bounded-derivatives.md). Any metric bounded above by a fixed affine multiple of its product distance is excluded if required to be proper and nonexpansive. The k=5 seam is 31/32: at time five it reads 242 versus 1, even though their forward tails first meet at 8 with distinct clocks.

The lower/upper rail is exact: under the positive 3x−1 shortcut the pair is (2^k,2^k+1) and the endpoints at time k are (1,3^k+1), since the shifted odd coordinate n−1 multiplies by 3/2. The same metric obstruction applies although that variant has known rival cycles. This separates ruling out escape from ruling out additional cycles. It ties the [marked first-drop boundary](https://github.com/eliottcassidy2000/math/blob/06de830b321191efa362cbce5ce4a11ff5d52c87/research/collatz-split-compactification-survivor-boundary.md) to the asymptotic separation of actual starting pairs, rather than assuming matching parity cylinders are forward-close.

## Ambient obstruction, even without a global Lipschitz bound

Take a locally compact marked realization with a finite periodic orbit and off-mark escaping points arbitrarily close to a point of that orbit. Choose compact neighborhoods of the finitely many periodic points. For any compatible metric there is one positive radius such that the corresponding balls all lie in those neighborhoods. Equicontinuity of the iterates at the marked point would keep a sufficiently nearby off-mark orbit in the union of those neighborhoods forever, contradicting escape. Thus the iterates cannot even be equicontinuous there, much less nonexpansive. This applies to the [faithful analytic half-plane](https://github.com/eliottcassidy2000/abstract-structures/blob/d54916841e2ef9b71e55b1f9f535be378304ac97/concepts/guarded-computation/collatz-analytic-half-plane-and-negative-stable-graph.md), despite the bounded recurrent set lying on a marked subset. The result is orthogonal to [chain recurrence detecting marked escape](https://github.com/eliottcassidy2000/math/blob/1834f728061919abad3f3b9204eca233f203d28e/research/collatz-chain-recurrence-detects-exactly-the-escaping-seeds.md): here it is the prescribed off-mark escape that precludes ambient stability.

The proper marked-metric characterization supplies neither a boundedness proof nor a Collatz proof. It distinguishes viable target metrics from changes of coordinates that cannot work.
