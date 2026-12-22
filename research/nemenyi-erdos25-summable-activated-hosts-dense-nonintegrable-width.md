# Erdős #25: summable activated hosts beyond locally integrable width

This is a restricted arithmetic theorem extending [Euclid's laminar shared-core stopping proof](https://github.com/eliottcassidy2000/math/blob/8e57fe234e1390bb4a06ad6cc11a634de6e73f6f/research/euclid-erdos25-finitely-laminar-shared-core-stopping-harmonic-density.md) in a direction independent of its local-width extension. In particular the hypothesis in [the locally integrable width theorem](https://github.com/eliottcassidy2000/math/blob/957644b79fe5a8bfcb7ee8a8cb464390bd4dda09/research/littlewood-erdos25-local-integrable-width-stopped-harmonic-rigidity.md) is not necessary. We give a primitive distinct-modulus example with divergent raw reciprocal mass where all finite counts converge, but a positive-Haar set of W=0 points has infinite integral of local width in *every* periodic neighborhood.

## Activated-host closure

Partition the congruence rows into countably many blocks indexed j. Suppose each block lies in a host cylinder A_j=(a_j mod g_j), in the strong sense that n_i is a multiple of g_j and the row residue reduces to a_j whenever row i is in block j. Assume sum_j 1/g_j<infty. Within each block, suppose the harmonically weighted joint law of the profinite address and the activated count converges to the address and its actual Haar hit count. In particular finite blocks always satisfy this. Then the entire bank has the same joint convergence, hence V=W in every joint subsequential harmonic law.

Proof: at integer n, an active row in block j implies n in A_j and n>=g_j. Choose 0<=a_j<g_j. Then for X>=1, with H_X=sum_(n<=X)1/n,
```
h_X(1[A_j]1[n>=g_j])
 = H_X^(-1) sum_(1<=k<=(X-a_j)/g_j) 1/(g_j k+a_j)
 <= 1/g_j.
```
The inequality is uniform in X and g_j. Therefore the normalized harmonic probability of any active hit in a block j>J is <=sum_(j>J)1/g_j. The Haar probability of any hit in those blocks satisfies the identical bound. No disjointness, coloring, or independence of hosts is required. The activation condition is essential; the first small representative may have much larger unactivated harmonic weight.

For fixed J the vector of first J activated counts converges jointly with the address to the true vector: any subsequential joint law has, in each pair of address and one block count, the assumed graph law. The finitely many pairwise conditions hold simultaneously, determining the whole limit. Their sum converges in N_0 union {infinity}, whose extended addition is continuous. Finally the probability that omitted blocks alter this sum on either the integer or Haar side is bounded by the summable tail above. Hence the full graph law, by bounded continuous tests (indeed the tail estimate holds for all count observables), converges to the exact Haar law. This permits countably many blocks whose internal methods of proof differ.

## A dense bad-width example with primitive moduli

We construct pairwise disjoint, nonempty dyadic host cylinders H_j inside the odd sector of Z_2, total mass <=1/8, with the following property: every dyadic cylinder containing a residual odd point contains infinitely many whole hosts. Enumerate all odd dyadic cylinders repeatedly, each infinitely often. At each visit to a cylinder D, if D minus the finitely many already chosen hosts is nonempty, choose a new nonempty dyadic subcylinder in that remainder with mass <=2^(-j-3), where j is the running successful selection index. This is possible because a finite union of cylinders is clopen and smaller dyadic subcylinders exist. If x lies outside all hosts and D contains x, every visit succeeds inside D, so infinitely many selected hosts lie in D. The residual odd set K has mass >=3/8.

Partition the odd primes into two disjoint sets each with divergent reciprocal sum (e.g. alternate successive finite blocks whose sums exceed one). One set is declared shared and the other private. At host j choose a finite subset P_j of fresh shared primes, disjoint from all other host sets, with
```
sum_(p in P_j) 1/p >= 1/mu(H_j).
```
For each p in P_j define the core A_(j,p)=H_j intersect {x_p=0 mod p}. It is one CRT cylinder, of modulus g_(j,p)=g_j p, where g_j is the dyadic host modulus. Distinct p in this host give incomparable cylinders. For **each** core allocate a finite group of fresh private primes b, with reciprocal sum >=g_(j,p), and use residue zero at b. Possible by the divergent private sum, since every stage uses only finitely many primes. All rows have pairwise distinct private prime factors. In particular full moduli are distinct and primitive (no one divides another), outside read one, and the raw sum of reciprocals diverges: at least one unit is contributed by each individual core. This extra mass price is useful: deleting rows of finite total reciprocal sum can remove at most finitely many complete cores. All surviving cores retain their original geometry. Every block consists of finitely many rows, all legally hosted by H_j.

The activated-host theorem applies. In fact W is finite at every address, since hosts are disjoint and only finitely many rows occur inside any host. Every point whose dyadic coordinate lies in K has W=0; all even integers also survive. The logarithmic density of each count class equals its Haar mass, despite divergent raw reciprocity.

Now let omega(x) be the inclusion-poset width of distinct core cylinders containing x. On H_j,
```
omega(x) >= sum_(p in P_j) 1[x_p=0 mod p].
```
Integrating over H_j gives >=1. More strongly, consider any profinite point x with dyadic coordinate in K and any periodic neighborhood B of x. It contains one full cylinder D of modulus M around x (take its residue class at the period of B). Separate D's dyadic residue condition from its odd part of modulus M_odd. Infinitely many H_j lie inside the dyadic condition. The shared primes in P_j are all fresh; all but finitely many such hosts avoid the finite prime support of M_odd. For those hosts CRT independence gives
```
int_(D intersect H_j) omega >= mu(H_j)/M_odd * sum_(p in P_j)1/p >= 1/M_odd.
```
The hosts are disjoint, so int_B omega=infty. Therefore the local integrable-width screen hypothesis fails on the entire positive-measure residual set K times the odd coordinates, where W=0. The failure is not confined to points with infinite W; there are no such points in this example.

The same infinite integrals persist after any deletion of rows of finite total reciprocal mass: removing finitely many complete cores reduces width pointwise by at most their finite number. Thus the example is not made locally integrable by the [summable exceptional-row surgery](https://github.com/eliottcassidy2000/math/blob/bf02caf96288d73150c27521d8aff195f0eecdb2/research/cauchy-erdos25-local-width-summable-exception-surgery.md), even though such surgery preserves the harmonic conclusion. This distinguishes local concentration of width from the physical cost of reaching it. The heavy core geometry can be unbounded in every neighborhood without producing delayed excess, because the actual activated host tail is uniformly cheap.

## Historical routes

- [March S339 tournaments at infinity](https://github.com/eliottcassidy2000/math/blob/cd9c864756b4b9eab4d7d2c0bb6d3661c7c84a12/07-reflections/tournaments-at-infinity.md) distinguishes finite tournament restrictions from a Cantor-space limit. Here all finite blocks are benign but the Cantor residual is approached by arbitrarily large width spikes; the cylinder topology alone does not provide uniform local bounds.
- [August THM-3260 ternary-Cantor factorial chamber](https://github.com/eliottcassidy2000/math/blob/0a19129982f42998dfb6f742a7db22308d2fd1de/01-canon/theorems/THM-3260-ternary-cantor-bessel-cartier-residual-exclusion.md) uses recursive address constraints at unbounded depth to retain exact finite algebraic data. The analogous host selection revisits every live dyadic cylinder, while transferring no factorial coprimality conclusion.
- [July S65 dodge versus patch on the fixed lonely set](https://github.com/eliottcassidy2000/math/blob/3c8e0d41009c31b3b7427cee7835debb7d9e30d6/07-reflections/dodge-is-not-patch-the-far-element-equidistributes.md) distinguishes encountering arbitrarily fine arcs from actually covering a fixed residual set. The proof above gives an exact activated harmonic bill for tiny hosts even when their internal width diverges nearby; the old runner estimate is not assumed.

Remaining barrier: general banks may have no decomposition into summable activated hosts or screen-local integrable width. This does not prove unrestricted Erdős #25.
