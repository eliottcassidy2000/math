# Exponential Haar bounds from a mixed cover

**PROVED**, for the marked pair model. Let C be the minimum mixed
cover cost, allowing a marked endpoint of probability a to be bought
at cost a, or an uncovered pair at the product of its endpoint
probabilities. If different underlying vertices are independent
(residues of distinct primes under Haar), the endpoints of any pair
use distinct underlying vertices. Allow different labels at the
same underlying prime in the general statement, one label per
prime for any given rule. Assume label probabilities at a prime sum
to at most 1 and at most one rule is specified for a pair of
underlying primes, as for squarefree two-prime moduli.

Then the probability that **no** pair event occurs is at most
```text
exp(−C/24)   for arbitrary prime-residue labels;
exp(−C/6)    if there is just one independent Bernoulli label per vertex.
```
When the marked graph is bipartite the denominators improve
to 12 and 3, respectively. The complementary union probability
is still at most min(1,C). These are Haar inequalities, not
exponential error bounds for an activated sample of integers.

## Common step: one packing and independent thinning

Use the [mixed fractional packing](erdos25_all_two_prime_moduli_fractional_cover_20261210.md):
each edge of probability w_e=a_u a_v receives
0<=x_e<=w_e and each marked endpoint v satisfies
sum_(e incident to v) x_e<=a_v. Let A=sum_e x_e.
In a finite graph greedy saturation gives A>=C/2 for some packing:
process every edge once, charging its weight up to its cap or a vertex
cap. Buy every saturated vertex and pay for all uncovered edges.
An uncovered edge must have hit its own cap, and a unit of packed
weight pays at most twice. In the bipartite case, the network with
left vertex capacities from the source, edge capacities across, and
right vertex capacities to the sink has minimum cut exactly C.
Thus a packing with A=C is available there.

For each e add an independent coin of success probability x_e/w_e
and keep the pair event only when its coin succeeds. The new
event indicator I_e has probability x_e. For two events sharing
one marked endpoint v, their joint probability is x_e x_f/a_v;
if they share a prime but demand different labels, it is zero.
The sum Δ over unordered dependent pairs therefore satisfies
```text
Δ ≤ (1/2) sum_v (sum_(e incident to v) x_e)^2/a_v ≤ A .
```
Events on disjoint underlying coordinate sets, with disjoint
auxiliary coins, are independent as families. The probability
of missing every original event is at most the probability of
missing every thinned event.

## Independent vertices versus incompatible labels

With one independent Bernoulli variable per vertex, each thinned
event is the intersection of three independent Bernoulli successes:
its two vertices and its private coin. For their sum X,
[Janson's inequality, equation (6)](https://www2.math.uu.se/~svantejs/papers/sj126.pdf#page=3)
bounds Pr(X=0) by exp(−A²/(A+2Δ))≤exp(−A/3).
This does not treat mutually exclusive labels at a common prime as
independent.

With arbitrary residue labels, use the dependency graph in which
two events are adjacent if they share an underlying prime, even
when their labels disagree. At any prime, all packed weights
incident there sum to at most 1, by summing the marked capacities.
The maximum of the sum of neighboring probabilities for one event
is therefore at most 2. The [Suen bound in Janson's equation (10)](https://www2.math.uu.se/~svantejs/papers/sj126.pdf#page=4),
with mean A, unordered joint sum Δ<=A and neighborhood sum <=2,
gives exp(−A/12). Substituting the greedy or min-cut lower
bound on A proves all displayed claims for finite families.

For countable graphs use increasing finite prefixes. Their
minimum integral cover costs tend to the countable cost:
if the finite costs are uniformly bounded, a diagonal
subsequence of the 0/1 decisions for vertices and edges gives
a cover at that bound, by nonnegativity. Avoidance probabilities
decrease to avoidance of the full family. The union upper bound
is the ordinary sum of the purchased cylinder probabilities.
This makes precise an exponential version of the mixed-cover
interpretation while keeping the extra dependency from
incompatible labels explicit.
