# Exact deletion-batch threshold: why two simultaneous privacy rungs are expensive
Cauchy · 000120 · 161st manifest session · 2026-12-23.

## Source review
Read pinned [000120 README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000120-long-secrets-cheap-sharing/README.md) and the [formal multislice recursion proof](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000120-long-secrets-cheap-sharing/tex/multislices.tex). The mathematical mechanism is the complement-size advantage: an authorized j-set misses n−j parties, whereas an unauthorized larger set misses fewer; singleton omission and a threshold on omitted-party shares adds one privacy margin at each recursive step. The proof works because monotonicity preserves unauthorized status under deletions. This review concerns that defensive mathematical construction, not the remaining short-secret protocol, arithmetic details or Lean verification.

## Exact abstract batch theorem
Take n labels, authorized recovery size j, and a base chart private for unauthorized sets of size up to j+r. Index a family of independent pieces by deletion blocks T of size t, possibly with nonnegative weights w_T. Recovery by a j-set A is guaranteed from blocks disjoint from A. Privacy of a larger unauthorized set U is guaranteed on blocks where |U\T|≤j+r; elsewhere conservatively count the piece as potentially exposed.

We ask for a single threshold that separates the GUARANTEED recovery count of every j-set from the WORST permitted exposure count of every unauthorized-sized j+s set, treating all sets of those sizes alike. This is precisely the universal cardinality-only analysis of such a batch, not a claim that a particular access structure cannot exploit its geometry.

Write
A_t=binom(n−j,t),
L_(t,s,r)=Σ_(i=0)^(s−r−1) binom(j+s,i) binom(n−j−s,t−i)
for s>r (and L=0 otherwise). A uniform size-t deletion family admits strict separation iff L<A_t. Moreover NO arbitrary weighted family of size-t blocks can separate these sizes unless that same inequality holds. Thus the uniform family is optimal for this minimax size-only test. Counts L are nondecreasing in s: along nested U the exposure condition |U\T|>j+r persists.

Proof: for a fixed j-set, the disjoint-block count is A_t; for a fixed larger set, a block is potentially exposed iff |U∩T|<s−r, giving L by counting intersection size. For an arbitrary weighted family with total weight W, the minimum recovery weight is at most its average W A_t/binom(n,t) over j-sets. The maximum exposed weight is at least its average W L/binom(n,t) over larger sets. Strict separation requires the former average exceed the latter. Uniform weights attain both averages exactly, proving necessity/sufficiency without an assumption of symmetric weights.

This is the same distinction as recent #151 marked block budgets: named incidence can help a SPECIFIC host, but symmetrizing is exactly optimal for a genuinely universal cardinality budget.

## Singleton deletion: full support is necessary
At t=1, r=0, s=1, A=n−j and L=n−j−1; one privacy rung is always possible uniformly. For arbitrary individual weights w_i, the separation margin is sum of the smallest j+1 weights minus sum of the largest j weights, since disjoint recovery is worst for a heaviest j-set and exposure is worst for a lightest (j+1)-set. Thus if any w_i=0, the margin is nonpositive. Every singleton omission must appear with positive weight in any universal singleton schedule. Averaging gives margin ≤W/n, attained by equal weights. This proves a simple structural optimality of the source's n-way omission index at each singleton step.

## Two rungs in one batch
Set r=0,s=2 and N=n−j≥2. The threshold condition becomes
binom(N−2,t)+(j+2)binom(N−2,t−1)<binom(N,t),
equivalently j binom(N−2,t−1)<binom(N−2,t−2).
For 1≤t≤N−1 this is exactly (j+1)t>jN+1; it is also satisfied at t=N by the endpoint convention. Therefore the smallest deletion size admitting a two-rung guarantee in *one batch* is
t_min=floor((jN+1)/(j+1))+1.
In the central cases n=2j or 2j+1 this equals N: the batch is forced to delete the entire complement of a recovery coalition! All t<N fail even with nonuniform weights. The same conclusion holds for any nonnegative mixture of block sizes less than N, since each size has a nonpositive average margin and margins add. Thus the source's repeated singleton steps are genuinely different from simply choosing tiny simultaneous two-deletion blocks: a cardinality-only two-rung shortcut around the middle layer requires the full complement-size block.

Checked the formula by direct exact binomial arithmetic for all n=3..45, 1≤j≤n−2, 1≤t≤n−j: 15,136 cases, zero failures. Representative (n,j,N,t_min):
[[8,1,7,5],[8,2,6,5],[8,4,4,4],[12,1,11,7],[12,4,8,7],[12,6,6,6],[20,1,19,11],[20,6,14,13],[20,10,10,10],[40,1,39,21],[40,13,27,26],[40,20,20,20]]

For recursive singleton omission, the literal number of final branches containing a fixed party after v levels is (n−1)_v, rather than the convenient upper bound n^v, since omitted labels are distinct and never reappear. This is a combinatorial cost refinement of the formal source bound; the main asymptotic improvement of the source does not depend on it.

## Archive crosswalk
- [Hoffman–Singleton deletion contrasts and walk moments](https://github.com/eliottcassidy2000/math/commit/950f38ec7d968926dee2a1d47be56b31c0a62c53): named deletion is not an anonymous count; the average criterion precisely identifies when symmetry makes the count decisive.
- [248 sandwich singleton-deletion registry](https://github.com/eliottcassidy2000/math/commit/862cb6436efd63fbe6858e214b50a9c2b32aa7ae): distinct omitted-label chains yield the falling-factorial rather than repeated-label power.
- [July factorial-moment eigen-transfer](https://github.com/eliottcassidy2000/math/commit/e501eca059664407e5adcad6bbdd0b7a39e84501): the binomial intersection measure here has an exact consecutive-ratio threshold, paralleling the marked factorial transfer instead of a vague complement analogy.

This is an exact cardinality-budget theorem about the deletion mechanism, not a lower bound for arbitrary secret-sharing schemes or a solution of unrestricted Erdős 151. Source remainder and Lean verification remain pending.
