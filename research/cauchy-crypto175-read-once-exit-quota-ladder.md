# Crypto 000175: exact multi-hit tariffs on read-once exit games

Read [README and the weighted game lemma in games.tex](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000175-res-parity-interpolation), including its grade quotas and depth-doubling construction. This note treats only abstract finite game trees and disjoint label sets. No cryptographic application or interpolation attack is attempted.

## Exact quota ladder

Let T be a finite rooted game tree, each internal node either OR (player 1 chooses one child) or AND (player 0 chooses one, so a player-1 strategy includes all children). Each leaf has a pool of distinct labels with nonnegative weights, and the pools are pairwise disjoint. For q≥0 define F_T(q) as the minimum weight of a set H meeting the collective labels of **every** player-1 strategy in at least q labels. Put F(0)=0 and F(q)=∞ beyond its capacity. No cap on strategy size is imposed; this is the unrestricted read-once subproblem of the source's lists.

Then F is discretely convex and its finite slope sequence f_j=F(j)−F(j−1) is calculated exactly by the following two operations:
* leaf: sort its label weights;
* OR: truncate child slope sequences to their shortest length, then sum them pointwise;
* AND: concatenate child slopes and sort.

Proof. At OR every child strategy is eligible, so F_T(q)=Σ F_child(q). At AND a strategy is an independent choice of strategy for each child. Because the pools are disjoint, its minimum intersection count with H is the sum of individual minimum counts. Thus F_T(q)=min_{Σ q_i=q} Σ F_i(q_i). The slope rule follows: pointwise sums preserve monotonic slopes, and min-plus convolution of convex sequences selects the q smallest slopes from their union. In case of ties choose prefixes within each source sequence, always possible. This proves exact optimal sets by carrying labels along each merge. The formula also works for unary nodes or empty label pools by the corresponding capacities.

At quota one, minimal winning-strategy leaf sets and minimal opposing-strategy leaf sets (one label per leaf as an unweighted special case) are blockers of one another. Every opposing strategy intersects each player-1 strategy in exactly one leaf, namely the unique joint play. Conversely if a label set blocks every player-1 strategy, the dual OR/AND recursion constructs an opposing strategy using only those leaves. This duality also follows by induction, since OR and AND exchange when the opponent chooses.

## Homogeneous and weighted consequences

In a complete binary tree with x OR levels and y AND levels, unit leaf labels, the exact ladder is F(q)=2^x q for 0≤q≤2^y, and ∞ thereafter. This follows recursively regardless of the ordering of the two level types. At greatest quota the whole set of 2^(x+y) leaves is necessary; at minimum quota only 2^x are. This gives an exact family where list quota and list length multiply without any grade loss.

With arbitrary weights the slope vector is a full resource spectrum, not just the cheapest exit set. The AND operation is a sorted merge of marginal prices and the OR operation a synchronized sum, so even nonuniform trees can be priced bottom-up without enumerating their exponentially many strategies.

A quick obstruction to extending the formula blindly: two OR child leaves carrying the same unit label have F(1)=1, not 2. The disjoint-label hypothesis is indispensable. Reconvergent DAGs and size-capped strategies in the actual interpolation proof likewise need additional state. Thus this gives an exact base class, not an improved quasipolynomial exponent.

## Archive and peer crosswalk

* [Fractional transport quota asymptotics on a fixed board](https://github.com/eliottcassidy2000/math/commit/84fa8823e921486a1276757b3cbf98cc13a8051a): exact quotas rather than scalar transport cost. Our integer slopes are a different, explicitly tree-separable quota problem.
* [July harmonic series-parallel Smith staircase](https://github.com/eliottcassidy2000/math/commit/624de75a76cd058a0b422ca8679ea5c4d143ddde): two recursive compositions and a duality; here they act on sorted marginal-cost lists rather than on electrical conductance.
* [Read-once ternary majority degree frontier](https://github.com/eliottcassidy2000/math/commit/667528b54dfc846ac2bb9bb83f4bc5f2fa042978): actual tree shape determines the exact tariff only when leaves are distinct. Our OR/AND ladder gives a separate complete read-once invariant, not a majority depth identity.
* Peer [optimal parity read banks and Dirichlet determinant](https://github.com/eliottcassidy2000/math/commit/1963bb60b5eee78b1ffe8e23f0f8685c7a2511e6): exact structural tariffs versus minimum count; our sorted-slope certificate prices all quotas and witnesses the minimizing list.

Replay: all ordered full binary tree shapes up through five leaves, all gate typings, three deterministic positive weight variants, exhaustive subsets of leaves against all strategy sets: 2484 exact quota comparisons. No claims about general Frege interpolation complexity.
