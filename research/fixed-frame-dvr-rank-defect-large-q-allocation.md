# The exact large-residue-field price of fixed-frame rank defects

[Gauss's exact layer law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/456a2547d91d24c68c3fa0b69dbc007a2882fcf1/research/gauss-fixed-residue-smith-lift-exact-layer-rank-law.md) describes ordinary DVR lifts by a uniform rectangular matrix at each residue layer. It implies a sharp all-corank exponent and leading coefficient, not just the probability of success. The integer layer profile is kept fixed while the residue-field size q grows.

At layer t let a_t=r_t−e_t be the number of rows not already supplied by the fixed frame, d_t the available older-column dimension if all earlier rows were independent, and s_t=d_t−a_t the surplus. Write b_t for the *new* row defect, K_t=Σ_(u≤t)b_u for cumulative defect, and k=K_last. The rectangular matrix actually has dimensions a_t by d_t+K_(t−1), and rank a_t−b_t. Hence a profile is feasible exactly when
    0≤b_t≤a_t,             K_t≥−s_t.
Earlier empty or forced layers are included. Indeed the extra condition is exactly that the proposed rank not exceed the available number of older directions; it also implies their actual dimension is nonnegative.

The rank-count formula for a uniform a×d matrix over F_q says its exact-rank probability is q^(-(a-j)(d-j))(1+O(1/q)), with leading coefficient 1 for every feasible j. For example, factor a rank-j matrix through a j-dimensional image and divide by the number of ways to choose its basis. Thus the probability of a particular feasible defect path is q^(-E)(1+O(1/q)), where
    E = Σ_t b_t(s_t+K_t)
      = k²/2 + Σ_t (s_t b_t + b_t²/2).
The second equality comes from expanding successive K_t². In particular earlier rank failures enlarge the older quotient, which changes later ranks, but all this ordering enters the exponent only through the prefix feasibility constraints.

Let E_k be the minimum of this displayed cost over feasible profiles of total k, and N_k the number of minimizers. Then exactly
    Pr(final corank=k) = N_k q^(-E_k) + O(q^(-E_k-1))
for fixed layer data; if there is no feasible profile the probability is zero. There is no cancellation because profiles are disjoint events with positive unit leading coefficients.

## Explicit optimizer and multiplicity in a fillable frame

When s_t≥0 at every layer, there are no additional prefix restrictions. Give layer t the increasing list of slots with prices
    s_t+1/2, s_t+3/2, …, s_t+a_t−1/2.
Then E_k is k²/2 plus the sum of the k smallest prices across all layers. Every optimum is an initial segment of each local list, so this sorted-slot solution is feasible and optimal. If the last selected price is τ, there are H prices strictly below τ, and B equal to τ, then N_k=binom(B,k−H): each layer contains at most one slot of price τ, and all its predecessors are cheaper. In particular corank one first appears at exponent 1+min_{a_t>0}s_t, with leading coefficient the number of active layers attaining this minimum. A high nominal rank does not imply diffuse failure: if the smallest margin is unique, the leading defect localizes to that layer.

Example: three active layers with (a_t,s_t)=(2,0),(1,1),(2,2) have prices 1/2,3/2,3/2,5/2,7/2. At k=2 the exponent is 4 and the leading multiplier is 2: put both defects in layer 1 or one each in layers 1 and 2. At k=3 the exponent is 8 and the leading multiplier is 1.

The source concepts are [integral overlap and same-level gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), [named rank versus coordinate identities](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md), and [persistence beyond a single residue level](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md). This is the distribution of ordinary residue-rank defects, not a Frobenius descent theorem or a bound on arithmetic heights.

## Forced defects: one nested optimizer for all final coranks

The same slot prices work with negative layer surplus. Put Q_t=max(0,−s_t). Scan levels in order. Insert their slots into a common unused pool, and whenever the number already taken is below Q_t, take the cheapest currently unused prefix slots until that quota is met. If the pool is insufficient the profile has no feasible path. Once all quotas hold, keep taking the cheapest unused slots to reach any chosen k. The initial forced part is independent of k; its size is max_t Q_t. An affordable total satisfies max_t Q_t≤k≤Σ_t a_t, provided each prefix has at least Q_t slots.

Here is the exchange proof. Maintain an optimum containing the slots already taken. On selecting the next cheapest slot in a required prefix, if it is absent from the optimum, replace any not-yet-taken optimum slot in the same prefix. One exists because the optimum meets the current quota and the taken set is still below it. All previous quotas remain satisfied by the taken set itself, and all current and later quotas contain both exchanged slots. The cost does not increase. After all quotas, any unused slots may be exchanged freely while keeping the forced set. Within each same-level list strict increase in prices ensures no selected slot skips a cheaper predecessor in that list, so the slot subsets do encode actual defect profiles. This gives a simultaneous exact optimizer for every attainable final corank and makes the exponent sequence discretely convex beyond the forced minimum. The simple binomial leading multiplicity above is stated only for fillable frames; with forced quotas, equal-price exchanges can be restricted by their named prefix.
