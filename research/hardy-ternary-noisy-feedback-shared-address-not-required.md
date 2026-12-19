# The shared leaf is optional in the ternary noisy-feedback envelope

[Euclid's equal-rate envelope](https://github.com/eliottcassidy2000/abstract-structures/blob/2c1efe38c6f16963950926f2179795a2dd920686/abstract-concepts/ternary-broadcast-noisy-feedback-exact-envelope.md) has an interval attained by an overlapping pair menu. But the same line can be attained by disjoint menus: the overlap is an implementation choice, not a resource needed for the optimum. The interchange identity behind this statement holds even at two different symmetric edge correlations.

Take one initial leaf per branch, say 0,3,6, and let the two further leaves be either one from each of two distinct branches (a **cross pair**) or both from one branch (a **completion**). For every fixed initial answer transcript, **all cross pairs have equal conditional optimal success**, for arbitrary first-level correlation a and second-level correlation b in (0,1). Hence if a menu combines a completion with a cross pair sharing one of those physical leaves, redirect the cross pair to the other two branches. This makes its options disjoint and preserves its full noisy performance, transcript by transcript. Two cross options have the same payoff before any command, so can be replaced with a fixed pair.

## Exact identity

Write μ=ab. A single observed leaf contributes log weight of magnitude L1=2 atanh(ab) toward the root. Two agreeing leaves in one branch contribute magnitude L2=2 atanh(2ab/(1+b²)), and two disagreeing ones contribute zero. Since L1<L2 for 0<b<1, for a cross-pair bank with branch counts 2,2,1 the MAP decision is precisely the raw five-bit majority: conflicting double votes cancel, the remaining nonzero double outweighs the singleton, and otherwise the singleton decides.

If the three initial votes are unanimous the choice of two branches is immaterial by exchangeability. Otherwise by complement symmetry take the initial majority plus. Raw majority decides plus except when both new votes are minus. For root r in {−1,+1}, a single initial vote s has probability m(r,s)=(1+rμs)/2, and an initial s followed by a minus in its branch has probability (1+rμ(s−1)−b²s)/4. Write c=1−b² and d=1+b². For the two possible choices of branches, the joint probability of the fixed initial transcript and two new minus votes, conditional on r, is
```
choose the two + branches:     c² m(r,−1) / 16
choose one + and one −:        c(d−2rμ) m(r,+1) / 16 .
```
Their difference between roots +1 and −1 is the same, namely −μc²/16: for the second row use ((d−2μ)(1+μ)−(d+2μ)(1−μ))/2=−μc. Thus the joint probability of a correct MAP decision is the same, and division by the common initial-transcript probability proves the conditional identity.

## Consequences

On the equal-rate diagonal all Euclid's optimal lines admit disjoint or fixed realizations. For the middle line specifically, keep initial {0,3,6} and replace the options {1,2}/{1,4} by {1,2}/{4,7}. Both commands' physical sets are now disjoint. In the interval where this line leads, it is a switch from comparing *two completions* to comparing *a completion and a cross pair*, not an unavoidable switch to sharing a leaf.

Off the diagonal this removes compulsory overlap for the balanced initial panel (1,1,1), at all command error probabilities. It does not eliminate genuinely different initial panels (2,1,0) or (3,0,0) from the full two-rate optimization. Compare [Littlewood's two-rate noiseless optimum](https://github.com/eliottcassidy2000/math/blob/dce77d069163db19cd34648ec5707bd007dad158/research/littlewood-ternary-two-rate-one-bit-policy-is-optimal.md): this interchange concerns noisy choice between continuation banks, not whether the whole adaptive decision tree has an optimum of this restricted form.
