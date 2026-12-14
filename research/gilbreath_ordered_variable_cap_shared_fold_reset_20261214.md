# A changing cap on shared Gilbreath folds has an exact ordered budget

**Scope.** This is an exact universal reset theorem for a selectable cap schedule, and a necessary test for the actual shared suffix of a pair of prime-gap packets. It does not say the prime array supplies the optimal drivers, or prove Gilbreath.

Start from the possible height set I_d={d mod 2,d mod 2+2,…,d}. A nonnegative integer driver e replaces each height h by |h−e|. At time i select e_i≤C_i for arbitrary prescribed integer caps C_i≥0. This extends [Weil's constant-cap theorem](https://github.com/eliottcassidy2000/math/commit/02a185ea13da9ec76f3b5d90a90f6690acc79f5a) and the [matched-prefix universal interval](https://github.com/eliottcassidy2000/abstract-structures/commit/68d3aa20da2ceb4329323fbdf82e0caf42173752).

## Forward and backward formulas

Write G_C(b)=max(b−C,floor(b/2)). The minimum possible number of surviving heights is floor(b_r/2)+1, where b_0=d and b_i=G_(C_i)(b_(i−1)). A greedy selector attains it: while there are at least two heights, choose the midpoint of the current endpoints, clipped at C_i. With C_i=0 use e=0. Once the result is a singleton it remains one regardless of future choices. The forward formula tracks an optimal collapsed interval until that time, not necessarily its singleton's actual height thereafter.

For a proof that shifts cannot improve the greedy schedule, normalize any step-two interval [l,u]_2 by subtracting the even part of l. Its normalized upper endpoint is b=u−l+(l mod 2). An interior driver e is the same fold on the normalized interval with driver e' = e−l+(l mod 2)≤C. The exact image again starts at its parity and its upper endpoint is at least G_C(b): the upper tail is at least b−C, and half the span between the endpoints is floor(b/2). The clipped midpoint attains this bound on the anchored interval I_b. An exterior driver preserves cardinality, so it can lower the normalized upper endpoint by at most one (it can change parity); for C≥1 and b≥1, G_C(b)≤b−1. If C=0 the map is the identity. Thus every actual interval has normalized upper endpoint at least the greedy lower bound at each step by monotonicity of G_C. This handles strategies that deliberately move the entire interval above the origin. A singleton case is automatic for the count: once the optimal b≤1, no count can improve further.

For real suffix certificates it is convenient to run backwards. Set x=2 and, reading caps in reverse time, update x←min(2x,x+C). The greatest deficit that **can** reset is x−1. Indeed the terminal normalized threshold is 1, and G_C(b)≤k iff b≤min(2k+1,k+C); set x=k+1. For a physical suffix with drivers e_i, choose C_i=e_i if no better cap information is known. Failure of this optimistic bound rejects a universal reset. Passing does not certify the actual drivers, which must still be replayed in order.

The resulting full family of ordered necessary inequalities, jointly sufficient for selectable caps, is
```
d+1 ≤ 2^(|J|+1) + Σ_(i∉J) 2^(# {j∈J : j<i}) C_i
for every J ⊆ {1,…,r}.
```
The empty set test is d≤1+ΣC_i and the full set test is d≤2^(r+1)−1. Intermediate sets capture precisely the extra time-order restriction. Expanding the reverse composition into its minimum of affine maps proves the formula; it need not be enumerated to check it.

## Order matters, even at fixed cap histogram

If the multiset is given but its order is up to us, put the largest caps first in forward time. This maximizes the resettable deficit; the opposite order minimizes it. For F_C(x)=x+min(C,x) and C≥D≥0, F_C(F_D(x))≥F_D(F_C(x)). If x≥D, the D-step adds D on either side while doing it first enlarges the input to min(C,·). If x<D both first steps double x and the second increments compare directly. Swap adjacent caps and use monotonicity.

For caps (7,2) the maximal resettable deficit is 7, versus 5 for caps (2,7), although both simple length and sum bounds permit 7. More dramatically, take r caps 1 and r copies of a huge cap M≥(r+2)2^r. Large-first gives d_max=(r+2)2^r−1; small-first gives 2^(r+1)+r−1. The ratio grows linearly in r. Thus a suffix summary retaining only its height histogram or total charge can lose an unbounded factor even in the optimistic selectable-cap model.

## Checks and archive links

An exhaustive finite replay propagated height sets for all d=0,…,35 and all cap words of length at most four on 0,…,5: 55,980 checks of the exact minimum survivor count and reverse threshold. A further 41,600 checks of the adjacent swap covered x=1,…,128, 0≤D≤C≤24. These tests backstop the argument, not the prime input assumption.

- [Tournament two-owner obstruction](https://github.com/eliottcassidy2000/math/commit/71a34deedd8be93dae1706556f6c291c02039aaa): a local product-plus-min bound fails; that helps explain why one needs all intermediate time constraints, not a single charge.
- [Signed square-sum midpoints](https://github.com/eliottcassidy2000/math/commit/38b9cb89a27fa115bea9e644315d87bac0da265c): a separate use of a reflection with retained parity; it motivated compressing an interval by its even offset, not dropping parity.
- [Ogg-prime midpoint chambers](https://github.com/eliottcassidy2000/math/commit/14f8b9802d1648bfbc03b04a57c6045a8f1c9f87): a finite projection records which marked residue chambers are actually addressed. Analogously a cap mask only narrows possibilities, it does not supply an actual consecutive-prime witness.

Next: compute upper bounds on each physical shared driver from the local prime-gap/Pascal data without replaying the whole suffix, then ask which interior subsets of fold times decide the optimistic bound before the ordinary endpoint test is run.
