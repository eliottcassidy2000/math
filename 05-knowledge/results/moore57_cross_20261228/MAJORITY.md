# A majority of all quartets, and one common schedule

**PROVED conditional on existence.** At every root of every degree-57 Moore graph, at least **334,894 of the 395,010** quartets $Q$ simultaneously have both properties below.

1. The internal cubic graph has at most 112 hexagons, equivalently the exterior score $\sum_x q_x(Q)$ is at least 1,344.
2. No pair retained on that chart admits a nonconstant seven-label translation quotient on all 52 supplied rows.

More strongly fix **any** comparison triple $A,B,C$. There exists a choice of the [21 Fano quartets](FANO.md) that determines the whole graph by a common set of signed $E_7$ readings, with property 2 on **all 21** and property 1 on **at least 18**. For a uniform injection of the 28 schedule names into the 54 other branches the probability is at least $2477/35139$. The choice may depend on the graph. No independence between different charts is needed.

## Charge excess hexagons to a face

Write $t_T$ for the number of transpositions of the triangle return on a triple $T$. Set $\delta_T=28-t_T$. The return is a derangement, so $2\delta_T$ is the number of sheets not in transpositions. For a quartet containing $T$, let $a(T,Q)$ be the number of its four-class hexagons contributed by comparisons of face $T$ with the other three faces. Each comparison uses the edge common to the two faces. Thus
$$
           \sum_{Q\supset T} a(T,Q)=6\delta_T .
$$
Indeed for each of the three base pairs in $T$ the [inverse-return conservation law](../moore57_tips_20261228/OVERLAP.md) gives row sum 56 with diagonal $2t_T$. The [unsigned observation theorem](UNSIGNED.md) reads exactly these off-diagonal entries from the comparisons, using the third branch of $T$ as center.

Each four-class hexagon is counted at two faces. Each three-class hexagon contributes a transposition on one face. Hence the exact identity
$$
  2(h_Q-112)=\sum_{T\subset Q,\ |T|=3}\left(a(T,Q)-2\delta_T\right).
$$
If $h_Q>112$, charge it to any one face with $a(T,Q)>2\delta_T$. A face with zero deficit can never receive a charge. A face with positive deficit can receive at most two, since three would cost strictly more than $6\delta_T$.

Consequently, even **within any subset of $v$ branches**, at most $2\binom v3$ quartets have $h_Q>112$. This remains true when the orientations or preferred comparison gauges vary between triples because both the transposition counts and inverse agreements are unchanged. For $v=57$ this gives at most 58,520 exceptional counts. Exclude also the at most 1,596 quartets of [the seven-label isolation theorem](ISOLATION.md). Subtraction gives the asserted simultaneous lower bound. The [walk identity](../moore57_tips_20261228/WALKS.md) reads $\sum_x q_x(Q)=2016-6h_Q$.

## Sampling a common comparison schedule

Take $v=54$, excluding $A,B,C$. At most 49,608 of the 316,251 quartets now have high counts. The upper bound 1,596 on the number of Fano deletions still applies. A random injection gives each scheduled quartet a uniform marginal. Let $X$ count the high quartets sampled, $Y$ the Fano deletions. The union bound and the first moment give
$$
 \Pr(X\le3,\ Y=0)
     \ \ge\ 1-\mathbb E X/4-\mathbb E Y
     \ \ge\ 1-\frac{21(49608/4+1596)}{316251}
     =\frac{2477}{35139}.
$$
The probability estimate only uses individual quartet marginals. Thus one can **restrict an existence search** to the standard 21-chart schedule in a suitable naming with these simultaneous conditions. The Fano complement used to name charts has no bearing on whether an individual board admits the intrinsic Fano quotient.

## What remains

The charge proves an upper bound on heavily occupied quartets, not a lower bound contradicting it. For instance the scalar assignment $t_T=28$ everywhere and zero inverse agreements between distinct faces gives $h_Q=112$ everywhere. These numbers satisfy the charging and row-sum identities. They supply neither the ordered pentagon data nor the overlap of all the underlying permutations. Any attempt to force a contradiction by lowering the constant 112 from those scalar identities alone must address this example.

Run `python3 -B check_majority.py | diff -u check_majority.out -` for the [finite arithmetic control](check_majority.out). It checks the incidence sums and charges on every one of 395,010 quartets using nonconstant synthetic inverse agreements with the required row totals. No claim of realization by triangle permutations is made.
