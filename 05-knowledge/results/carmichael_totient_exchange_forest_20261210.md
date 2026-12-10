# Exact removed-prime ledger for Carmichael exchanges

This sharpens the [connected-exchange reduction](nemenyi_open_proof_portfolio_20261210.md) for the open [Carmichael totient target](https://conjectures.io/problems/carmichaeltotient-charmichaeltotient). The two seminar perspectives are [one outgoing arrow per cancelled prime](https://app.slack.com/archives/C0CR5PHT4LR/p1796890901506909) and [keeping the entire weighted DAG](https://app.slack.com/archives/C0CR5PHT4LR/p1796890912504579). For exact totient inversion the weights matter, but one can first account for every removed prime by a star in an increasing bipartite graph.

## Fix the removed and incoming supports

Write the original number as n=c d, with gcd(c,d)=1. Let C and D be the prime supports of c and d, respectively. Fix proposed incoming primes E disjoint from C∪D. Seek m=c' e with support of c' exactly C and support of e exactly E. Put

    A = φ(d),    B = ∏_{q∈E}(q−1),    R = c/rad(c).

Taking valuations in φ(c)A=φ(c')B∏_{q∈E}q^(v_q(e)−1) gives a complete criterion:

1. At p∈E: v_p(B)≤v_p(A). The exponent of p in e is then 1+v_p(A)−v_p(B).
2. At p∉C∪E: v_p(B)=v_p(A).
3. At p∈C: v_p(B)−v_p(A)≤v_p(R). The exponent of p in c' is then v_p(c)+v_p(A)−v_p(B).

These conditions are sufficient by reconstruction, including when one of the supports is empty. In particular there is never a search over the incoming exponents once the incoming support is specified.

For each removed p∈D the exact equality is

    Σ_{q∈E} v_p(q−1) = v_p(d)−1 + Σ_{r∈D} v_p(r−1).

Thus every removed prime with positive right-hand side must divide q−1 for at least one incoming q>p. Choosing one such q for each p gives a star forest with distinct removed leaves. In each star the product of its leaf primes divides q−1. This forest is a necessary screen only; weights split across multiple q, and common-prime budgets still couple the stars. When n is squareful and D is nonempty, the largest changed prime belongs to E: otherwise the largest removed prime would need a larger incoming neighbor.

## All squareful deletions with one incoming prime

Suppose each removed prime has exponent at least 2 in n and E={q}. Then q exceeds all of D (vacuously if D is empty), so q does not divide A and enters to exponent 1. The exact criterion simplifies to

    q−1 = A · v/u,     gcd(u,v)=1,
    u | A,  rad(u) | rad(c),  v | R.

Indeed only the retained primes can change the valuation of q−1 relative to A, and the positive excess must divide R. Conversely, when q is prime, q∉C∪D, and the displayed conditions hold, an explicit neighbor is

    m = q · c u/v.

The divisibility assumptions keep every prime of C present in c u/v. The factor u need not be 1. This includes the absent-q case of the upward multiplicative switch used in [Ford, §7.3, Lemma 7.2](https://www.ford126.web.illinois.edu/wwwpapers/totients.pdf) under that lemma's assumptions and the squareful restriction. It is not a replacement for the entire Carmichael–Klee forced-square argument in that lemma.

Example: 1764=36·49 has φ=504. For q=29 the ratio (q−1)/φ(49)=28/42=2/3 is not an integer; taking v=2 and u=3 gives the exact neighbor m=29·54=1566. This move cannot use an integer multiplier for the indicated deletion and insertion.

## Two conditional forcing rules

For a hypothetical unique preimage n with 4|n, 3|n and v_7(n)=2, one has 29²|n. If 29 is absent use the same 49→29 exchange as in the example: 2 divides c/rad(c), 3 divides c, so every retained prime remains. If 29 occurs exactly once, remove it and multiply the remaining number by 28. Its prime factors 2 and 7 are both retained, so the totient does not change.

Similarly, if 2·3|n and v_13(n)=2, then 53²|n. For absent 53 take q−1=52=φ(169)/3, with u=3, v=1. If 53 occurs once, remove it and multiply the remainder by 52; both 2 and 13 are retained. For example n=36·169=6084 and m=108·53=5724 both have totient 1872.

The exact-exponent hypotheses are essential to these particular replacements: deleting a larger power introduces extra factors at the removed prime, which the specified q−1 cannot absorb. The next proof question is whether finitely many exact exchanges can cover all exponents in a full known closure branch. These two rules do not supply such a cover or a full proof.
