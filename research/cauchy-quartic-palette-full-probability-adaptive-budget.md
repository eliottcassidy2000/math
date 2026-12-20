# Full-probability quartic palette queries have an exact adaptive partition budget

[The quartic census](https://github.com/eliottcassidy2000/math/commit/7f2720e8e01e477be407ed960c4b00dcccece893) has M=(p−1)/2 ordinary classes and one harmonic class. [Neményi's exact excess-bit tradeoff](https://github.com/eliottcassidy2000/math/commit/e50245b7acb6540f043e01680117af69919673ba) counts binary membership queries. [Hadamard independently derived the full-probability one-query partition budget](https://github.com/eliottcassidy2000/math/commit/3da68c946c780444eea802e5558aca83d0069abf). Here the exact probability can give many outcomes at each node: a two-state recurrence solves the **entire adaptive decision-tree problem** at any generator cap.

At p=31, an exact probability query with 64 generators distinguishes all sixteen classes in three adaptive queries; two cannot suffice. With 128 generators two suffice. In this model eight and sixteen still need fifteen and eight queries respectively. These are exact-probability oracles, not sample-complexity claims.

## Why partitions are the complete response alphabet

A two-relator query on g generators has a generic principal Pfaffian of degree at most floor(g/2). At a quartic root where rank drops by 2e, the Pfaffian vanishes to order at least e: a constant congruence basis makes at least 2e rows and columns of its selected block zero there, and every matching term uses at least e of the vanishing entries. Thus each irreducible quartic factor contributes a part e to its class's partition, and the sum of the partition weights across classes is at most B=floor(g/8). Conversely, use a direct sum of companion pencils, repeating the block of each selected irreducible quartic e times. This attains every assignment of partitions within the budget, with one distinct polynomial per part.

In the Fourier sum, a partition (e_i) contributes a common scalar times Σ_i (X^(e_i)−1), X=p^(2D), and the harmonic class gives twice this. Indeed precisely two roots per quartic are sampled in the ordinary class and four in the harmonic class. Recover the multiplicity sum by reduction modulo X and then the individual multiplicities as base-X digits: the finite polynomial supplies, even after harmonic doubling, are less than X. So two ordinary classes give the same outcome exactly when their partitions agree; a harmonic partition P gives the same response as the ordinary partition obtained by doubling every part's multiplicity. This doubled partition has weight 2|P|, not a doubling of the parts themselves.

The finite supplies do not constrain the recurrence: each class offers at least p(p²−1)/4 polynomials. Caps greater than M(M+1)/2 may be truncated there, since one query already distinguishes all types using ordinary singleton-part partitions of weights 1 to M, leaving harmonic at baseline. At smaller caps every partition length is at most the cap and therefore below the supply.

## Exact capacity recurrence

Let C_t be the maximum number of ordinary candidates identifiable in at most t further queries, and H_t the maximum number of ordinary candidates identifiable **together with the harmonic candidate**. Truncate both at M. Start C_0=1, H_0=0. Write P(w) for the integer partition number.

Given a nonnegative budget L and a baseline positive-outcome capacity C, let buy(L,C) be the most unit candidates that can be purchased by taking items cheapest first, with C·P(w) items of cost w for each w≥1. Define buy_a(L,C,H) similarly, except at weight 2a change that total availability by H−C. This adjustment affects only one response, the doubled harmonic partition of weight 2a. All capacities below are for ordinary candidates.

The recurrence, before truncation at M, is

    C_t = C_(t−1) + buy(B,C_(t−1));
    H_t = max(
      H_(t−1) + buy(B,C_(t−1)),
      max_(1<=a<=B) [ C_(t−1) + buy_a(B−a,C_(t−1),H_(t−1)) ]
    ).

For ordinary-only candidates the zero outcome costs no weight and has room for C_(t−1); any distinct positive partition label gives another such child. Each member of its child pays that partition's weight in the same query. With harmonic present there are two possibilities: zero signal, so it occupies the baseline child with room for H_(t−1) ordinary candidates there; or a positive weight-a signal, costing a first, leaving the ordinary baseline capacity unchanged but altering the capacity of its doubled-partition response. The weights are costs per candidate, so cheapest-first filling is exactly optimal. Conversely assign enough distinct quartic factors by the block construction, then use inductive strategies independently in each child. This proves necessity and sufficiency for arbitrary adaptive queries. At t=1 the identity is the one-query partition threshold: if v_M is the M-th nonempty partition weight and T_(M−1) the sum of the preceding weights, the minimum cap is B=T_(M−1)+ceil(v_M/2).

Integer recurrence (returns [depth, C, H]):
```js
function costs(M,B){
let p=Array(B+1).fill(0n);p[0]=1n;for(let w=1;w<=B;w++)for(let j=w;j<=B;j++)p[j]+=p[j-w];
function buy(cost, cap, limit, specialW=-1, specialCap=0){let n=0;for(let w=1;w<=cost&&n<limit;w++){let c=BigInt(cap)*p[w]+BigInt(w===specialW?specialCap-cap:0),k=Math.min(c>BigInt(limit)?limit:Number(c),Math.floor(cost/w),limit-n);n+=k;cost-=k*w;}return n;}
let C=1,H=0,W=[];for(let t=1;t<=M+1&&H<M;t++){let D=Math.min(M,C+buy(B,C,M-C));let J=Math.min(M,H+buy(B,C,M-H));for(let a=1;a<=B;a++)J=Math.max(J,C+buy(B-a,C,M-C,2*a,H));W.push([t,D,J]);C=D;H=J;}return W;
}
console.log(costs(15,8));
```

## Fixed query count gives iterated-log generator savings

Fix t, let p tend to infinity, and write log^(t) for t-fold composition of the natural logarithm. Then the minimum generator cap for t exact-probability queries is asymptotic to

    t=1:   (6/π²) p (log p)²;
    t>=2:  (24/π²) p (log^(t) p)².

This is a fixed-t statement; it does not control the regime where t grows with p. It extends [the one-query partition asymptotics](https://github.com/eliottcassidy2000/math/commit/2038ee95598dc4bd7b250dca9cf0b2b46ac09dd0).

Write κ=3/(2π²). By the [Hardy–Ramanujan partition asymptotic](https://ramanujan.sirinudi.org/Volumes/published/ram36.html), the r-th cheapest nonempty partition has weight asymptotic to κ(log r)², and their cumulative cost is asymptotic to κ r(log r)². If every outcome has C slots, the greedy purchase of n slots costs C times the cumulative weight at n/C, up to one partially filled outcome. Thus, as B/C tends to infinity, buy(B,C) is asymptotic to B/[κ(log(B/C))²]. This follows by substituting (1±ε) times that expression into the cost and noting that log(n/C) is asymptotic to log(B/C).

In the ordinary recurrence C_0=1, so C_1 is asymptotic to B/[κ(log B)²]. At each next fixed depth the previous C is lower order than the new buy term, and log(B/C) is asymptotic to twice the next iterated logarithm of B. Hence C_t is asymptotic to B/[4κ(log^(t) B)²] for t>=2. The harmonic state changes capacity by at most one: H_t≤C_t by deleting the harmonic candidate, while the harmonic-zero strategy gives H_t≥C_t−1 inductively. Truncation at M does not change the first crossing of M, or use a target partition larger than the available quartic supply. Inverting the growth relation at M=(p−1)/2 and multiplying B by eight gives the displayed constants. The factor four in the later-query constant comes specifically from log((log^(t−1) B)²), not from the harmonic exception.

Archive ledger: [scaffold Burnside packing](https://github.com/eliottcassidy2000/math/commit/6e85ac32e58e41d8a84f62121d03547ebc7e4981) illustrates why partition multiplicities matter; [marked Jordan seams](https://github.com/eliottcassidy2000/math/commit/b12a84fc2d29d06a776cfda8f922e79f9e2f1f64) keep rank-drop positions; [Sudoku's adaptive no-reread tree](https://github.com/eliottcassidy2000/math/commit/2fed35df560b77b572bc8b4c0a8b9b4f33392991) distinguishes branch capacities from a fixed partition into tests. The correspondences concern named finite readouts, not prime adjacency.
