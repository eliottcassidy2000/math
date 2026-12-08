# 20, 21, 29: one triangle, one delayed landing, one aliquot coincidence with a uniqueness theorem

## Earlier work read against the triangle

* [The 19–20–21 aliquot bridge](https://github.com/eliottcassidy2000/math/commit/0a80a36bfa8b4957f4f0ad77d0fc3ac2cb13c9a9) isolated s(20)=22, s(21)=11, the unique source for aliquot target 11, and the marked tournament target 21. The new triangle puts those two aliquot sources on the same geometric object. The hypotenuse 29 is prime and has s(29)=1.
* [The quadratic-vs-metagraph audit](https://github.com/eliottcassidy2000/math/blob/917c974679e21269b8fc6bb6332e7ba527955584/05-knowledge/results/quadratic_2916_odd_pair_triangles_n4_20261102.md) correctly rejected the earlier resemblance between the 8→4→3 fibres: the map and the order-four tournament graph have different fibres. The comparison below is a genuine edge-preserving injection into a finite field, not a revival of that resemblance.
* [The one-apex marked seam work](https://github.com/eliottcassidy2000/math/commit/7f747b596015322fb056ea5856e01490e00f11fd) already has a different role for 29, as one of the matched-slide core counts 13, 29, 115. This is **literal tournament realizability of 29**, whereas 21 is forbidden and even 20 is excluded by parity. No map here turns a residue trajectory into a Hamiltonian-path count.
* [The 21–63–147 decoder](../21_63_147_pythagorean_divisor_plateau_20261208/README.md) supplies the odd parameters 3,7 and the triangle. The [Morton–Raianu paper](https://arxiv.org/abs/2105.07435) supplies context for the classical exceptional three-cycle and its minimal parameter. It is not the only parameter with a rational three-cycle.

## A genuine edge dictionary for the Pythagorean legs

Let E=(v²−u²)/2, O=uv, C=(v²+u²)/2 for coprime positive odd u<v. The quadratic f(x)=x²−C/16 sends −v/4, −u/4 to +E/16, −E/16, respectively; their next images coincide. The identity behind this is

    f²(x)−f²(y)=(x−y)(x+y)(x²+y²+2c),   f(x)=x²+c,

where f² denotes composition. The last factor describes the genuine extra fold, not the ordinary x↔−x fold at time one. Thus **every primitive Pythagorean triangle gives a rational two-step collision for an associated quadratic**. It need not land on a periodic orbit.

For u=3,v=7, the two geometric inputs are −7/4 and −3/4. They go to +5/4 and −5/4, then meet at −1/4. The first lies on the classical rational cycle −7/4→5/4→−1/4→−7/4, and the second enters that cycle after exactly two steps.

This example is forced by an arithmetic-progression requirement. Write a 3-cycle in the order a→a−d→a+d→a, with d nonzero and a the midpoint. Subtracting the quadratic equations gives d−2a=2 and d+2a=1, hence d=3/2, a=−1/4, c=−29/16. This proves uniqueness under that requirement alone, not uniqueness of rational three-cycles. For clarity, the complete rational preperiodic chart here is elementary: a denominator with any odd prime factor forces runaway p-adic size; at 2 the valuation must be exactly −2 (smaller valuations double, larger ones reach −4 and then double). Real preperiodicity also requires |x|≤(2+√33)/4, the positive escape threshold. Thus only ±1/4, ±3/4, ±5/4, ±7/4 can qualify, and direct substitution shows that all eight do.

### The actual legs reappear under reduction

Mod 29, the quadratic becomes pure squaring. Since 4⁻¹=22, the two rational inputs above reduce exactly to **20 and 21**. The first trace is 20→23→7→20. The other is 21→6→7, an exact two-step landing into the first; 6=−23.

The structural explanation is independent of the rational fractions. For any prime hypotenuse C the ratio O/E has order four mod C, because O²+E²=0 there. Thus the two legs' squares have opposite signs but their fourth powers agree. At C=29 specifically, 20 has order 7 and 21/20=17 has order 4, so 21 has order 28. In the cyclic group of order 28 the two squarings erase the C4 coordinate and keep the C7 coordinate, on which 2 has order three. A prime hypotenuse carrying a pair of legs with one already on an exact three-cycle under squaring must have 7 | C−1 (the nontrivial periodic leg has order dividing 2³−1) and 4 | C−1. Hence C≥29, and the example attains the lower bound. The eight rational labels have distinct reductions and form a subgraph of the larger modular basin, not the entire basin.

## A uniqueness result on the aliquot side

For a primitive triangle whose odd leg is a product of two distinct odd primes O=pq, p<q, consider the two marked reads

    s(E)=E+2 and s(E)=2s(O).

Since s(O)=1+p+q, their equality forces E=2(p+q). The Pythagorean decoder gives E=(q²−p²)/2, so q−p=4. Put m=p+2, so E=4m and m is odd. The first read then says 7σ(m)=8m+2. If neither endpoint prime p,q is 3, the middle m is divisible by 3. But then σ(m)≥m+m/3+1, so 7σ(m)>8m+2. Thus p=3,q=7, and direct calculation gives the unique triangle E=20,O=21,C=29. No assumption about primality of the hypotenuse was needed.

A slightly wider test, s(E)=2s(O) by itself, allows only q−p=2 or 4. Indeed E≥8 is divisible by four, so s(E)≥E/2+E/4+1, and hence (3(q−p)−16)(p+q)≤8. The gap-four branch is settled above; the gap-two branch reduces exactly to σ(E)=3E+2 with p and p+2 twin primes and E=2(p+1), not to the same uniqueness theorem.

[Replay](replay.js) checks all eight rational edges and reductions, the exact modular landing and the marked aliquot equation. The all-order statements follow from the algebra above, not from the finite checks.
