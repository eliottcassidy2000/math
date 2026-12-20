# A linear entrance window for the effective CRT optimizer roster

This strengthens [the finite-roster theorem](https://github.com/eliottcassidy2000/math/blob/3a3fd3ca2930e521b27a89cb76f868283bd2c0a5/research/gilbreath-crt-effective-finite-optimizer-roster.md). Keep its explicit separation cutoff Q and work throughout with shifted coordinates P=p−27. The first selected prime after Q does **not** need the original product-of-denominators search bound. For every optimal prefix through Q, either the remainder is already strict greedy, or the one extra prime needed to enter strict greediness has

    Q < P ≤ 4Q/3 + 60.

This does not determine whether two different greedy sums tie.

## Proof

Let U,V be the exact rational score and negative first-order coefficient after fixing the selected primes through Q. Put t=U/V. The roster's hypotheses give V≥0.4 and U>0. If P is the first selected coordinate above Q and m is the true remaining mass, separation at ratio less than 1/4 gives

    m ≤ 4/(3P),       |t−m| ≤ 45m².

The second bound is the product quadratic estimate at a full bank of score zero, divided by V. If t<1/Q, every prime whose weight is strictly below t has shifted coordinate >Q, so is available. The [explicit cube entrance theorem](https://github.com/eliottcassidy2000/math/blob/5d7cdd0bf9aa059c263fa3110a78106ae55d8c1e/research/euler-gilbreath-crt-greedy-explicit-cube-entrance.md) applies immediately at this prefix because Q>J.

Otherwise,

    1/Q ≤ t ≤ 4/(3P)+80/P²,

which gives P≤4Q/3+80Q/P, and in particular P≤4Q/3+60: if P≤4Q/3 it is automatic, and if P>4Q/3 the additive term is less than 60. After appending this prime, the true remaining mass is at most 1/(3P). The new cap is therefore at most 1/(3P)+5/P²<1/(2P) since P>30, and the same explicit entrance theorem applies. This proves the dichotomy, including the boundary t=1/Q on the finite-search side.

## Effective enumeration

For each rational prefix through Q containing the required common slots, discard invalid prefixes as in the original roster. If 0<t<1/Q, test the greedy entrance hypotheses directly and add that greedy tail; do not enumerate a next prime. Otherwise enumerate only one next prime in the displayed linear window, and keep valid greedy branches under the original rational tests. This uses at most one extra enumerated prime per branch and replaces a bound depending on the product of all shifted primes below Q by a window whose length is at most Q/3+60. It does not make Q practical, eliminate suboptimal prefixes by itself, or show greediness from the fifth certified slot.

The underlying distinction is the same as in the nine-gap fractional cap: an exact cap can already locate every eligible future prime on the unused side of the wall. It is the *location of the cap relative to the wall*, not the height of the rational denominator, that determines whether a marked entrance prime has to be stored.

Scope: fixed-carrier length-23 CRT crossover, not a prime-run exclusion and not Gilbreath's conjecture.
