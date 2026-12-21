# Converse-merged tournament metagraphs from a twisted prime cycle index

Euler's [ordinary prime cycle-index inversion](https://github.com/eliottcassidy2000/math/blob/fc2c480b3afcd19e58da81f448cdd3e9c897023b/research/euler-a000568-invert-prime-cycle-index.md) yields all prime quotient classes and their aggregate rotation weights. The dual version determines self-converse and merged classes, including the user's four- and five-vertex metagraphs, without computing tournament representatives.

## The converse cycle-index input

Let T be the ordinary cycle index of nonempty tournaments, and U the twisted index obtained by counting tournaments fixed by a vertex permutation followed by global converse. An anti-permutation can have at most one fixed vertex and otherwise only cycles of length 2a for odd a. Indeed its square must be an ordinary automorphism (so has odd order), any nontrivial odd cycle fails the return of a pair, and two fixed vertices cannot reverse their connecting edge. Conversely these cycle types impose no conflicting arrow constraints: the only pair orbit with an endpoint swap is an antipodal pair on an even cycle, whose first swap is after the odd time a. All other pair returns take even times.

Hence for a partition lambda of this form the twisted coefficient is 2^E/z_lambda with

    E=sum_i floor(a_i/2)+sum_(i<j) gcd(a_i,a_j),

using actual cycle lengths a_i (including the possible singleton). This is the same divisor-root method with even cycles permitted only on the twisted side. Evaluating at p_j=x^j counts self-converse unlabelled classes by twisted Burnside. Indeed a self-converse orbit has as many anti-isomorphisms as automorphisms, so contributes one; every other orbit contributes zero.

## Two coupled recursions

Write S for ordinary strong nonempty cycle index (singleton included), V for its twisted index, R for the ordinary prime root index and Q for the twisted prime root index. Let F[d] mean the d-th Adams copy, replacing p_j by p_(dj). The ordinary equation is S=T/(1+T). A converse map of an ordered strong-component word reverses the word; paired components carry the ordinary doubled index S[2] and an optional central component carries the twisted V. Therefore

    1+U=(1+V)/(1-S[2]),
    V=(1+U)(1-S[2])-1.

Gallai strong decomposition gives V=p1+Q∘_twisted T. For each root permutation cycle of length j, substitute U[j] for j odd, T[j] for j even: composing converse j times gives converse exactly for odd j. This is an actual compatibility requirement on the same decorated quotient, not independent counts of children. Both T and U start with p1. Thus substitution is triangular in weight. Initialize V-p1, take its lowest-weight monomial coefficients as the next layer of Q, subtract those terms after their prescribed mixed substitution, and repeat. The ordinary and twisted indices together retain exactly the cycle data that scalar specialization hides.

## Exact small table

| n | Self-converse classes | Converse-merged classes | Self-converse strong | Self-converse prime |
|---:|---:|---:|---:|---:|
|1|1|1|1|0|
|2|1|1|0|0|
|3|2|2|1|1|
|4|2|3|1|0|
|5|8|10|6|3|
|6|12|34|9|3|
|7|88|272|79|55|
|8|176|3528|162|72|
|9|2752|97144|2661|2235|
|10|8784|4870920|8599|5525|
|11|279968|452016608|277200|259307|

At n=4 there are two self-converse and one pair, hence three merged nodes. At n=5 there are eight self-converse and two pairs, hence **ten merged nodes**, the exact metagraph structure in the prior 64-tiling work. Among its three prime quotient classes, all three are self-converse, giving three merged prime roots. (The strong total six subtracts the three triangle-root substitutions of weights 3+1+1 and 2+2+1.) At n=11 there are 259307 self-converse prime roots, so the total 796876429 prime classes merge to 398567868 root types. This is not a direct bijection from the old 64 tilings; it reads the converse quotient of the isomorphism classes.

## Replay instructions

Use the rational-polynomial times, accum, Adams substitution and ordinary input T from Euler's linked inversion (no enumerating tournament representatives). Form U by iterating the above anti-partitions, e.g. if n odd include singleton 1, then take any odd partition of floor(n/2) and double each part. Compute E with floor(a_i/2) plus gcd across pairs. Compute V=U-S[2]-U*S[2]. Run the same triangular inversion on V-p1, but each factor p_j calls U[j] if j is odd, otherwise T[j]. The table above results by specializing all p_j to x^j. The method extends formally to any weight, and distinguishes twisted root-class symmetry from the scalar newform data. It does not extract individual automorphism groups or labelled metagraph tiling incidence fibers from the aggregate index.
