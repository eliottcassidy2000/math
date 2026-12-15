# A block sieve excludes early terminal ties to twice the previous depth scale

Let ell=log log X. For every fixed **c<1**, a relative-density-one set of prime endpoints in [X,2X] has no exact terminal tie in depths 1 through floor(c ell/log ell), counted from the gap row. The [single-truncation proof](https://github.com/eliottcassidy2000/math/blob/2b9f9c257d58f1132e9ce2a74571f1584d5e9678/research/weil_gilbreath_terminal_tie_growing_loglog_depth_sieve.md) gave c<1/2. The change is a product of upper Bonferroni truncations on shrinking logarithmic blocks: it removes one factor ell **per tuple site**, without assuming a prime-tuple asymptotic.

More precisely, fix A>1 and D≤c ell/log ell, with Ac<1. The relative number of endpoints having any such tie is

```
O(D ell^(-A)) + exp(−[1−Ac−o(1)] ell).
```

If supplied depths have preassigned target sets with at most exp((theta+o(1)) ell) heights in the hull, replace 1−Ac by 1−theta−Ac. For the full shallow sign chart, charging every discarded endpoint at most D equality rows gives density-one relative real dimension for every c<1/2 (instead of the single-truncation c<1/3). The prime-labelled and integer competitors are not counted by that real dimension.

## Short-hull count

Set H=(log X) ell^A. Among endpoints in [X,2X], the sum of the lengths of the previous D+1 gaps is O(XD), since a gap is counted at most D+1 times. The prime number theorem gives O(D ell^(-A)) as the relative number with hull exceeding H. On the others, a terminal tie at gap depth d≤D uses k=d+2 prime sites, all in an offset hull of span ≤H. Once the first d gaps are fixed, the final gap passes through d folds with fixed drivers; a target value has at most 2^d preimages. The number of offset patterns is at most (2eH/d)^d, using compositions of the positive gaps. Zero cannot occur on the far-left odd wall for prime endpoints in this range and these shallow depths; the sites here concern the terminal right edge.

## Uniform tuple upper sieve with blockwise truncation

For one increasing offset pattern, let Delta be the product of pairwise differences. Set Y=max(2k, log(3 Delta)). Sieve only primes q in (Y,z] not dividing Delta, where z=X^(1/(C_1(k+1))) and C_1 is a sufficiently large absolute constant. Then every sieved prime forbids exactly k classes, and k/q<1/2. The prime sites of a pattern anchored within H of [X,2X] exceed z for large X.

Partition the sieved primes into the blocks

```
max(Y,z^(2^(-i-1))) < q ≤ z^(2^(-i)),   i=0,1,…
```

as long as this interval is nonempty. The reciprocal sum of primes in each block is bounded by an absolute constant, since the ratio of the logs of its endpoints is at most 2 (use [Mertens’ reciprocal-prime estimate](https://geodesic.mathdoc.fr/item/JRAM_1874__77_148241/)). Thus the sum mu_i of the local probabilities k/q is at most C_0 k, and the exact independent product P_i=prod(1−k/q) is at least exp(−2 C_0 k).

For block i choose J_i to be the smallest even integer at least C_2(k+i+1). The even Bonferroni weight is pointwise nonnegative and an upper bound on that block's surviving indicator. Its density upper bound U_i differs from P_i by at most mu_i^(J_i+1)/(J_i+1)!. By taking the absolute C_2 large, this is at most 2^(-i-2)P_i: the factorial estimate gives exp(−C_3(k+i+1)) with C_3 arbitrarily large, while P_i≥exp(−2 C_0 k). Hence the product of the upper densities exceeds the full independent product by at most a constant factor, uniformly in k and in the number of blocks.

Multiplying the nonnegative pointwise weights majorizes the joint surviving indicator. Each term involves a squarefree modulus b with

```
log b ≤ log z · sum_i J_i 2^(-i) ≤ C_4(k+1) log z ≤ (log X)/4
```

if C_1≥4 C_4. The blocks are disjoint, so each squarefree modulus occurs once, with coefficient ±1. CRT counts its bad classes with density k^omega(b)/b and error at most k^omega(b)≤b. Summing over b≤X^(1/4) costs O(X^(1/2)). It is the **weighted** sum of the truncation orders, not their maximum times the number of blocks, that keeps the level uniform.

To estimate the independent product, primes dividing Delta above Y contribute to the omitted reciprocal sum at most log Delta/(Y log Y)≤1/log Y. The integral Mertens comparison and log(1−k/q)≤−k/q therefore give O( (C log Y/log z)^k ), absorbing a constant to the k-th power in C. Since log Delta≤binom(k,2) log H, we have log Y=O(log ell) in this depth range. Thus the number of anchors for one offset pattern is at most

```
O( X (C k log ell/log X)^k + X^(1/2) ).
```

Unlike the one-block truncation, the bracket has no additional ell factor.

## Combine and state the scope

Multiply by (2eH/d)^d and divide by the prime count of order X/log X. With k=d+2, (k/d)^d≤e², so the relative main term at depth d is at most a polynomial in ell times

```
exp(−ell + d[A log ell + log log ell + O(1)]).
```

The sum over d≤D retains the stated exponential, and the number of offset patterns is X^(o(1)), making all sieve remainders negligible. Choosing A just above 1 proves every c<1. For the rank statement choose A>2 and c<1/A; the long-hull contribution after counting at most D ties at each bad endpoint is O(D² ell^(-A))=o(1). For all retained endpoints sum by depth as above. Each true tie imposes one linear equation in its compatible sign chart; the remaining strict inequalities are open at the reference prime tape. The number of equations is therefore an upper bound on lost real dimension. The preassigned-target extension is the stated multiplicative factor in the offset count.

This strengthens a restriction on **actual** consecutive primes, rather than on a residue-wheel surrogate. It excludes early ties on almost all endpoints, not later ties; it neither proves an infinite tie certificate nor settles the first column. The separation between equation count and integer witnesses is the same one stressed in the [fixed-depth rank obstruction](https://github.com/eliottcassidy2000/math/blob/e92c3af3b7bda66760336e48d2dc51b4c6ec6af6/research/weil_gilbreath_fixed_depth_signs_leave_density_one_dimension.md).
