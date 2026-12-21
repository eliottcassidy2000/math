# Robust width of the fixed-sum arithmetic crown

The [positive fixed-sum Gilbreath crown](https://github.com/eliottcassidy2000/math/blob/ab53dabc07a640513d8407e8e7d0274febcf315d/research/littlewood-gilbreath-semantic-cut-rewire-nine-states.md) has support J-I on n difference labels: start with positive even a<b<c of sum 60n, discard b=20n, and retain outputs x=b-a,y=c-b in {6,12,...,6n}. The unique candidate has b=20n+(x-y)/3, so just x=y is excluded. This is a formal output-filtered language, not consecutive-prime realization.

At [the real cut with a full fooling set](https://github.com/eliottcassidy2000/math/blob/963d5d86d26d6b753e98ecaddf21f30983e30fde/research/hardy-gilbreath-peak-exact-port-multiplicity-2290.md), demanding q possible cut ports per word multiplies width by q. The crown behaves differently: for fixed q, its sharp logarithmic rate is
```
log2 n + (q-1/2) log2 log2 n + O_q(1).
```

## Directional difference model and the upper bound on labels

A legal port rectangle L x R has L and R disjoint. Enlarge R to the complementary labels. This cannot hurt the condition **at least** q ports per accepted word, but need not preserve exact multiplicity. For width k associate to label i the set A_i of coordinates whose left shore contains i. Word (i,j) then has exactly |A_i minus A_j| compatible ports. Thus surviving q-1 erasures means every ordered difference between distinct sets has size >=q. For q=1 the exact answer is the [standard crown biclique-cover theorem](https://www.sciencedirect.com/science/article/pii/S0012365X0700372X). For related set difference avoidance see [Leader and Long](https://web.mat.bham.ac.uk/E.Long/Papers/Forbidding%20a%20set%20difference%20of%20size%201.pdf).

Delete q-1 elements from each A_i in every possible way. These shadows together form an antichain, since a containment across parents would imply a directional difference at most q-1. Each parent has size at least q if n>=2. Counting the maximum chains through the shadow gives
```
sum_i binom(|A_i|,q-1)/binom(k,|A_i|-q+1) <= 1.
```
The reciprocal summand is binom(k+q-1,|A_i|)/binom(k+q-1,q-1), so
```
n <= binom(k+q-1,floor((k+q-1)/2))/binom(k+q-1,q-1).
```

## Lower bound on labels

Partition the middle layer by its first q-1 power sums modulo a prime k<p<2k, for k large enough. If two distinct equal-size sets in one bucket differed in s<q elements on each side, the two changed sets would have the same first s power sums after cancellation of the intersection. Newton's identities (1 through s are units) give the same split polynomial, hence the same changed set. That is impossible for two nonempty disjoint changed sets. Therefore one bucket gives at least binom(k,floor(k/2))/p^(q-1) labels. Together the two bounds give maximum label count of order 2^k/k^(q-1/2) for fixed q, and inverting proves the stated width. Compared with the unprotected width, q-1 erasures cost only (q-1) log2 log2 n + O_q(1) extra ports. No growing-q asymptotic is asserted.

## Exact 14-label case

Use the eight points of the binary three-cube as ports and the fourteen affine planes as the sets A_i, one level set of every nonzero binary linear form. Distinct planes have directional difference 2 or 4, so eight ports survive any one erasure. With seven ports the shadow upper bound is binom(8,4)/8=8.75 labels, proving exact width **8**. For no erasure the ordinary width is 6. An **exact-two** port rule instead has count matrix 2(J-I), of real rank 14, requiring at least **14** ports. This shows that equal path-through-cut counts impose substantially more than erasure resilience. The eight-port cover gives multiplicity 2 on 168 directed words and 4 on the other 14 (the opposite planes).

The fourteen little-endian membership masks are:
```
85,170,51,204,153,102,15,240,165,90,195,60,105,150
```
For each pair i,j, popcount(mask[i] & ~mask[j]) verifies the count. These are distinct cut ports, not duplicate paths within a shore.
