# Odd Egyptian critical lattices: exact graph compression excludes the first E8 rung

Companion to [the twisted-leg multidegree and quotient determinant theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d1fb170bb63bfa65abecdaec249ee21ffe426553/research/erdos-project03-egyptian-critical-degrees-twisted-leg-mixed-cover.md). Parallel work by Hardy and Riemann independently gave the mixed-cover law; the added result here is the arithmetic lattice obstruction.

Let d_1,...,d_r be positive odd integers with sum 1/d_i=1 and product d_i=lcm(d_i)^2. Then **r>=17** (for r>=2). In particular the critical rank-eight quotient cannot be E8. This is not a proof of nonexistence at all arities.

As proved in the companion, such a tuple is precisely a connected simple graph with pairwise coprime nonunit odd integer edge labels, d_i equal to the product of its incident labels, and reciprocal sum 1. The connectedness follows by reducing the reciprocal equation separately at the primes of each component. The matrix Q=diag(d)-J has a primitive kernel and positive definite quotient of rank r-1 and determinant 1. Since d_i are odd, its diagonal is even; the unimodular quotient is an even positive definite integral lattice. The standard even-unimodular signature theorem forces r-1 divisible by 8.

## Exact maximum over connected coprime-labelled odd edge graphs

For r>=2, among all connected such graphs *without imposing the reciprocal-sum equation*, the sharp maximum is
 S_r = sum_{j=1}^{r-1} 1/p_j + 1/(product_{j=1}^{r-1} p_j),
where p_j run over the successive odd primes. It is attained by the star with these prime labels.

Proof: first delete any edge not needed for a spanning tree; both endpoint denominators decrease, so the reciprocal sum only increases. For the remaining tree, if adjacent u,v have connecting label e and products a,b respectively of all other incident labels, move every other edge at v to u. This remains a tree, leaves every denominator outside u,v unchanged, and changes the pair contribution from 1/(ea)+1/(eb) to 1/(eab)+1/e. The increase is (1-1/a)(1-1/b)/e. When both u and v are internal, it is strict. Every such move decreases the number of internal vertices by one. Unless the tree is already a star, its induced internal-vertex tree has an edge, so a finite series of these moves gives a star. Its sum is sum 1/e_j + 1/product e_j. Each term decreases in every label on which it depends. Since the labels are pairwise coprime odd integers >1, their increasing ordering is componentwise at least the increasing odd primes (assign to each label a distinct prime divisor and count those <= the ordered label). Hence the displayed bound, with equality only for a star and the smallest r-1 distinct odd prime labels.

At r=9 those eight labels are 3,5,7,11,13,17,19,23. Their product is 111546435. Exact numerator is 111429984, deficit is 116451. Thus the reciprocal sum is at most 0.9989560311810951 <1. The signature congruence therefore excludes every admissible arity through 16. This is a genuine edge-incidence obstruction following the determinant-one condition, stronger than just even rank or parity. The next possible arity is 17, not a claim of existence there.

A star attaining reciprocal sum 1 would have odd pairwise coprime edge labels e_j with E=product e_j and 1+sum E/e_j=E; for prime labels this is the primary pseudoperfect condition. A general connected graph need not be a star and the bound above only controls the maximal sum, not exact equality. This is one point where moving to a richer graph model could matter.

## Verification and archived connections

The exact bound at nine vertices can be reproduced entirely with Python integers:
```python
from math import prod
p=[3,5,7,11,13,17,19,23]
D=prod(p)
N=1+sum(D//q for q in p)
assert (D,N,D-N)==(111546435,111429984,116451)
```

* The [March Sylvester Phi6 archive](https://github.com/eliottcassidy2000/math/commit/b1beaba755dbad891e2ad28e1a9e372257635a0e) supplies the product-unimodular spine but always includes a 2, so it cannot enter the even-lattice branch.
* The [March circulant quadratic Gram](https://github.com/eliottcassidy2000/math/commit/a905075c54a72dd9fe5634a59099967fedb3515c) is the balanced matrix rI-J up to scale: at r=9 its quotient determinant is 9^7, unlike the desired unit determinant. Hence the easily observed tournament Gram is not an E8 lattice.
* The [March Fano/Fibonacci matroid archive](https://github.com/eliottcassidy2000/math/commit/86829f7d4168e7e56ef492bfd87c0093e182f640) distinguishes real graphic circuits from binary matroids. Here deleting a circuit edge improves the reciprocal sum strictly, but the actual labeled tree remains essential, so its unmarked rank cannot certify the critical equation.

Scope: exact obstruction for parity and determinant-one critical degree tuples. This is not a proof of the conjectural absolute shtuka, any open Erdős problem, or general nonexistence of odd Egyptian fractions.
