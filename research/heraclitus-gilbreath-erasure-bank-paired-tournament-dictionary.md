# A paired-tournament dictionary for the largest one-erasure order banks

This combines [Hadamard's ordinary bank–tournament bijection](https://github.com/eliottcassidy2000/math/blob/88ef55bd5689f51cecd0ff72f699862c42dba011/research/hadamard-gilbreath-maximal-order-bank-tournament-flags.md) and the [whole-order erasure factorization](https://github.com/eliottcassidy2000/math/blob/7d6cea3b16e5139311b8988d4a52f0123fb1fb65/research/heraclitus-gilbreath-whole-order-packet-distance.md). A bank uses distinct omission orders and must still recover relative parity after any one entire order is erased. This does not protect against a wrong packet or recover integer overflow.

## Unique maximizing width (with the smallest-block exception)

On a block 2^(r−1)≤N≤2^r−1, no odd N is feasible. At each even N the first band contributes one forced choice (its two orders). Each later band of length i contributes binom(i,2), where i is the sum of lower set bits of N. The product is maximal at N=2^r−2. For r≥4 this maximum is unique: inserting any missing set bit strictly increases at least one binomial factor whenever there are already at least two bits (if the insertion becomes the lowest bit, there is a later old band whose lower residue increases). If there is just one bit, the product is 1 and adding at least two more bits raises it. The block r=3 ties at N=4 and N=6, both with value 1.

At the maximizing width, put j=2,...,r−1. The free bands have sizes 2^j−2, and the maximum number of optimal one-erasure banks is prod_j binom(2^j−2,2).

## Reversible tournament pictures and the missing-marker distribution

Order r tournament vertices. Mark the last vertex; fix the sole arc between the last two vertices to point forward. At the vertex with j successors (j≥2), give an unordered pair of distinct binary outgoing rows u,v. A bit is one iff the arc to that successor points forward. Mark the bit to the last vertex by the vector e. Neither row may be 0 or e: each layer must have at least one forward arc to an unmarked successor. Order ranks within each bank band and assign them, in ascending binary order, to the 2^j−2 allowed words. This is invertible. Equivalently it is a pair of tournaments taken modulo independent swaps of the two outgoing rows at each vertex, not merely one global layer swap. In either representative every unmarked vertex reaches the last unmarked vertex by an increasing path avoiding the marked vertex.

The **disagreement** δ=u+v is never zero and defines a single tournament, with the distinguished last arc fixed, by interpreting each δ row in the same way. Its exact number of local lifts into pairs is
```
2^(j−1)−1   if δ=e;
2^(j−1)−2   if δ is any other nonzero word.
```
Indeed translation by δ partitions F2^j into 2^(j−1) unordered pairs. Remove the pair containing 0 and the pair containing e. They coincide exactly when δ=e. This also gives the complete global lift product, since rows share no arc slots. The disagreement has a forced marked-only row at j=2. At every j≥3, the chance of a further marked-only row in a uniformly chosen optimum is exactly 1/(2^j−3), independently. In particular the probability that there are no further marked-only rows is prod_(j=3)^(r−1)(2^j−4)/(2^j−3), which tends to a strictly positive limit. This is about the actual pair structure and not just a matching cardinality.

There is an equivalent two-dimensional geometry. Quotient the row space by <e>. For δ=e, the pair is the complete fiber over one marked nonzero quotient vector. Otherwise its two images are distinct nonzero vectors and span a quotient plane. A noncollapsed pair is specified by that plane, which of its three nonzero vectors was not selected, and which of the four simultaneous lifts was chosen. Thus a size-j register splits as
```
binom(2^j−2,2) = (2^(j−1)−1) + 12 * [j−1 choose 2]_2 .
```
The Gaussian binomial counts quotient planes. The factor 12 has a literal marked-vector and lift meaning. Exhaustive row counts at j=2 through 11 agree with both the collapsed/noncollapsed split and the binomial total; at j=3 the split is 3+12, at j=4 it is 7+84.

This family of paired tournaments exactly represents the parity resilience of the optimal order banks. The integer conjecture would require a separate explanation of how consecutive primes constrain the heights.
