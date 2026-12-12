# Quantitative growing-latency packing of hidden one-point switches

The independent [Mersenne-depth constructions](https://github.com/eliottcassidy2000/math/commit/550ed16212a38f771347b293240b9494a28bb1c7) give span O_d(k(log k)^(1+1/(d+1))) at each fixed d=2^s−1. Their constants need not be treated as a black box. Uniformly tracking the sign-chamber size and the overlap sieve yields
\[
 N\ \le\ k\log k\ \exp\!\left(O\!\left(\sqrt{\log\log k\;\log\log\log k}\right)\right)
\]
with a single absolute implied constant, for disjoint fully guarded independent one-point switches with admissible union. The switches preserve half-gap parity and first disappear at a common Mersenne depth of order sqrt(log log k / log log log k). No actual prime occurrence or O(k log k) estimate is claimed.

## Uniform chamber boxes

Write d for a Mersenne depth at least three, b=2d+4 for the number of union sites, and D=b−2 for the number of free coordinates including translation. Use the complement-chamber construction from the linked proof. Its integer witness can be taken with all heights and free parameters at most exp(O(d log(2d))): its prescribed middle row has bounded entries, and integrating one positive row backwards with chosen signs and an offset putting its minimum at 100 multiplies the maximum by at most O(d). There are O(d) steps. All sign tests used for the chamber are strict integer inequalities, so their margins at the witness are at least one. This does not require the final common output row to be tie-free.

The only two equations are the guard midpoint reads, each in a disjoint d-gap guard block and the common half-displacement. Solve each equation for the extreme raw guard, whose signed linear coefficient in that equation is ±1. Taking the half-displacement as a free integer ensures even displacement, with no growing denominator. Each solved variable changes by at most exp(O(d)) times the maximum free-coordinate change, by the elementary signed-Pascal bound on coefficients. Every sign-test linear form has the same exp(O(d)) bound in free coordinates after this substitution. Consequently, to allow a free integer cube of side 2L+1, scale the witness by an integer L exp(O(d)) and perturb all free coordinates by at most L. Choose the scaling factor large enough that all specified signs and nontriviality remain strict.

Finally put all resulting ordinary points on the lattice of step Q=product of primes <=2b, by scaling and translating in multiples of Q. This costs exp(O(d)) spatially. Thus each cube, containing (2L+1)^D valid parameter choices, fits inside a physical box of length G_d L with G_d<=exp(O(d log(2d))). Put the origins of the disjoint boxes at multiples of Q. Every point in every box then avoids the same chosen residue at each prime <=2b.

## An explicit overlap bound

Set U=log log k, take d<=sqrt(U), and L=ceil((log k)^gamma), gamma=b/D=1+1/(d+1). For each prime 2b<p<=bk choose one independent uniform missing residue. The expected number Z of successful parameter choices in any one box obeys
\[
 E Z\ge (2L+1)^D(\log k)^{-b}\exp(-O(b)).
\]
Indeed local survival is at least 1−b/p, and the error in summing log(1−b/p)+b/p above 2b is O(b), even by comparison with all integer reciprocal squares. Mertens controls the main sum.

Two choices sharing s sites have a specified partial matching of their marked forms, one of exp(O(b log(2b))) possibilities. Its linear equations have rank r>=s/gamma by projection onto the first motif and the exact rank-density bound of the complement chamber. A rank-r system on the two free cubes has at most (2L+1)^(2D−r) integer solutions: choose pivot columns and specify the other free coordinates. This bound costs no determinant-dependent constant.

For each exact coincidence type, the q=2b−s distinct sites give joint survival at most
\[
 (\log k)^{-q}\exp(O(b\log U)).
\]
For a uniform bound, ignore primes <=4b in the upper estimate. The baseline at all later primes is the product of 1−q/p; Mertens gives the displayed logarithmic factor at cost exp(O(b log U)). A collision prime replaces one factor by at most (1−q/p) exp(O(b/p)). Such a prime divides the product Delta of all nonzero differences between the distinct sites, with log|Delta|<=O(b² log(G_d L))=O(b² U). Summing 1/p over its prime divisors costs O(log U), for example split at a constant times b²U: smaller primes by Mertens, larger ones by counting factors using log|Delta|. This entirely uniform estimate avoids a high-dimensional divisor-moment constant.

The ratio of each overlap contribution to the square of the expectation is at most exp(O(b log U)) times (2L+1)^(-r)(log k)^s, and the last factor is at most one. Summing over types preserves exp(O(b log U)). Hence each box has success probability at least exp(-O(b log U)), by Cauchy–Schwarz. Using k exp(O(b log U)) disjoint boxes guarantees some common choice of missing residues with at least k successes; their events need not be independent. Primes above bk cannot be filled by cardinality.

The span bound is therefore
\[
 N\le k\log k\exp\{\,U/(d+1)+O(d\log U)\,\}.
\]
Choose a Mersenne d within constant factors of sqrt(U/log U). Balancing the two losses gives the quantitative estimate. The proof uses the prior fixed-depth construction, but the choice of d now grows explicitly with k and all constants in the final upper bound are uniform.
