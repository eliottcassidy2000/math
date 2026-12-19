# Three synthesized row erasures: the binary threshold works at every prime

Extend the [two-erasure row-combination budget](https://github.com/eliottcassidy2000/absolute-shtuka/blob/cda4edad0330ad01da9fcfd8623ed4a18443b01c/research/riemann-primewise-row-combinations-two-erasure-cutoff.md). Let the available integer rows span a free rank-d integer lattice. Bank rows may be new integer combinations. Require the rows left after any three physical erasures to generate the same lattice at each named prime.

**Theorem.** If 2 is among the named primes, the exact minimum bank size is the least n with
```
n ≥ d+3,     n ≤ 2^(n−d−1).
```
The upper construction works over the integers, hence at **all** primes at once without choosing local codes by CRT. For rank four the minimum length is eight. When 2 is not named this remains an upper bound, not necessarily the optimum.

## Binary lower bound

Reduce the row bank at 2 in a basis of the lattice. Regard the image of the transpose's generator representation as a d-dimensional length-n code (equivalently use the bank matrix as an n×d encoder). Surviving three erased rows means that no nonzero codeword is supported in at most three positions. Therefore a full-rank parity-check matrix of redundancy t=n−d has no vanishing column, no repeated column, and no three distinct columns adding to zero in F₂^t. Its column set S is sum-free under addition of distinct elements. This is equivalent to S∩(S+a)=∅ for each a in S, since zero is excluded. So 2n≤2^t. Rank after erasure independently requires n≥d+3.

At equality n=2^(t−1), every a in S translates S onto its complement. Fix one a. The differences a+b for b in S exhaust the complement and each stabilizes S. Hence the complement is the full translation stabilizer, a subgroup of index two, and S is its other coset. This classifies the saturated binary parity-check column sets.

## One integer code for every prime

Choose n distinct vectors from the vertices of the (t−1)-dimensional binary cube, including zero and all coordinate basis vectors. Make them the columns of a t×n parity-check matrix after adjoining a first row of ones. Any three columns are independent over **any** field: if three distinct Boolean cube vertices lay on one affine line, a coordinate distinguishing the first two would force the affine parameter for the third to be 0 or 1, making it an endpoint. The named zero and coordinate vertices give a t×t minor of determinant 1.

Use that unimodular minor to make the check matrix systematic over Z. Its integral kernel has a systematic integral encoder of dimension d whose reductions are exactly the corresponding field kernels at all primes. Deleting any three rows leaves full rank modulo every prime; hence those rows generate Z^d over Z itself (a nonzero finite index would have a prime divisor). Apply this encoder to an integral basis of the original row lattice, which exists and consists of integer combinations of the provided rows. This realizes a single universal bank. It concerns physical erasures of synthesized rows; it is not a guarantee about choosing an equally short subset of the originally given rows or about Frobenius compatibility.
