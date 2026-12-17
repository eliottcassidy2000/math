# All-prime orbit-selective reads beyond four active directions

The [four-direction shared-row code](https://github.com/eliottcassidy2000/abstract-structures/blob/16d2114acb40f2772f01bc8fa117ee6e7eb414e4/abstract-concepts/orbit-selective-complement-four-prime-rank-binary-code.md) and [orbit conflict rule](https://github.com/eliottcassidy2000/math/blob/6b2cbea10575b414a084577f1dc70af7edec1946/research/ramanujan-joined-crt-complement-repair-conflict-coloring.md) call for independent active columns over every prime.

## A finite prime test

For a binary k-column bank with a common all-ones row, first check rank k mod 2. It supplies a nonzero maximal minor containing the common row by completing that row to a basis mod 2. Double each of the other rows and subtract the common row: the result is a sign matrix, so Hadamard bounds the original determinant by k^(k/2)/2^(k−1). Any prime where rank drops divides this determinant. Thus only primes up to that bound (plus the initial check at 2) ever need testing. In particular **2,3 suffice for five directions**, and **2,3,5 for six**. If all rank checks pass the integer row lattice is primitive. We do not assert a unit minor among the physical rows.

## Boolean cube bank

Encode n distinct orbit labels as Boolean vectors of length d=ceil(log2 n). Each subset S of bit positions of size at most r gives one binary read: include exactly those labels with all bits in S equal to 1. The empty subset is the common all-ones read. This gives sum_{j=0}^r binom(d,j) rows and works with **2^(r+1)−1 active labels at every prime**. In particular, one common read, d singles and binom(d,2) pairs universally handle seven directions, with no prime tests or order data used to design the bank.

Proof over any field: a nonzero dependence on t labels annihilates every squarefree monomial of degree at most r. For r=0, annihilating the constant requires t≥2. For r>0 take a bit nonconstant on the support, possible as a singleton is impossible. Multiply each monomial in the other bits of degree ≤r−1 by x_i or 1−x_i. The two nonempty slices are therefore degree-(r−1) dependencies and each has at least 2^r terms. This proves t≥2^(r+1) in every characteristic. Hence all smaller selections are independent at every prime and have primitive integer row lattices. On the full cube and r<d, the alternating signed (r+1)-subcube is a dependence of exactly that size in every field, even when signs collapse mod 2.

The earlier [Reed–Muller tiling cube](https://github.com/eliottcassidy2000/math/commit/3c3a18ed2781b76446a3ef83ba88103252eec476) gives the flat-annihilation lead. The [marked lattice atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) explains why this test must be integral. These are orbit-selective reads, not a claim that physical runner speeds realize them or that the row count is optimal.
