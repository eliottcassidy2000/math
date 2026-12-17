# Shifted Gilbreath parity bands have minimal obstructions of every size

The [exact two-band law](https://github.com/eliottcassidy2000/math/blob/0e500fc812d746d9a97c34b96a723e55fe42eb9f/research/gilbreath-two-shifted-arbitrary-depth-parity-bands-rank.md) identifies a first three-band relation invisible to pairwise testing. There is no finite local order that repairs this for all shifted bands: **for each b≥3 and each L≥1, there are b bands with exactly L joint relations, every proper subfamily having no relations at all.** In particular they admit constant-parity prescriptions inconsistent on the full family but consistent on every proper subfamily.

This is an exact statement for arbitrary site parities, hence a necessary obstruction for actual primes. The converse for primes below is conditional, and it says nothing about unsigned binary retirement.

## A shortest forbidden join at any prescribed order

Represent the parity of a site by its bit, and a read at start s and depth d by X^s(1+X)^(d+1) as in the cited law. Fix any nonnegative base depth d and a dyadic spacing h≥L. Choose a power of two q≥b−1. Partition {0,…,q−1} into b−1 consecutive nonempty blocks [a_i,z_i]. For each block use a base band of depth d starting at h a_i, of width h(z_i−a_i)+L. Its column polynomials, after factoring out (1+X)^(d+1), span the ordinary monomials on that block's full position interval

    I_i = [h a_i, h z_i + L−1].

These intervals are disjoint. Add one deeper band of width L starting at zero and depth d+h(q−1). Its remaining factor is

    (1+X)^(h(q−1)) = 1+X^h+X^(2h)+...+X^(h(q−1))

by the binary power identity. Consequently its j-th observation is the XOR of the q base observations at positions he+j across all blocks, for j=0,…,L−1. These are exactly L independent relations: the base rows are independent and span all deeper rows.

More strongly, multiply that displayed factor by *any nonzero* polynomial of degree <L. The q shifted copies cannot overlap, so the product has nonzero support in each I_i. Removing any base band therefore removes every possible deeper-band relation. Removing the deeper band leaves only disjoint monomial intervals. This proves minimality as a whole-subspace statement, not just a count for one selected tuple of bits. For constant prescriptions put zero on every base band and one on the deeper band: every proper subfamily is consistent; the full family fails all L closure equations.

For example b=5, h=L=2, q=4 gives four width-two depth-d bands starting at 0,2,4,6, and a width-two band at start zero and depth d+6. All four-way tests pass, while the two named closing equations reject the full constant prescription. When b−1 itself is dyadic one can choose q=b−1 and every band has the same width L.

## Exact probability and scope of transfer

With independent fair site bits, prescribed words have probability zero if any closing equation fails, and otherwise have probability 2^(−sum_i |I_i|). A proper family with prescribed words has probability 2^(−its total number of reads). These are reference-model counts, not a distributional claim about primes.

Conditionally on Dickson's conjecture for admissible affine linear forms, each compatible finite site word can occur on consecutive primes. To see this, assign strictly increasing even offsets giving the desired odd-prime residues mod 4. Impose on all offsets a common residue zero at each odd prime at most the number of marked sites, which is compatible by CRT. Choose the start in residue 1 at those small odd primes and an odd residue mod 4. For each remaining unmarked odd site between the marked sites, choose a distinct auxiliary prime larger than the full offset span and force that site to be zero there. None of the marked sites is zero at such a prime. The resulting affine forms for marked sites are admissible: their values already avoid zero at all primes dividing the progression step, and any other prime exceeds the number of forms. Dickson thus makes all marks prime infinitely often, while the guard primes force every intervening unmarked odd site composite for large enough starts. Even sites cannot intervene. This conditional transfer does not produce an unconditional prime occurrence.

The mechanism is comparable to the [prime-clock proper-subforest obstruction](https://github.com/eliottcassidy2000/math/blob/f02a1a13aebfd844709f88e5edf11949ab138518/research/gauss-crt-clock-cycle-sharp-bottleneck-and-proper-subforests.md): every local join can pass while the global read is pinned. Here the obstruction, unlike the prime-clock example, is a completely explicit XOR in the marked Hilbert-space-free parity model.
