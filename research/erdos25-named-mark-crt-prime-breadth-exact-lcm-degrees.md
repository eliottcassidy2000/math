# Erdős #25: prime breadth compresses the named-mark transform

[Hardy's named centered retention transform](https://github.com/eliottcassidy2000/math/blob/19e51267cc198651300af65aeeb4a8b9cf035b2f/research/hardy-erdos25-named-thinning-transform-and-exact-cross-retention-covariance.md) has an exact Boolean inclusion-matrix rank threshold. [Littlewood's distinct-modulus parity chart](https://github.com/eliottcassidy2000/math/blob/b9a2d3ec76a3e0d780c759e6026033617627cb22/research/littlewood-erdos25-parity-carrier-sharp-prime-basis-crt.md) emphasizes that actual arithmetic supports matter. Here the required named degree is bounded by the number of prime coordinates, regardless of how many modulus rows there are, and for jointly compatible rows it is exactly an LCM-generation invariant.

## 1. Finite or infinite bank on r prime coordinates

Write C_q={x=a_q mod q}, H(x)={q:x in C_q}. Suppose the prime divisors of all the moduli belong to a set of r primes. For any finite S, the product indicator 1[S subset H] equals 1[x in intersection_(q in S) C_q]. If incompatible, it vanishes. Otherwise generalized CRT gives a single cylinder of modulus L=lcm(S). For each prime power exactly dividing L choose one member of S where that maximum exponent is attained. The selected subfamily T has size <=r, lcm(T)=L, and its intersection is the same cylinder: it contains the original intersection and both have the same Haar mass 1/L, or equivalently their compatible residues agree modulo L. For S empty the product is one.

Consequently EVERY named centered-mark transform of any order is either zero or is identical, after Hardy's normalization, to one of degree <=r. This remains true with arbitrarily high prime exponents and even infinitely many rows. The transforms with |S|<=r therefore recover all joint distributions (H,V) on W finite. For each finite Boolean cylinder of H use inclusion-exclusion to express its indicator in the products, reduce each product to degree r, and recover the V distribution using the generating function in t=1-p. Cylinder consistency determines the joint law on the countable product space. No independence of the original cylinders is needed.

In particular a single-prime system needs at most degree one, and a two-prime system needs at most degree two, even if the latter has an arbitrarily large bank. This is not a reduction to a finite number of modulus labels; low order and finite cardinality are distinct.

The bound is sharp: with r distinct primes and one zero row at each, the full Boolean cube is realized by choosing each residue zero/nonzero independently under CRT, with all patterns having positive Haar mass. Hardy's alternating null vector proves arbitrary conditional V laws cannot universally be recovered from degree <r. This extends the prime-coordinate necessity in Littlewood's particular parity carrier to the general named degree problem.

## 2. Exact degree for jointly compatible finite banks

Assume the entire finite family is CRT compatible (equivalently every pair of residue conditions is compatible). Choose a common CRT solution a, translate x by a and regard all rows as zero conditions. Let
    mathcal L={lcm(S): S subset of the bank}, including lcm(empty)=1.
For l in mathcal L define
    beta(l)=min{|S|:lcm(S)=l},  beta(1)=0.
Then the exact least degree that identifies arbitrary ordered conditional V laws in Hardy's named transform is
    d_min=max_(l in mathcal L) beta(l).
More precisely the dimension of the span of degree-<=k product indicators is exactly
    # {l in mathcal L: beta(l)<=k}.
Proof: a hit pattern H determines g=lcm(H). Its member rows are exactly the original q dividing g: if q|g and g|x-a, then q hits, while all hit q divide g. Conversely every g in mathcal L occurs as a hit pattern by taking x=a+g modulo the full lcm, with a positive-mass congruence class. Thus there are exactly |mathcal L| hit patterns. A product associated to l on a column g has value 1[l|g]. The full matrix on mathcal L is the zeta matrix of its divisibility poset, unit triangular after a linear extension. Its rows are independent over every field. Degree k exposes precisely the rows whose beta(l)<=k, so the rank formula follows. Hardy's kernel perturbation construction shows the degree is not merely sufficient but necessary for arbitrary ordered conditional distributions.

This converts a Boolean incidence-rank computation to a finite LCM breadth problem; no enumeration of all residues modulo the lcm is required. A shortest-path dynamic program computes beta(l) in O(K |mathcal L|) transitions: begin beta(1)=0 and add each original modulus as a possible current lcm extension, pruning repeats or self transitions. The bound d_min<=r follows again by one maximum-exponent witness per prime.

Examples:
- A divisor chain (e.g. all powers of one prime): degree one (unless all conditions are trivial). The nested filtration is read by singleton marks.
- All r separate prime rows: degree r and full 2^r-pattern cube.
- For r>=3, let M be a product of r distinct primes and use q_i=M/p_i. Any two distinct rows have lcm M; the only elements of mathcal L are 1, the r q_i and M. The degree-one rank is r+1 and degree two is exactly sufficient for all r+2 hit patterns. This can have enormous prime rank but needs only pairwise named reads.

## 3. Arbitrary finite residue bank: an exact CRT Gram alternative

For arbitrary residues, let f_S be the indicator of the intersection for each |S|<=k, including f_empty=1. The Gram matrix is exactly
    G_k[S,T] = integral f_S f_T dmu
              = 0 or 1/lcm(S union T),
where zero means CRT-incompatible and the empty lcm is 1. The compatibility test is pairwise agreement modulo gcd of every relevant pair. Because every finite hit pattern of positive Haar mass is a union of residue classes modulo the total lcm, this Gram rank over Q equals the rank of Hardy's subset incidence matrix over R: write G_k=M_k diag(mu(pattern)) M_k^T with strictly positive weights for the occurring columns. Thus the exact minimum named degree is the first k with rank equal to rank at r (or full bank degree if r is infinite). This is an exact finite certificate using rational arithmetic and pairwise CRT, not an estimate based on the number of labels. For compatible banks, section 2 further diagonalizes the indicator algebra without Gram inversion.

## 4. Why this is relevant and what is still absent

For the half-pressure test, high-order anonymous aliasing is not eliminated merely by a small number of primes in the moduli; Littlewood's parity construction concerns anonymous moments on a special carrier. But **high-order named** data past the prime breadth genuinely contain nothing new. One can investigate arithmetic pressure via its finite-prime-coordinate algebras and then ask what happens as new primes are admitted. The theorem does not show the actual pressure defect is zero, nor does identification of conditional V laws imply their arithmetic realization.

## Three historical mechanisms

* [March S284 Burnside wiggly-weight orbitals](https://github.com/eliottcassidy2000/math/commit/faff7af20a4e5a28f61b73c7a715eac9a231e8e3): pair data of a quotient can have much more information than the visible adjacency count. The exact rational CRT Gram here retains those pair incidences before computing what the named marks span.
* [September S15 Brocard divisor involution](https://github.com/eliottcassidy2000/math/blob/5528638aca20fdd694e28333f4ec9f3ca29569e8/05-knowledge/results/collatz_doubling_tower_brocard_20260927.md): the divisor involution keeps the fixed-point gate distinct from a scalar count. Here a hit pattern is likewise addressed by its actual join divisor, not its size.
* [December Gauss floor-reciprocity divisor board](https://github.com/eliottcassidy2000/math/blob/b1ab43f9839b59323b803576b65e380fc56e13a1/research/gauss-floor-reciprocity-divisor-balance-unimodular-board.md): replacing divisor labels by complementary divisors turns a zero-product test into a unit-triangular incidence board. The compatible congruence bank's exact LCM zeta matrix is the related unit-triangular read; the new rank is graded by minimum number of generator rows, not number of primes alone.

Status: exact structural identification theorem, with no assumption of arithmetic empirical-law realization beyond the setting of the named transform.
