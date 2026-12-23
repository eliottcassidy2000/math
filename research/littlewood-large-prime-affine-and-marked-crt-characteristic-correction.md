# Large-prime affine and marked CRT witness budgets: exact characteristic-two correction

2026-12-23. Extends [large-prime characteristic split](https://github.com/eliottcassidy2000/math/commit/a38aa5426010ae473d36ca4f17459145a7954802) and the peer combined witness+globally-deficient bound. There are two distinct problems: a general affine mandatory seed, and a homogeneous list with globally bad indices. At large primes we can solve both exactly; the latter retains the homogeneous obstruction even after complementing the bad bits.

Let r>=2, N0=2^r-1, and H=(N0+2)^((N0+2)/2)/2^(N0+1), the 0/1 determinant bound for N0+1 columns (one extra affine coordinate). All statements concern top elementary primary layers, including vector-valued layers and arbitrary higher valuations.

For any affine seed b, take an inclusion-minimal list of n free rows whose addition to b gives full prime support. If all r primes exceed H, n<=r, sharp. If one prime is 2 and all the remaining ell=r-1 primes exceed H, n<=2ell+1=2r-1, sharp.

For a homogeneous list with at least one full-order subset, let W be ANY inclusion-minimal full-order witness, D the set of indices that occur in NO full-order subset. Then
    |W|+|D| <= r          all r primes >H,
    |W|+|D| <= 2r-2       prime 2 plus other primes >H.
Both are sharp. In particular |D|<=r-1 or 2r-3 respectively, and these bounds on bad indices are themselves attained already with a singleton W. The latter bound is one less than what a direct affine estimate alone would give.

## 1. Rank lift and affine tensor ceiling

For each top layer choose a scalar detecting character/linear functional nonzero at the successful total. The Boolean product of (1-character of the affine sum) is a nonzero delta at the full corner on an inclusion-minimal witness. As in the peer proof, its expansion contains at most 2^r separable exponential terms, all factors (1,z) with z!=0. Successive slice subtraction proves n<=N0. On a large prime shore, form the 0/1 rows (1,x) of the subset vectors where its affine sum vanishes. The successful row (1,1,...,1) is not in their span mod p. The determinant bound on minors with at most N0+1 columns implies the same noncontainment over Q. There is therefore an affine rational form L_j vanishing at all these rows but nonzero at the full corner. Extra zeros are allowed; we only need the original failed corners to vanish. If all primes are large, product of the r affine forms equals a nonzero delta; multilinear degree gives n<=r. The homogeneous all-large example using one row active on each separate shore attains this even with zero seed.

## 2. One small prime 2: affine ceiling and equality shape

For the prime-2 shore, choose a scalar linear functional detecting the full affine sum. Let A be the free indices active in that functional, and let c be its reading on the seed b. In sign variables y_i=(-1)^x_i, its successful side is the support of 1-(-1)^c product_(i in A)y_i. Product P of the ell lifted affine forms from the other primes has degree <=ell on the Boolean cube. Multiplying by this parity factor gives a nonzero delta at the full corner. Fourier support lies in the union of Hamming balls of radius ell about empty and A. A delta has every Fourier coefficient nonzero, so those balls cover the entire n-cube. Their necessary covering radius is n-ceil(|A|/2), giving n<=2ell+1.

At equality n=2ell+1 the covering requirement forces |A|=n. Since the full corner is successful in the prime-2 functional and n is odd, c=0. Hence P vanishes at every odd-parity corner other than the full corner, and is nonzero there.

The bound is attainable in the affine problem. Take 2ell+1 copies of a direction with scalar value 1 in every primary layer, seed 0 at prime 2 and seed -(2j-1) at large prime shore j=1,...,ell. Every even count fails parity, while every positive odd count below 2ell+1 fails its corresponding large shore. Full count succeeds because all those primes exceed 2ell. The bound is independent of the prime-power heights.

## 3. New rigidity: the saturated affine polynomial cannot vanish on ANY even corner

The characters indexed by subsets of size at most ell form an orthogonal basis on the odd-parity half cube of dimension 2^(n-1): each complementary pair of characters agrees up to sign there, and precisely one of each pair has size <=ell. Consequently the degree-ell P in the equality case is uniquely determined by its values on that half cube. At a Boolean corner x of Hamming distance j from the full corner,

    P(x)/P(full) = 2^(-(n-1)) sum_(d=0)^ell K_d^(n)(j),

where K is the binary Krawtchouk coefficient [z^d](1-z)^j(1+z)^(n-j). For even-parity x, j is odd. Partial sum is the coefficient
    sum_(d=0)^ell K_d^(n)(j)
     = [z^ell] (1-z)^(j-1)(1+z)^(n-j)
     = K_ell^(2ell)(j-1).
Put j-1=2a, 0<=a<=ell. By the elementary binomial symmetry
    binom(2ell,2a) K_ell^(2ell)(2a)
       = binom(2ell,ell) K_(2a)^(2ell)(ell),
and the latter K coefficient is [z^(2a)](1-z²)^ell=(-1)^a binom(ell,a). Therefore the value at EVERY even corner is nonzero. This is stronger than testing just P(0), and precisely what is needed after complementing a marked bad set.

## 4. Exact cumulative marked budget

On W union D, the only successful subset is W: a subset containing any element of D is impossible by definition, and every proper subset of W fails by minimality. Complement all variables corresponding to D, so the unique successful corner becomes all ones. This is an affine problem with seed=sum_{i in D} a_i and free rows a_i for i in W, -a_i for i in D. Apply the affine bounds to obtain the all-large estimate <=r and the mixed estimate <=2ell+1.

Suppose the mixed estimate were saturated. Crucially the rational forms for the large primes can be chosen HOMOGENEOUS in the ORIGINAL subset variables by rank lifting the original zero-subset indicator rows (no affine coordinate needed). After complementing D they are affine of degree one; their product vanishes at the Boolean corner corresponding to the original empty subset, since the homogeneous forms vanish at empty. The prime-2 functional at the original empty subset is zero, and in the saturated complemented problem c=0 and all free bits active. Therefore the corresponding complemented corner is even parity. Section 3 proves P is nonzero at every such corner, contradiction. Hence the actual combined budget <=2ell=2r-2. This recovers the peer homogeneous result when D=empty, and now handles every marked bad-set size simultaneously.

The total bounds are sharp by the peer unmarked constructions (D empty). To achieve the BAD count bounds with |W|=1 explicitly:
* all large primes: anchor b has value 1 in every shore. Add r-1 bad rows, each value -1 at a distinct shore and 0 elsewhere, leaving one shore active only in b. Without b that last shore fails; with b any nonempty bad subset cancels its own shore. Thus D has r-1 elements.
* prime 2 plus ell large shores: b has value 1 at prime 2, value 1 on one anchor-only large shore, and value -2j on each remaining large shore j=1,...,ell-1. Add 2ell-1 copies of a row active with 1 at prime2 and each of those ell-1 large shores, zero at the anchor-only shore. Without b no subset succeeds. With b, positive odd repeat counts fail parity, and positive even counts <=2ell-2 cancel one of the assigned shores. Anchor alone succeeds; all 2ell-1 added rows are bad. This realizes 2r-3 even when ell=1 (no further large shores, one bad row).

In particular for four sufficiently large odd primes the exact combined budget is four and maximal bad count three; for 2 plus three sufficiently large primes the affine free ceiling is seven but combined homogeneous budget six, maximal bad count five. This is a literal distinction between a fixed seed and a globally excluded mark, not just a bound on separate optimizations.

## Archive dictionary

* [Vandermonde tail polygonal/polyhedral staircase](https://github.com/eliottcassidy2000/math/blob/6659c580149dce33855c832c3628db3b272ba177/03-artifacts/drafts/vandermonde-tail-polygonal-polyhedral-2026-07-15-S313.md): determinant stabilization removes the large-characteristic ambiguity, while the small parity shore keeps one extra affine degree of freedom.
* [Mirror-half Fourier corners](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/arithmetic-tensor-mirror-half-pareto-and-subgroup-order.md): exact complementary-character basis on one parity half; the opposite half has a forced nonzero signature, not arbitrary completion.
* [Marked divisor-board minimum columns](https://github.com/eliottcassidy2000/math/commit/6f13d1fb9b890e3cdd1a7ca277d3f675f0461591): the combined physical support is exactly bounded, even though separate unmarked capacities do not see bad indices.
* [Two-primary marked exception](https://github.com/eliottcassidy2000/math/commit/09486159a363d083e4665d6b84e051ba11c87b5e) is completely general (not restricted to large primes). The present theorem explains the all-large and one-small-characteristic asymptotic regime at any number of primary shores.

Intermediate odd primes <=H are not covered. The determinant cutoff is merely sufficient, and no Fermat, Collatz or absolute shtuka theorem follows.
