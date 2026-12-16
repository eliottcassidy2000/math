# The normalized all-seam limit spectrum is a closed ray

Fix the width-eight gap prefix `(50,10)^4, 210^8, (770,10)^4` and continue only with full blocks of eight copies of a marked gap congruent to 90 modulo 120, just as in [the infinite sharp-doubling train](https://github.com/eliottcassidy2000/math/blob/029e9ea29cfc94f434374a1469ed9c2e33640e09/research/gilbreath-infinite-mixed-pascal-train-sharp-doubling-rate.md). Write D_j for the j-th mark, where D_3=770. Require a depth-eight local first exceedance at every seam and joint admissibility of every finite prefix on every prime wheel. Thus each new mark satisfies D_(j+1)>2D_j. This is a synthetic-tape model.

**Theorem.** The finite real values of lim D_j/2^j form an entire closed ray [L_*,∞). Let M_j be the smallest last mark among the legal j-block prefixes. For some uniform A,C and every j≥4,
```
(M_j+30)/2^j ≤ L_* ≤ (M_j+C j^A)/2^j .
```
Every L>L_* has a realization with L·2^j−D_j=O(j^A) for all sufficiently large j. No assertion of this error estimate at L_* is needed.

## Uniform one-step interval bound

From any legal prefix, retain an omitted residue at each relevant prime up to 8(j+1)+1. The newly relevant primes are larger than the number of previous addresses, so a missing residue exists. The eight new addresses are x+iE, 1≤i≤8, starting at the old endpoint x. In the coordinate E=90+120u, the forbidden set is empty at 2,3,5 and has at most eight residues at each remaining prime p; it is not all residues because E=0 mod p is locally safe. This is the same input as in Riemann's inclusion-exclusion.

The [fundamental lemma in the form of Tao's Corollary 19](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) gives a polynomial interval length uniformly over the prefix and retained omissions. In detail, let f_p be the forbidden count and set g(p)=f_p/p. For p>16, (1−g(p))^(−1)≤(1−1/p)^(−8)·exp(O(1/p²)); each of the finitely many smaller factors is bounded, since f_p<p. Mertens' product bound gives the sieve-dimension condition with exponent 8 and an absolute constant, and V(z)≫(log z)^(−8). For any squarefree d, CRT gives exactly ∏_(p|d) f_p bad-intersection residues modulo d. Their count on any interval of u has deviation at most 8^ω(d) from the expected density. Summing through D, the errors are O(D(1+log D)^7): 8^ω(d)=τ_8(d) on squarefree d, and the elementary convolution bound follows by summing reciprocals of the first seven factors. Set D=z^s with s a large fixed constant and take the u-interval length at least z^(s+2). The main term is at least half the unsifted density times length, which dominates that error. Taking z=8(j+1)+2 and absorbing the step 120 gives an integer bound H_(j+1)=O((j+1)^A) on the length, in E units, of an interval guaranteed to contain a legal mark. The guarantee also holds uniformly for any admissible prefix that did not store witnesses beforehand: choose them anew, then impose them during the extension.

The ray and compactness argument below is elementary given a summable weighted window. It goes through even with the original exp(O(j/log j)) window; the use of the fundamental lemma is what gives the polynomial remainder.

## Existence of the least ray endpoint

The numbers M_j/2^j are increasing because every larger prefix has a valid predecessor and strict growth. Appending a legal mark on each interval just above 2D_j shows the sequence is bounded. Let its limit be L_*. For any optimal j-prefix, repeating this extension yields a limit at most
```
M_j/2^j + ∑_(k>j) (H_k+1)/2^k.
```
To attain L_* itself, extract successively constant prefixes from the length-N minimizers as N grows. Each fixed coordinate i is an integer at most L_*·2^i, because all later normalized marks increase and every minimizer has normalized last mark at most L_*. The tree of possible prefixes is therefore finitely branching under these bounds. The extracted infinite train has limit at most L_*; every infinite train has normalized mark at least M_i/2^i, so its limit is exactly L_*. All finite prefixes are tested, so no fixed wheel can become full on the infinite union without having done so already at a finite stage.

Every next increment D_(k+1)−2D_k is at least 30 for k≥4, by the common congruence 90 modulo 120. Summing 30/2^(k+1) gives the displayed lower bound. The tail sum bounding the upper gap is O(j^A/2^j).

## Filling the interval above the endpoint

For a target L>L_*, choose a long prefix of an endpoint-minimizing train. Define the unnormalized reserve R_j=∑_(k>j)(H_k+1)2^(j−k). It is polynomially bounded and satisfies 2R_j=R_(j+1)+H_(j+1)+1. Start at j large enough that L·2^j−D_j≥R_j, possible because D_j/2^j≤L_*. Given that inequality, choose the next legal mark in the interval
```
[L·2^(j+1)−R_(j+1)−H_(j+1), L·2^(j+1)−R_(j+1)].
```
Its left endpoint is at least 2D_j+1, so the local hit holds. Its right endpoint preserves the reserve. The new deficit therefore lies between R_(j+1) and R_(j+1)+H_(j+1), proving the target limit and its error bound. This works for real L without any rationality assumption.

## Three archive checks

- [Erased switches and joint wheels](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erased-switch-joint-prime-wheel-moments.md): use CRT to multiply densities on complete periods, not to assume prime-wise choices are independent in short intervals. The sieve remainder is what makes the interval usable.
- [Growing-wheel motif packing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-growing-wheel-motif-packing-and-edit-density.md): admissible prefixes optimize separately; finite branching, not greed, certifies an infinite minimizer.
- [Rough-factor blind spot](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-growing-wheel-phase-rough-factor-blind-spot.md): passing all fixed wheels in this construction means keeping missing residues of a tape with free marks; it does not transfer to selecting actual consecutive primes or certify their run estimates.
