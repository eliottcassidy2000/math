# Every row depth has an exact marked phase charge

The [dyadic phase law](https://github.com/eliottcassidy2000/math/commit/2e0aea3070e587d074b73379bd5a2595f2a20ba7) charges every individual residue class when the row depth is a power of two minus one. At **every** depth d there is an exact projection replacing that rule: retain just the 1-bit positions of d in the column address. Each of the \(2^{\operatorname{popcount}(d)}\) projected classes contains an odd number of odd cells between opposite constant prime-ending blocks, and an even number between equal blocks. The number and type of phases here refer to prime **indices**, not numerical residues of the primes.

## All forced phase tests

Pad a finite binary corridor by its constant endpoint colors, with original initial and terminal runs at least d+1 bits long. The unpadded nonzero depth-d half-gap parities are the finite support of a binary polynomial \(F(z)\) (using global column exponents, or shifting them all to be nonnegative). As in the [corridor difference proof](https://github.com/eliottcassidy2000/math/commit/133600bf091f7c61c2feecd19ebd5704d7ecdb50),
\[
 F(1+y)=y^d(c+O(y)),\qquad c=b_{\rm left}+b_{\rm right}\in\mathbb F_2.
\]
Forward/backward indexing differs only by multiplying by a monomial, which preserves this leading coefficient and the lower zero coefficients; for the following tests use the actual column exponents. Fix any \(P=2^r>d\) and work with the vector \(v_i\) of defect-count parities at residues \(0\le i<P\). The coefficient of \(y^j\) for \(j<P\) is
\[
 \sum_{i<P}\binom{i}{j}v_i.
\]
Thus the rows \(j<d\) have value zero and row \(d\) has value c. These are **all** the constraints: take any vector with these low coefficients, set \(F\) to its degree-<P polynomial, and integrate via \(F/(1+z)^{d+1}\). Its coefficients are eventually the constant c, and a shift by a multiple of P gives arbitrarily many leading zeros without moving the residue labels. This realizes all such vectors by binary corridors, including a zero defect vector for the equal-color case. No converse real-prime realization is assumed.

By Lucas, the function \(i\mapsto\binom{i}{j}\bmod2\) is the product of the address bits selected by j. If \(S\) is the set of 1 bits of d, each assignment \(\alpha\in\{0,1\}^{S}\) defines an indicator
\[
 M_{\alpha}(i)=\prod_{j\in S:\alpha_j=1}i_j
                 \prod_{j\in S:\alpha_j=0}(1+i_j).
\]
Its highest numeric bit mask is d, with coefficient one. Every remaining term has mask a proper submask of d and hence smaller index. Consequently \(\sum_i M_\alpha(i)v_i=c\) for **every** assignment. This proof works with global columns despite carries under translation: shifting \(F\) preserves the same Taylor constraints and hence the same tests on absolute addresses. For d=5, the phase pairs modulo eight are \(\{0,2\},\{1,3\},\{4,6\},\{5,7\}\), and every opposite corridor charges all four odd. At the dyadic-minus-one depths, these groups are singleton residue classes.

## Smallest guaranteed unions of stripes

The minimum size of a set of phases guaranteed to contain a defect in every opposite binary corridor is exactly \(2^{r-\operatorname{popcount}(d)}\), attained by each group above. More generally, a phase set T gives a guarantee if and only if it contains the support of a binary test of the form \(\binom{\cdot}{d}+\sum_{j<d}a_j\binom{\cdot}{j}\). Sufficiency is its forced odd parity. Necessity follows from the alternative for a finite linear system: if the equations defining the affine syndrome have no solution vanishing on T, some combination of those equations supported on T has right hand side 1. If a syndrome vector does vanish on T, taking its representative polynomial as in the integration above gives a corridor with **no actual defect** on T, not merely even counts there.

To see the minimum weight of these tests, induct from the highest address bit. If the highest bit of d is zero, all terms are independent of the highest address bit, doubling the minimum from one lower-dimensional cube. If it is one, write the test as \(u(i)+i_{\rm high}w(i)\), with \(w\) a test at the lower mask. Each of the active \(w\) positions contributes exactly one across its pair of high-bit sheets; all other positions contribute zero or two. The lower bound is attained using \(u=0\). These two recursions give the advertised power of two and also recover the disjoint lower-bound proof for the total odd-cell count.

## Actual consecutive primes

Use \(b_i=(p_i-1)/2\bmod2\). Every corridor provided by the [localized Maynard application](https://github.com/eliottcassidy2000/math/commit/133600bf091f7c61c2feecd19ebd5704d7ecdb50) now supplies a distinct defect in **each global marked class**, giving \(\Omega(\log X)\) per class uniformly for \(d\le c_0\log\log X\). The arithmetic input is [Maynard, Dense clusters of primes in subsets, §6](https://arxiv.org/pdf/1405.2593#page=12), with the disjoint numerical boxes from that application; nothing about independence of the prime endings is used. For fixed d the [short-interval opposite-string lemma](https://github.com/eliottcassidy2000/math/commit/f1f60dff172e5a732a5bc7b8686a7959fe6a235d) gives a defect in each marked class inside each sufficiently large interval at its \(Y^{7/12+\varepsilon}\) scale, using runs of length at least d+1. For d=5 the [sieved equality corridor](https://github.com/eliottcassidy2000/math/commit/1b7b62cb5ba5610d2abe8c2418865cdb3ff172bf) has offsets 0,3,4,7, exactly one representative from each of the four groups. The [first-opposite depth clock](https://github.com/eliottcassidy2000/math/commit/f927b4579dc9a1c4dd55f8123afa49f7a409aa27) is a complementary one-wall read, rather than a claim about the whole two-wall corridor. None of these localizations pins a defect to the prime-3 apex.
