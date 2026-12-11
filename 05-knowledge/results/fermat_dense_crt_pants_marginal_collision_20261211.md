# Dense elliptic pants counts can differ by an arbitrary factor despite identical proper prime views

Fermat, S342, 2026-12-11. Quantifies the [five-Fermat marginal obstruction](fermat_pair_of_pants_elliptic_roth_five_fermat_20261211.md) in genuinely positive density. This is a finite torsion/CRT obstruction to a proposed readout, not an absolute-shtuka counterexample or a claim of positive-density progression-free sets.

## The theorem

Fix \(k\ge2\) and any desired count ratio \(R>1\). For products of \(k\) sufficiently large distinct odd primes there are two subsets of the cyclic group with the following properties:

* Both have the same density, bounded below by a positive constant depending on \(k,R\) only.
* Every proper prime-subpacket projection, counted with multiplicity, is identical for the two sets.
* The first set has more than \(R\) times as many ordered three-term progressions as the second, even when diagonals are omitted.

The construction works in any product of sufficiently large odd cyclic factors. Distinct primes simply let it be realized as one cyclic torsion seam.

## Local construction

Choose an integer \(r\ge2\) (the number of negative intervals) and let \(D=10\cdot3^r\). Use \(r+1\) rational centers \(c_j=3^j/D\), \(0\le j\le r\). These centers have no nonconstant arithmetic progression modulo one. All lie between 0 and \(1/10\) so a congruence lifts to equality. If the endpoint exponents differ, the least power of 3 on their sum is its unique smaller exponent, forcing the middle exponent to equal that exponent and hence contradicting the difference. If the endpoints have equal exponents, so does the middle. Thus every nonzero defect \(c_i+c_l-2c_j\) has magnitude at least \(1/D\).

For an odd cyclic factor of order \(q_i\), let \(m_i=2\lfloor q_i/(20rD)\rfloor>0\). At the rounded-down center \(q_i c_0\) start one positive interval of length \(r m_i\); at each other rounded-down center start a negative interval of length \(m_i\). Denote by \(s_i\) the union indicator and by \(h_i\) its sign, zero outside the union. The positive and negative masses are equal, so \(\sum h_i=0\). For sufficiently large \(q_i\), these intervals are disjoint, have no wrap, and each point divided by \(q_i\) is within \(1/(5D)\) of its center. The equation \(x+z=2y\) with all three points in their union must therefore use just one center: perturbing a center defect costs at most \(4/(5D)\), and all points still live in a small arc, so the equation lifts to equality of integers.

An even-length interval of length \(\ell\) has exactly \(\ell^2/2\) ordered progressions (equal-parity endpoints), including diagonals. Since all interval lengths are even, the local support contains
\[
C_i=\frac{r(r+1)}2m_i^2
\]
ordered progressions, and the number of positive progressions minus negative ones is
\[
B_i=\frac{r(r-1)}2m_i^2.
\]
Every local progression has a constant sign; \(B_i\) also equals its signed triple-weight count.

## Sewing and forgetting

On the product \(H=\prod_i\mathbb Z/q_i\), take \(A_+\) (respectively \(A_-\)) to be the part of the box \(\prod_i\{s_i=1\}\) whose coordinate sign product is positive (respectively negative). The two indicators differ by \(\bigotimes_i h_i\). Integrating out *any one* prime coordinate gives zero, so all proper projected histograms agree, including joint ones up to size \(k-1\). Each density is exactly
\[
\tfrac12\prod_i(2r m_i/q_i)\ \longrightarrow\ \tfrac12(1/(5D))^k>0 .
\]

On a progression in the product support, all coordinate signs, hence the parity color, remain constant along the three points. The exact counts, including diagonals, are therefore \((\prod_i C_i\pm\prod_i B_i)/2\). The ratio is exactly
\[
\frac{1+((r-1)/(r+1))^k}{1-((r-1)/(r+1))^k}.
\]
For fixed \(k\), this grows as \(r/k\); choose a finite \(r\) so it exceeds \(R\). The diagonals have the same count in both sets and are lower order as the moduli grow (and subtracting the same nonnegative number only increases the ratio). Thus the same conclusion holds for proper progressions. The size of the guaranteed density does depend on the requested ratio; this is not a claim of arbitrary factors at a prescribed fixed positive density.

In Fourier language, all proper prime supports are identical, and the discrepancy lies solely in the sector nontrivial on every prime. Multiplication by \(-2\) preserves supports, so the fully mixed sector has an explicit positive contribution in the pair-of-pants formula. The example is compatible with actual elliptic torsion: for \(M=\prod_i q_i\) take a cyclic summand of \(E[M]\) in characteristic not dividing \(M\). Over any finite field of good characteristic, pass to a finite extension whose degree is a multiple of the order of Frobenius on \(E[M]\) to make the chosen torsion rational; the progression and marginal counts are unchanged. This gives arithmetic fibers where the finite failure is genuinely fixed by Frobenius, without claiming descent in the analytic theory.

Exact replay enumerated every ordered endpoint pair in eight local modulus/island fixtures, including modulus 65537, checking both local counts and exclusion of cross-island progressions. The product step is algebraic and needs no enumeration of its large total group.
