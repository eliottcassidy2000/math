# A positive-density obstruction to every finite Collatz graft clock bank

**Proved.** For the [S225 tournament graft](session225_graft_recovery_20261108/PROOF.md), fix any finite set of rooted seeds and any finite bound \(H\) on the number of shortcut Collatz steps permitted after harvesting a Hamilton-path count. There is a positive-density set of odd primes \(p\) at which the bank misses some unit residue already modulo \(p\), even allowing the seed, the graft depth, the itinerary, and the number of steps up to \(H\) to vary. In fact one can prescribe any positive upper bound on the fraction of residues covered by passing to a sufficiently thin positive-density set of primes. This is an obstruction uniform over that bank, not a restriction on placing arbitrary tournament counts or on one Collatz orbit.

On GRH for specified splitting-field zeta functions below, on an infinite sequence of primes a fixed finite seed bank needs at least
\[
                   \left(\frac{1}{10}-o(1)\right)\log_2 p
\]
shortcut steps to have any chance of covering every unit residue. This is complementary to the [sharp finite 3/23 readout](hardy_collatz_graft_sharp_fourteen_20261210.md): an individual bad prime can be repaired by allowing the word to vary, but no prime-independent finite word horizon repairs them all.

## 1. Split primes with a short common clock

The S225 transfer matrix \(K\) has determinant \(-8\) and characteristic polynomial
\[
                  F(X)=X^4-27X^3-37X^2+31X-8.
\]
Its splitting field \(L\) has Galois group \(S_4\): the polynomial is irreducible modulo \(11\) and has type \(1+3\) modulo \(3\), so the transitive group contains a four-cycle and a three-cycle, and cannot be the index-two subgroup \(A_4\). For the first check, \(X^{121}-X\) modulo \(F\) over \(\mathbf F_{11}\) is \(9X^3+3X^2+X+9\); the Euclidean remainders are \(5X^2+9X+1,\ 8X+9,\ 7\). This excludes every factor of degree at most two. At \(3\) the factors are \(X+1\) and the root-free cubic \(X^3+2X^2+1\).

Let \(\lambda_1,\ldots,\lambda_4\) be the roots and choose
\[
 L_m=L(\mu_m,\lambda_1^{1/m},\ldots,\lambda_4^{1/m}).
\]
It is normal: it is the splitting field of \(F(X^m)\) together with the indicated roots of unity. At an unramified prime \(p\nmid 2m\operatorname{disc}(F)\) splitting completely in \(L_m\), \(m\mid p-1\) and **all** eigenvalues of \(K\) in \(\mathbf F_p\) are \(m\)-th powers. Hence
\[
                          K^{(p-1)/m}=I\bmod p.
\]
By Chebotarev, such primes have density \(1/[L_m:\mathbb Q]\ge1/(24\varphi(m)m^4)>0\), ignoring finitely many primes. The case \(m=1\) already shows that at density \(1/24\) even unrestricted time for a single seed cannot hit all residues modulo \(p\). Larger \(m\) makes the loss simultaneous across any prescribed finite bank.

## 2. Reading a finite Collatz word does not enlarge the clock

For any seed vector \(x\), the scalar height \(h_j=(K^jx)_1\) takes at most \((p-1)/m\) residues on these primes. For a particular shortcut parity word of length \(h\) with \(s\) odd steps, the output at a valid start is an affine function of that height of the form \((3^s h_j+c)/2^h\). Since \(p\ne2\), the function sends the height residue set into at most the same number of residue classes. We can overcount by allowing that affine function even at starts where the word is not valid. Thus a bank of \(N\) seeds and lengths \(0\le h\le H\) lands in at most
\[
                  N(2^{H+1}-1)\frac{p-1}{m}
\]
residues. The actual odd-start constraint or any prescribed dyadic time class only removes possible starts. Taking \(m>N(2^{H+1}-1)\) misses units, and taking arbitrarily larger \(m\) proves the adjustable fraction statement.

The same mechanism applies to any finite family of invertible integral transfers with squarefree minimal polynomial over \(\mathbb Q\): use the compositum of their eigenvalue radical fields (and omit the finitely many bad reduction primes). It need not apply to a genuine unipotent factor, or to freely switching among several transfers at each step. This distinction matters: the positive [joint starting-clock banks](cauchy_chan_pak_graft_five_prime_clock_20261210.md) remain valid and are compatible with this obstruction for other primes.

## 3. A conditional logarithmic lower bound on the readout length

Take \(m=2^k\) with \(k\ge2\). The degree \(n_m=[L_m:\mathbb Q]\) is \(O(m^5)\), and the only ramified rational primes divide \(2m\operatorname{disc}(F)\): outside these primes the root polynomials \(X^m-\lambda_i\) have unit discriminants and the cyclotomic part is unramified. For a Galois field of degree \(n\), at a ramified prime \(\ell\) with index \(e\), the discriminant exponent is at most \(n(1+v_\ell(e))\). Indeed over the unramified subfield use an Eisenstein uniformizer polynomial. Its derivative's terms have distinct valuations modulo \(e\) at the uniformizer, and the leading term has valuation \(e-1+e\,v_\ell(e)\), giving the bound by the different formula. As \(e\mid n\), summing gives
\[
                   \log|\operatorname{disc}(L_m)|=O(n_m\log m).
\]
Under GRH for the Dedekind zeta functions of these \(L_m\), the [effective Chebotarev bound](https://www.ams.org/mcom/1996-65-216/S0025-5718-96-00763-6/S0025-5718-96-00763-6.pdf) supplies an unramified completely split prime \(p_m\ll(\log|\operatorname{disc}(L_m)|+n_m)^2\). The cyclotomic part forces \(p_m\equiv1\bmod m\), so these primes tend to infinity and eventually avoid the fixed bad primes. As \(p_m\ll m^{10}(\log m)^2\), the bound of section 2 gives the claimed lower horizon even allowing a variable word and any seed in the fixed bank. This application assumes GRH for the indicated possibly nonabelian fields, not merely the Dirichlet GRH considered in the main window project.

The [finite replay](../../04-computation/experiments/chan_pak_graft_chebotarev_period_obstruction_20261210.js) finds concrete certificates \(p=47,857,65809,52321,789571\) for \(m=1,2,3,4,5\) respectively, testing \(X^{(p-1)/m}=1\bmod F\) over the prime field. The archival inputs are [S225](../../00-navigation/S225.md) for the physical transfer, [S238](../../00-navigation/S238.md) for orbit restrictions surviving the choice of seed, and [S174](../../00-navigation/S174.md) for a separate instance of a local arithmetic obstruction to an entire constructor family.
