# Circulant two-tiling boards: which products forget the input?

This specializes the [two-sided binary metagraph model](../two_sided_binary_metagraph_memory_20261202/README.md) to translation symmetry and extends the [Fourier-magnitude/permanent comparison](../nss_wick_domino_circulant_tournament_20261202/README.md). Three operations that all look like “squaring the board” behave differently: exact walk-count squaring reconstructs a tournament, parity squaring rotates the offset addresses by doubling, and Boolean squaring can hide different Hamiltonian counts.

## 1. A single cyclic offset word stores both tilings

A circulant C(a) on \(\mathbb Z/n\) has \(C(a)_{ij}=a_{j-i}\). In the paired upper and reflected lower triangles the tiles at positive displacement d are \((a_d,a_{-d})\). They encode neither arrow, either direction, or both directions. The diagonal is the separate bit \(a_0\). For a tournament \(a_0=0\) and \(a_d+a_{-d}=1\) for every nonzero d.

Working in \(\mathbb Z[X]/(X^n-1)\), the offset word is \(\sum_d a_d X^d\), and
\[
 (C(a)C(b))_{i,i+d}=\sum_{u\in\mathbb Z/n}a_u b_{d-u}.
\]
Thus multiplication joins two paired tilings by a middle offset u, not just by their two printed endpoint silhouettes. The output tiles of a square board are the two sums at d and −d; the output diagonal is the matched sum at zero. All statements below distinguish integer counts, Boolean existence, and \(\mathbb F_2\) parity. In a skew board with \(a_1=1\), the fixed tiling path \(0\to1\to\cdots\to n-1\) closes automatically: its last-to-first arc has the same offset 1. This is a subclass of fixed-path tilings, not a compression of all of them.

## 2. Exact directed squares reconstruct every labeled tournament

No circulant assumption is needed here. For adjacency A on n≥3 vertices let \(M=A^2-(A^2)^{\mathsf T}\), and let d_i be the outdegrees. From \(A+A^{\mathsf T}=J-I\) and symmetry of \(AA^{\mathsf T}\),
\[
 M_{ij}=d_i-d_j-(A_{ij}-A_{ji}).
\]
Summing over j and using \(\sum_j d_j=n(n-1)/2\) gives
\[
 d_i=(n-1)/2+\frac{\sum_j M_{ij}}{n-2},\qquad
 A_{ij}=\frac{1+d_i-d_j-M_{ij}}2\quad(i\ne j).
\]
The diagonal is zero. Thus **just the directional imbalance in two-step walk counts** recovers the complete pair of tilings, even without the symmetric part of the product. For a regular tournament the formula is simply \(A_{ij}=(1-M_{ij})/2\). At n=2 both orientations square to zero, so the threshold is sharp. This is an observer/reconstruction statement; the computation still counts walks, not Hamiltonian paths.

For an odd circulant order, parity gives an independent, different recovery. In \(\mathbb F_2[X]/(X^n-1)\) the square of the offset polynomial is obtained by doubling all offsets. Doubling permutes the residues when n is odd, so halving recovers the exact binary board, even outside the tournament slice. After j parity squarings the offset is multiplied by \(2^j\); the word returns exactly when this multiplier stabilizes its support. The orbit length divides \(\operatorname{ord}_n(2)\). This is a literal doubling dynamics on tile addresses, with no reference to a Collatz stopping-time assumption.

Boolean squaring gives a sharp contrast. At p=11, the skew supports
\[
 S=\{1,3,6,7,9\},\qquad T=\{1,6,7,8,9\}
\]
both have Boolean square \(J-I\), and both include the same fixed path step 1. Their exact Hamiltonian path totals are **93467 and 92411**, respectively. Thus the existence of a middle offset is not enough, even with the path seam pinned.

## 3. All integer powers at odd prime order

Let p be an odd prime, and \(C_S,C_T\) binary circulants with nonempty proper supports. For every integer \(m\ge1\),
\[
 C_S^m=C_T^m
 \quad\Longleftrightarrow\quad
 T=S+a\text{ for some }a\in\mathbb Z/p\ \text{with }ma=0 .
\]
In particular **every integer power coprime to p recovers the labeled input**; powers divisible by p forget precisely a common translation of the step support. This is translation of the step word, not rotation of the vertex labels (the latter leaves any circulant unchanged).

Indeed the uniform mode forces \(|S|=|T|=k\), and the primitive Fourier modes are nonzero: a proper nonempty Boolean mask cannot be a multiple of \(\Phi_p\). At a primitive root \(\zeta\), equality of powers forces \(f_T(\zeta)/f_S(\zeta)\) to be a root of unity in \(\mathbb Q(\zeta)\). The roots of unity in this field are \(\pm\zeta^a\). For completeness, a root of order e in the field gives \(\mathbb Q(\zeta_{\mathrm{lcm}(e,p)})=\mathbb Q(\zeta_p)\); equality of cyclotomic degrees forces \(\mathrm{lcm}(e,p)\in\{p,2p\}\). A minus sign would make the sum of the two shifted nonnegative masks a multiple of \(\Phi_p\); its coefficient sum \(2k\) is not divisible by odd p. For the plus sign the difference has coefficient sum zero, hence is the zero multiple of \(\Phi_p\). This proves the forward statement, and the reverse follows from commuting with the cyclic shift. Empty and full boards are separately identified by the uniform mode.

This uses the same prime cyclotomic rigidity that occurs in [Elspas–Turner's work on circulant graphs](https://www.sciencedirect.com/science/article/pii/S0021980070800680) and in our previous singular-value test. The observable here is different: an actual iterated composition with all endpoint labels retained.

## 4. A unique-glue classification, and the rotational exception

For subsets S,T of a finite abelian group, the integer product \(C_S C_T\) is still binary exactly when
\[
 (S-S)\cap(T-T)=\{0\}
\]
for nonempty supports. This follows by subtracting two distinct decompositions of an endpoint offset. This “no repeated middle label” condition is a two-factor version of the [Moore unique-route rule](../two_sided_binary_metagraph_memory_20261202/README.md), not a construction of a degree-57 Moore graph.

Let S be a tournament support in an odd group of size n≥5. Suppose \(a\ne0\) is missing from S−S. On each coset of \(\langle a\rangle\), the support is independent in the cyclic graph of step a. If there are g cosets, each has odd length, giving \(|S|\le(n-g)/2\); since \(|S|=(n-1)/2\), necessarily \(g=1\). Thus a generates the group, and the group is cyclic. A maximum independent set of an odd cycle has gaps of size two except for a single gap of size three: the gaps total n and there are \((n-1)/2\) of them. Therefore S is an arithmetic progression in step 2a of length \((n-1)/2\), with exactly \(\pm a\) missing from its difference support. The skew requirement makes the progression a multiplier image of \(\{1,\ldots,(n-1)/2\}\): in its own step coordinates it and its negative are intervals partitioning \(1,\ldots,n-1\), so the two intervals must be the two contiguous halves.

Hence the only tournament admitting a nontrivial binary product with a second circulant is, up to multiplier, the rotational tournament. The second support must consist of exactly two steps differing by \(\pm a\): three distinct steps cannot have all their nonzero differences in \(\{\pm a\}\) for odd n≥5. The resulting product is the all-ones matrix minus one cyclic shift, since there are n−1 distinct sums. In a noncyclic abelian group of odd order every tournament support has full difference support, and no such nontrivial unique-glue product exists.

The same rotational exception is exactly where prime-order power tomography can exchange converse tilings. If two skew supports differ by a nonzero shift a, combining the two skew identities gives \(1_S(x)-1_S(x+2a)=\mathbf1_{\{x=-2a\}}-\mathbf1_{\{x=-a\}}\). At prime order 2a generates the group, so along the 2a-cycle this Boolean word changes at just two places and is an interval. More explicitly the only skew translate other than S is −S: a translated interval in its step coordinates is skew only when it is one of the two halves. Conversely a rotational interval is symmetric around its midpoint, so its negative is a translate. At prime order p≥5 the only distinct skew boards with any common integer power are consequently the rotational/converse pairs at exponents divisible by p.

## 5. What the symmetric observer forgets: one bit per cyclotomic channel

Contrast the directed square with the observer \((C+C^{\mathsf T},CC^{\mathsf T})\), which retains unordered tile-pair occupancies and the number of common outgoing contacts. At each divisor \(d>1\) of n, evaluate the support mask at a primitive d-th root. That observer fixes its real part and modulus, so it determines the complex value up to conjugation. This choice applies simultaneously to all Galois conjugate frequencies of order d. The uniform mode is fixed, and the cyclotomic Chinese remainder decomposition determines the entire rational offset word given those choices. Thus an observer fibre has at most \(2^{\tau(n)-1}\) labeled binary boards (\(\tau\) is the divisor count); not all sign choices need be realizable in general. At prime order there can be only a board and its transpose. One marked discordant tile is enough to choose which of the two it is.

**Sharpness at every odd prime power.** For \(n=p^k\), fix any skew support R at order p. Independently choose a sign at each layer \(j=0,\ldots,k-1\). For steps of p-adic valuation j, include the step when its first nonzero digit lies in R or −R according to that sign. All \(2^k\) boards are distinct, skew, and have the same symmetric observer. At a frequency of order \(p^r\), layers \(j<r-1\) sum to zero because their later digits range freely. Layers \(j\ge r\) contribute their sizes, and only layer \(j=r-1\) contributes an oriented Fourier coefficient, conjugated by that layer's switch. Hence the magnitude and real part do not depend on the switches. These are **labeled** realizations; digitwise relabelings can identify their unmarked tournament classes.

This gives an explicit paired-tiling version of “keep the necessary middle state”: a symmetric closure discards a separate orientation sign on each cyclotomic channel, whereas keeping the directed two-step imbalance recovers them all. The Boolean example shows that simply recording the presence of a route in place of its weight loses still more, including information that can distinguish Hamiltonian totals.

Run `node replay.js` for finite exact checks and the Hamiltonian path certificates.
