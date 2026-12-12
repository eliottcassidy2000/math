# Partial split-character seams: an optimal nested bank at every precision

**Theorem.** For the fully split character read of a regular cyclic \(n=p^a\)-port register, fix a budget of \(s\) distinct marked characters. The first \(s\) powers of a primitive \(n\)-th root simultaneously minimize the hidden residue-digit count at *every precision* \(\pi^k\) over all banks of that size. These optima are nested in \(s\). The same is true of the worst-case fiber size even if an observer is allowed to choose its next character from previous answers. Here \(\pi=\zeta_n-1\), coefficients are in \(\mathbb Z_p[\zeta_n]\), and a query returns one **individual marked character**, not an entire rational Galois orbit.

This is a different optimization from [choosing whole rational cyclotomic sheets](https://github.com/eliottcassidy2000/abstract-structures/blob/7b77ee032338004015c6c246b18ef8af57755394/mechanisms/euclid-optimal-partial-cyclotomic-sheet-observer.md). It uses [Bhargava's P-ordering](https://collaborate.princeton.edu/en/publications/p-orderings-and-polynomial-functions-on-arbitrary-subsets-of-dede/) and complements the [full split Smith calculation](littlewood_split_character_smith_for_abelian_port_seams_20261212.md). We give the needed determinant and optimality arguments directly.

## Fixed bank and optimal rank profiles

Write \(V_S\) for polynomial evaluation of all \(n\) coefficient directions at the roots indexed by \(S\subseteq\mathbb Z/n\). For \(0\le t\le s=|S|\), the valuation \(\delta_t(S)\) of its \(t\)-th determinantal divisor is
\[
\delta_t(S)=\min_{T\subseteq S,\ |T|=t}\ \sum_{\{i,j\}\subseteq T}p^{v_p(i-j)},\qquad \delta_0=0 .
\]
For fixed rows \(T\), any minor in \(t\) distinct coefficient columns is an alternating polynomial in the root variables and therefore divisible over \(\mathbb Z\) by the Vandermonde. Columns \(0,\ldots,t-1\) attain the divisor exactly. Taking the minimum over \(T\) proves the formula.

For \(h\ge1\), let \(c_{h,r}\) be the occupancy of residue \(r\bmod p^h\) in \(T\). Then the objective is
\[
\binom t2+\sum_{h=1}^{a-1}(p^h-p^{h-1})\sum_{r\bmod p^h}\binom{c_{h,r}}2.
\]
For each \(h\) the last sum is minimized when occupancies differ by at most one (moving one point from a count at least two larger reduces the sum). The consecutive segment \(\{0,\ldots,t-1\}\) realizes all those minima simultaneously. Therefore the bank \(\{0,\ldots,s-1\}\) minimizes **each** \(\delta_t\), with equality at a given \(t\) for any bank containing a \(t\)-set balanced at every residue level. Translates and unit dilates of the consecutive segment are also optimal.

If \(e_1,\ldots,e_s\) are the sorted Smith exponents, the exact hidden digits at precision \(\pi^k\) are
\[
(n-s)k+\sum_{i=1}^{s}\min(e_i,k)
=\min_{0\le t\le s}\left[\delta_t(S)+(n-t)k\right].
\]
The unrestricted factor \((n-s)k\) is important: missing characters cost free directions even if the measured map has no ramified loss in those directions. The same bank minimizes this number for every \(k\). For adaptive choices, follow the all-zero transcript. The chosen characters on that branch form one fixed bank, and its whole kernel gives the same transcript. Its size lower-bounds the worst-case fiber of the strategy. The optimal nonadaptive bank attains that bound, since every nonempty fiber of its linear read is a coset of a fixed kernel.

## Greedy coordinates for any bank

A direct way to evaluate a nonoptimal bank is to order its roots by greedily minimizing the valuation of the product of differences to roots already chosen (a P-ordering). In Newton columns the resulting evaluation matrix is lower triangular. The chosen minimum valuation is a common factor in the corresponding column, including all entries below that diagonal; after removing those factors its diagonal is a unit. The chosen valuations are nondecreasing, because as the selected set grows each remaining root's cost can only rise. They are exactly the sorted Smith exponents. The consecutive segment uses the simpler weights \(e_{j+1}=\sum_{r=1}^j p^{v_p(r)}\).

For eight cyclic ports and four marked characters, the bank \(\{0,1,2,3\}\) has exponents \((0,1,3,4)\), while \(\{0,2,4,6\}\) has \((0,2,6,8)\). At \(\pi^5\) the two banks leave respectively 28 and 32 hidden digits in the eight coefficients. Same query budget, a factor of 16 in worst-case fiber size.

For an abelian product and a **Cartesian** bank of prescribed per-factor sizes, this also shows the per-coordinate balanced representatives minimize the full product reading at every precision. The evaluation matrix is a Kronecker product, so Smith exponents add. Fixing all but one factor reduces its contribution to sums of the same truncated-exponent objective at shifted cutoffs; each is minimized by its balanced bank. No optimality among unrestricted non-Cartesian banks is claimed, and minimizing hidden volume here does not by itself optimize hidden-ideal powers.
