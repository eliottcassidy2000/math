# A Hamming-puncture high eigenvalue reads the entire affine-dependency weight ledger

This extends the seminar's four-error plane/tetrahedron separation to all fixed error counts. Let \(A=\{a_1,\ldots,a_t\}\subset\mathbb F_2^d\) be a sparse error set, \(m=2^d>4t\). Define its binary **even affine-dependency code**
\[
D_A=\{c\in\mathbb F_2^t:\ \sum c_i=0,\ \sum c_i a_i=0\}.
\]
Write \(B_\ell(A)\) for the number of codewords of weight \(\ell\). The full boundary resolvent in the extended-Hamming-punctured half-cube is determined by these numbers. More strongly, among fixed-size sparse patterns the largest new root orders the ledgers **lexicographically** (smallest different weight first) for all sufficiently large \(m\). There is an explicit asymptotic gap.

## From affine dependencies to moments

Let \(S_A(b)=\sum_{a\in A}(-1)^{b\cdot a}\) for uniform \(b\in\mathbb F_2^d\). The small-pole measure before moving the slope-zero mass is that of \(X_A=4S_A(b)^2\). Its \(j\)-th moment is \(4^j\) times the number of ordered \(2j\)-tuples from \(A\) summing to zero. Record the parity vector of a tuple. It necessarily has even weight and lies in \(D_A\) exactly when the tuple sums to zero. For a parity vector of weight \(\ell\), the number of tuples having it depends only on \(t,j,\ell\); it vanishes for \(\ell>2j\), and for \(\ell=2j\) it is exactly \((2j)!\). Thus the moment transform is triangular in the even weight ledger.

This proves that the moments, hence the distribution on the finite list of possible squared values, are determined by the ledger. Conversely all the even weights can be recovered recursively from the moments. Equivalently, evaluating all affine Boolean forms on the \(t\) sites gives the dual code \(D_A^\perp\); its ordinary weight enumerator maps to the squared-sum distribution, with complements paired. No particular labeling of an error set is needed.

## First unequal ledger entry gives the exact leading gap

Consider two error patterns \(A,A'\) of the same fixed size \(t\), in arbitrarily large binary spaces (an affine embedding does not change their ledgers). Suppose their ledgers first differ at weight \(2j\). Let \(b=B_{2j}(A)-B_{2j}(A')\), and put \(H=(m-2t)^2\). The actual boundary resolvent is
\[
R_A(\lambda)=\mathbf E(\lambda-X_A)^{-1}-
 \frac1{m(\lambda-4t^2)}+\frac1{m(\lambda-H)}.
\]
The last two terms are common to both patterns. Near the high root, \(\lambda\sim m^2\), so the expansion from the fixed bounded small poles gives
\[
R_A(\lambda)-R_{A'}(\lambda)
=4^j(2j)!\,b\,\lambda^{-j-1}+O_t(\lambda^{-j-2}).
\]
Let \(\Lambda_A,\Lambda_{A'}\) be the zeros just below \(H\). At either zero, the small-pole contribution is \(m^{-2}(1+O_t(1/m))\), so \(H-\Lambda=m(1+O_t(1/m))\). On the interval between the zeros, the common high pole then contributes derivative \(-m^{-3}(1+O_t(1/m))\), while the low derivative is \(O_t(m^{-4})\). The mean-value theorem yields
\[
\boxed{\Lambda_A-\Lambda_{A'}
=4^j(2j)!\,b\, m^{1-2j}\big(1+O_t(1/m)\big).}
\]
If all ledger entries agree, the full channel resolvents and new spectra agree exactly, not just asymptotically. Since the possible ledgers of fixed length \(t\) form a finite set, the asymptotic ordering holds uniformly for sufficiently large \(m\) depending only on \(t\).

For four errors, a plane has one nonzero dependency of weight four and a tetrahedron none, so the first band split is \(384m^{-3}(1+O(1/m))\) in the scaled adjacency coordinate. The moment filtration explains why equal total quadratic mass does not prevent arrangement from being visible. It also specifies what is lost: nonisomorphic configurations with the same affine-dependency weight enumerator cannot be distinguished by this one channel spectrum.
