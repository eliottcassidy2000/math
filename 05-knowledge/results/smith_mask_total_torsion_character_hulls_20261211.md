# The torsion product of a multiplication mask ignores all single-target phases

**Proved.** For an arbitrarily gapped list of nonzero target valuations modulo \(p^e\), with one target per valuation, the product of all nonzero Smith factors has a closed formula. The individual \(p\)-powers need not be phase-independent. For several targets of one valuation, the correct additional data are the unit-character sums. These always give the rational rank and, in the nonsingular compressed case, the entire torsion product.

## 1. All possible maximal minors, not just the rational rank

Let \(M_{x,y}=w_{xy}\), where \(x,y\) range over residues modulo \(p^e\) and \(w_0=0\). List the supported valuations \(t_0<\cdots<t_k\); \(t_{-1}=-1,t_{k+1}=e\). Set \(\phi_n=\varphi(p^n)\) for \(n\ge1\) and \(\phi_0=0\). When each valuation has exactly one target of nonzero integer weight \(w_j\), the rank and torsion product are
\[
 \begin{split}
 R &= \sum_{j=0}^k(t_j-t_{j-1})\phi_{e-t_j},\\
 |\operatorname{Tor}(\operatorname{coker}M)|
   &=p^{D}\prod_{j=0}^k |w_j|^{(t_j+1)(\phi_{e-t_j}-\phi_{e-t_{j+1}})},\\
 D&=\sum_{j=1}^k(t_j-t_{j-1})(t_{j-1}+1)\phi_{e-t_j}.
 \end{split}
\]
In particular for a binary mask there is no extra torsion at any other prime. The displayed \(D\) is independent of the unit addresses even when all gaps are unequal or when more than three valuations are used.

For a shell \(i\le t_k\), let \(b_i=\min\{t_j:t_j\ge i\}\), \(n_i=e-b_i\). A row in the shell is completely determined by the unit address modulo \(p^{n_i}\), because every target it can see has valuation at least \(b_i\). Columns have the same property. Discard all unused shells and keep one row and one column for each type. By subtracting duplicate rows and then columns, these operations are integral and leave a square matrix \(K\) with \(\sum_i\phi_{n_i}=R\) rows. When \(K\) is nonsingular, every maximal minor of \(M\) is zero unless it chooses exactly one of each row and column type, in which case it has magnitude \(|\det K|\). Their nonzero count is
\[
             p^{\,2\sum_{i=0}^{t_k}(e-i-n_i)\phi_{n_i}}.
\]
Indeed each retained row type on shell \(i\) has \(p^{e-i-n_i}\) lifts, and row and column choices are independent. This is an exact saturation index, not a rational determinant of the original singular matrix.

## 2. Character hulls and the compressed determinant

Inverting all column unit addresses within their shells is an integral permutation. Then the contribution with shell sum \(t=i+j\) is a convolution: reduce from \(G_{n_j}=(\mathbf Z/p^{n_j})^\times\) to \(G_{e-t}\) by summing, apply the target-unit convolution, and pull back to \(G_{n_i}\). If \(\chi\) is a character of minimal level \(n\) (put all characters factoring mod \(p\) in level \(1\)), the block on that character is zero for \(n>e-t\). Otherwise its scalar on the canonically pulled-back character vector in the two shells is
\[
   p^{n_j-e+t} S_t(\chi),\qquad
   S_t(\chi)=\sum_{u\bmod p^{e-t},\ p\nmid u}w_{p^tu}\chi(u)^{-1}.
\]
The same character bases are used on rows and columns of the address-inverted matrix, so they do not introduce any determinant factor. Only shells \(i\le \max\{t_j:t_j\le e-n\}\) have this character in the first place.

For **arbitrary** integer weights and arbitrary numbers of nonzero targets per supported valuation, define
\[
                 h(\chi)=\max\{t\le e-n:S_t(\chi)\ne0\}.
\]
If there is no such \(t\), the character contributes zero to the rank. Otherwise reverse columns \(0,\ldots,h(\chi)\): the block becomes triangular with nonzero diagonal from \(t=h(\chi)\), and all shells beyond it are unused on that character. Thus the exact rational rank is the sum of \(1+h(\chi)\) over the characters for which it is defined, each counted once at its minimal level. This conclusion includes the singular case. For instance with binary targets \(\{1,4\}\) modulo 5, the two characters with \(\chi(-1)=-1\) have zero top coefficient, and rank is two, not four.

The compressed matrix is nonsingular precisely when each \(\chi\) reaches its full valuation hull \(t=\max\{t_j:t_j\le e-n\}\) whenever that hull exists. In this case multiply the antihull diagonal determinants. For \(t=t_j\) the power of \(p\) per character is
\[
                     \sum_{i=0}^{t_j}(n_i-e+t_j)
               =\sum_{a\le j}(t_a-t_{a-1})(t_j-t_a).
\]
There are \(\phi_{e-t_j}-\phi_{e-t_{j+1}}\) characters in that band. Partial summation of these powers gives \(D\) above: the difference of successive inner sums is \((t_j-t_{j-1})(t_{j-1}+1)\). The remaining determinant factor is
\[
          \left|\prod_j\prod_{\substack{\chi\ \text{of minimal level }n\\
                               e-t_{j+1}<n\le e-t_j}}
                                     S_{t_j}(\chi)^{t_j+1}\right|.
\]
Terms are grouped over entire Galois-stable character sets, so the product is an integer up to sign. With one target, \(S_t\) is a nonzero weight times a root of unity, yielding the claimed formula. With several targets the factors can instead generate foreign-prime torsion; the binary targets \(\{1,2,4\}\) modulo 5 give rank four and determinant magnitude \(3\). In the singular case the character rank formula still holds but the above full determinant cannot give the maximal-minor gcd: dropping a rational character subspace does not specify a saturated integer basis.

## 3. What is kept and what is lost

The [prime-inverted rank theorem](multiplication_mask_many_nonzero_valuations_localized_smith_rank_20261210.md) used fiber averaging after inverting \(p\). Here literal duplicate removal is the integral sidecar that makes the character determinant compute the torsion product even at \(p\). It does not make the individual factors phase-blind. In the [three-target AP case](smith_three_ap_valuations_complete_20261210.md), modulo \(2^{10}\) with valuations \(4,5,6\), two phases change the individual residual powers but both have exponent sum \(128=5\cdot16+6\cdot8\). This is the distinction between index and precision loss in [S253's Laurent collision](../../00-navigation/S253.md), recovered here through an explicit compressed-lattice map, not an interpretation of phases as independent charges.

The [integer replay](../../04-computation/experiments/smith_mask_total_torsion_20261211.js) checks 185 cases by Bareiss elimination of literal compressed matrices, with 62 gapped cases and 92 weighted cases. It compares every duplicate row against the original weight map and independently changes the selected lifts on one side. Next test: recover the *distribution* of exponents for four targets while respecting the now fixed sum. The zero target is excluded throughout.
