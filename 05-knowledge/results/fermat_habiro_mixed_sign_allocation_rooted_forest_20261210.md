# Rooted rainbow forests optimize every mixed-sign conductor allocation

Work in the fully glued binary coefficient model with \(r\ge2\) inertia axes and \(m_i\ge1\) distinct conductor primes on axis \(i\), each fixed to class \(1\) or \(7\bmod8\). Each axis radicand is the product of its signed prime discriminants. Write \(o_i\) for the parity of the number of negative discriminants in bundle \(i\), and \(D=\binom r2\). The [positive allocation theorem](https://github.com/eliottcassidy2000/math/commit/70df25a2620399c37bd6bc4b053f38e8488b2214) uses a rainbow forest. [Parmenides's two-negative-site argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796931825274079) showed that a single odd pair saves one site. Here the addition of one common root handles *all* parity patterns and all fixed allocations.

The smallest attainable coefficient kernel dimension is
\[
 \boxed{\quad
 \max\left(0,\ \max_{\substack{S\subseteq[r]\\|S|\ge2}}
       \left[\binom{|S|}2+
              {\bf1}_{\sum_{i\in S}^{\mathbf Z} o_i\le1}
                  -\sum_{i\in S}m_i\right]\right).
 \quad}
\]
The sum of the \(o_i\)'s in the indicator is an integer count. Thus for a prescribed number of odd and even axes in \(S\), use the smallest bundles from each class. This checks the optimum over only two prefix indices. The prime \(2\) splits by the fixed residue classes, and the real image is cyclic; neither contributes a bivector.

## 1. Each odd column is a root incidence coset

At axis pair \(ij\), the entire column of local bivector coefficients is confined to the two corresponding site bundles. Its total parity is \(o_i o_j\) by quadratic reciprocity, as in the [joint invisibility calculation](https://github.com/eliottcassidy2000/math/commit/fe42bb51cd97c5f4ea592b80b42a2413ebd51118). More precisely, independent cross-bundle Legendre bits add the binary complete-bipartite incidence span, which is the even subspace on those sites. Thus the column can be *any* vector on its two bundles with the indicated total parity, independently of all other columns. Since CRT and Dirichlet realize the directed signs compatible with reciprocity, this independence is an arithmetic construction as well as a linear algebra statement.

Adjoin one virtual site \(*\), and extend every site vector by its total parity in the coordinate \(*\). This embedding preserves binary linear independence. For an even color the allowed set is the span of the complete bipartite edges on the two bundles; in particular we can choose a single such edge. For an odd color the allowed columns correspond to vectors in the span of the star edges from \(*\) to the two bundles, with coefficient one at \(*\); in particular we can choose any one star edge of that color.

For any color set \(A\), the maximum rank among its columns is bounded above by the graphic rank of the union of the candidate edge sets just described. Conversely [Rado's independent representative theorem](https://doi.org/10.1093/qmath/os-13.1.83), with common dummy coloops as in the positive case, attains the maximum \(D-\max_A(|A|-\rho(A))\) with a rainbow forest in the rooted site graph. Unselected colors may be set to any admissible column, including when their parity prevents setting them to zero. The universal upper bound already prevents them from increasing the rank. This proves that the candidate graph rank controls the exact optimum, not merely a lower bound for one construction.

## 2. Clique reduction and the one-site saving

Form the axis graph with edge set \(A\). A nontrivial component on axes \(S\) contributes graphic rank \(\sum_{i\in S}m_i-1\) if it has no odd color and \(\sum_{i\in S}m_i\) if it has an odd color. In the latter case every site is connected to the root. Several such components sharing the root still contribute the sum of their ranks, since their real-site sets are disjoint. These claims follow by walking along the axis components: an even edge connects two full bundles and an odd edge connects both to the root.

Completing an axis component to a clique adds edges and raises the rank by at most one, and a raise occurs only if an odd color was added. Thus deficiency cannot decrease. Merging two completed nontrivial components of sizes \(s,t\) into a clique adds \(st\) colors and raises the rank by at most one. A maximum nonempty deficiency is therefore attained by one clique. Its rank is \(\sum_{i\in S}m_i-1\) exactly when at most one of the axes in \(S\) is odd. This proves the box.

For \(r\ge3\), if at least two axes are odd, the optimal total number of sites when counts are free is \(D\), not \(D+1\). The lower bound is row count. For the upper bound balance \(D\) sites as evenly as possible between the axes: for odd \(r=2k+1\) all counts are \(k\); for even \(r=2k\ge4\), \(k\) counts are \(k-1\) and \(k\) counts are \(k\). Every proper subset of \(s\ge2\) axes then has at least \(\binom s2+1\) sites, by the same elementary prefix inequalities as in the positive case. The full set has exactly \(D\) and is rooted, so the boxed maximum is zero. If there are at most one odd axis, the positive bound \(D+1\) remains. No sign pattern can save more than one site.

## 3. Six real sites, seven vertices including the root

On four axes take the signed bundles
\[
              (-7),\quad(-23),\quad(89,233),\quad(257,1201).
\]
Only color \(12\) is odd, with its single nonzero site reading at \(7\). The five other nonzero color columns are the incidences of
\[
             (7,89),\ (7,257),\ (23,89),\ (23,1201),\ (233,257).
\]
These claims follow by checking the signed Legendre symbols by modular powers; all unlisted cross-bundle symbols are positive, except the single directed readout for \(12\). Adding root edge \((*,7)\) makes a tree on seven vertices with all six colors present. This certifies a zero kernel with six actual primes, against seven in the positive example.

This is a deterministic arithmetic construction in the finite coefficient model, not a computation of the geometric Habiro repair square.
