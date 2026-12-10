# Erdős #41: finite-state radix descriptions and critical digit products are obstructed

For a strict \(B_3\) set all unordered three-term sums, including repeats, are unique. [Erdős #41](https://conjectures.io/problems/erdos41-erdos-41) asks if its counting function has \(\liminf A(N)/N^{1/3}=0\). The [singular-profile obstruction](erdos41_signed_triple_sums_and_singular_scale_profiles_20261210.md) rules out repeated absolutely continuous critical profiles. Here two direct radix obstructions rule out critical finite-state descriptions and a class of genuinely singular digit-product profiles. They do not settle #41.

## 1. Recognizing a strict set takes exponentially many live states at positive density

Pad integers in \([0,b^n)\) to \(n\) base-\(b\) digits. Suppose a layered digit automaton accepts exactly a strict \(B_2\) subset \(A_n\) of those words (hence this also applies to strict \(B_3\)). At a live state \(s\) in a given layer let \(P(s)\) be the number of distinct prefixes reaching it, and \(S(s)\) the number of distinct accepted suffixes continuing from it. If both counts were at least two, two prefixes \(u,u'\) and two suffixes \(v,v'\) would give the four accepted integers \(uv,u'v',uv',u'v\). They are distinct and satisfy
\[
                         uv+u'v'=uv'+u'v
\]
as integer values: concatenation of a length-fixed suffix is the linear map \(b^{\text{suffix length}}u+v\). Thus every live state has \(P=1\) or \(S=1\). This does not use a no-carry hypothesis.

For every accepted word choose one accepting path. Along it \(P\) is nondecreasing. If it never exceeds one, charge the word to its last state, which has just one possible prefix. Otherwise charge it to the first edge whose source has \(P=1\) and whose target has \(P\ge2\), hence \(S=1\). This edge identifies the entire word: unique prefix, edge digit, unique accepted suffix. Consequently
\[
                  |A_n|\le \#\text{final states}+\#\text{live edges}.
\]
In a deterministic program of maximum live width \(W\) this is at most \((bn+1)W\). The same proof for a nondeterministic program of width \(W\), after removing duplicate edges, gives \(W+bnW^2\). In particular a deterministic recognizer of a positive critical \(B_3\) prefix needs \(W\gg b^{n/3}/n\). For a single base-\(b\) automatic set one can first ignore leading zeroes and use the same fixed automaton for every padded length. It follows that every automatic strict \(B_2\), and hence every automatic strict \(B_3\), has \(A(N)=O(\log N)\). The order of this width conclusion is already attained by powers of a base larger than 3 (one nonzero digit and no digit sum can carry in a triple).

## 2. A strict subset cannot hide at critical density in a regular container

The automaton might describe a **container**, not recognize the strict set. Let a fixed padded radix automaton accept a set \(L\) with \(L([0,b^n))=O(\lambda^n)\) for \(\lambda\ge1\). Then for *every* strict \(B_3\) set \(A\),
\[
                         |A\cap L\cap[0,b^n)|=O_L(\lambda^{2n/3}).
                         \tag{2}
\]
In particular for a critical regular container \(L([0,N))=O(N^{1/3})\), the intersection is \(O_L(N^{2/9})\), even if \(A\) itself has no finite-state description.

Cut a padded word near its middle. At each useful state, accepted words through it are a rectangle of prefix and suffix sets. Each prefix has a common fixed finishing word from that state, and each suffix has a common fixed approaching word. These injections into the padded language at lengths shifted by state-dependent constants give bounds \(P=O_L(\lambda^{\lfloor n/2\rfloor})\) and \(S=O_L(\lambda^{\lceil n/2\rceil})\) on the numbers of available prefixes and suffixes in every rectangle.

Now retain only edges corresponding to \(A\) in that prefix–suffix bipartite graph. An alternating \(2r\)-cycle with \(r=2\) or \(3\) would give two different equal \(r\)-term sums, since both alternate edge sets use each prefix and each suffix once. A two-term collision can also be padded to a three-term collision. Thus the retained graph has neither a four-cycle nor a six-cycle. Two opposite-side vertices have at most one simple path of length three, as two such paths form one of these cycles. For an elementary edge bound prune left degree below \(e/(4P)\) and right degree below \(e/(4S)\) in a graph with \(e\) edges. At least \(e/2\) edges survive. If \(e\ge8\max(P,S)\), the two remaining excess degree bounds supply at least \(e^3/(128PS)\) simple length-three paths (count by their central edge and orient from the same part). There are at most \(PS\) such paths, proving \(e=O((PS)^{2/3}+P+S)\). Sum this over the finitely many cut states to obtain (2). The general Sidon-to-short-cycle idea is classical; the retained split here is the radix prefix/suffix cut in an arbitrary container, not a Cayley graph.

## 3. The signed measure budget also rules out critical homogeneous digit products

For a weak counting-profile limit \(\mu\), use Weil's domination
\[
                              \mu*\mu*\tilde\mu\le2\,dx .
\]
If \(\mu\) gives positive mass to a closed support \(E\) such that \(E+E-E\) has Lebesgue measure zero, the convolution of its positive restriction to \(E\) contradicts this bound. We now identify a family of such \(E\) even with similarity dimension \(1/3\), where an unrefined dimension sum would give only \(\dim(E+E-E)\le1\).

Take a bounded radix product
\[
 E=\left\{\sum_{j\ge1}r_{j-1}d_j:d_j\in D_j\right\},
 \quad r_0=1,\quad r_j\downarrow0,\qquad |D_j|=m_j.
\]
Assume each prefix has a tail uniformly bounded in an interval of length \(C r_n\) at depth \(n\), as for any bounded homogeneous digit construction. At depth \(j\), the first two plus digits enter only through their unordered sum, so there are at most
\[
                          m_j\binom{m_j+1}{2}
\]
distinct signed offsets. Consequently \(E+E-E\) has a cover at scale \(3Cr_n\) with at most \(\prod_{j\le n}m_j\binom{m_j+1}{2}\) intervals. The total length tends to zero along any subsequence for which
\[
                  r_n\Big(\prod_{j\le n}m_j\Big)^3
                         \prod_{j\le n}\frac{m_j+1}{2m_j}\longrightarrow0 .
\]
Every branching level \(m_j\ge2\) loses at least a factor \(3/4\) in this product. This rules out all fixed \(m\)-branch homogeneous Cantor supports with common ratio at most \(m^{-3}\), including the equality case, and nonstationary digit products with bounded cubic capacity and infinitely many branching levels. Overlaps, irrational translations, and carries can only reduce the covering count; no separation between translates was assumed. The proof does not cover arbitrary state-dependent digit trees or all singular measures.

The [exact replay](../../04-computation/experiments/erdos41_radix_width_and_digit_products_20261210/replay.js) checks 65,805 small padded digit boards, including 2,020 strict \(B_2\) and 812 strict \(B_3\) boards. The [size-coupled Collatz persistence archive](https://github.com/eliottcassidy2000/math/commit/6261abcfc058ae29dde5ef6f8615fbd2f0bb33a0) suggested retaining the finite-state address; [dyadic root-fiber shells](https://github.com/eliottcassidy2000/math/commit/7f22521f4d670068b1ade825b7762350fc06fce9) suggested a levelwise cover; and [the bivariate packing defect](https://github.com/eliottcassidy2000/math/commit/2515fa06919caec2e7bf1d2bdc38fc532af15568) suggested charging a collision before summing across scale.
