# The archived circulant degree problem forces a full Walsh spectrum

**PROVED.** For a dyadic length \(m=2^a\ge4\), every equivariant type bijection in the [October Boolean-degree problem](circulant_boolean_degree_20261020/BOOLEAN_DEGREE_BOUNDARY.md) has the same output distribution, and the same Walsh sum for every linear mask of its output, not just for a single coordinate. This does not settle the minimum degree for larger \(m\). It gives exact integer constraints for a polynomial search beyond the archived one-coordinate divisibility bound.

Work on the quotient of the twisted input torsor by complementation, with \(2^{m-1}\) points. For a mask \(S\subseteq\{0,\dots,m-1\}\), let \(S_l\) be the parity mask obtained by folding its indices modulo \(l\). Then
\[
 W_S=\sum_x(-1)^{\sum_{i\in S} F_i(x)}
 =\begin{cases}
 2^{m-1},&S=\varnothing,\\
 m,&|S|\ \text{odd},\\
 (m/l)2^{l-1},& S_l\text{ is full for some }l=2,4,\dots,m,\\
 0,&\text{otherwise}.
 \end{cases}
\]
The full-fold length, if it exists, is unique: folding a full dyadic mask down by at least one binary level gives the empty mask. In particular, for a nonzero shift \(d\bmod m\), the two-coordinate Walsh sum is \(m\) for odd \(d\) and zero for even \(d\). Also \(W_S/m\) modulo two is the OR of the parity of the even-index part of \(S\) and the parity of its odd-index part.

## Proof by period subtraction

The twisted action on the complement quotient is free: an original orbit has length \(2m\), and complementation is its half-turn. Each quotient orbit therefore has length \(m\). A target word with primitive period \(l\) belongs to one target necklace and appears exactly \(m/l\) times in the source quotient, since its unique source necklace runs through that target orbit equally often. This proves that the labelled output law is intrinsic.

At length \(l\), the Walsh sum over all even-weight words is \(2^{l-1}\) if the folded mask is empty or full and is zero otherwise. For dyadic \(l\ge2\), the imprimitive even-weight words are exactly all length-\(l/2\) repetitions: each repeated word is even, without a parity requirement on its smaller block. Their Walsh contribution is \(2^{l/2}\) if \(S_{l/2}\) is empty and zero otherwise. At length one only zero is an admissible primitive word, contributing 1. Weight each primitive-length contribution by \(m/l\) and add over all lengths. The imprimitive subtraction at length \(l\) is precisely the empty-mask term at length \(l/2\); they telescope, leaving only the full-mask terms, the terminal empty-mask term, and the uncancelled length-one term for odd \(|S|\). This proves the formula without choosing the bijection.

## What survives an odd repetition factor

For arbitrary \(m=e q\) with \(e\) dyadic and \(q\) odd, the same labelled-fiber statement holds with \(m/l\) replaced by the ratio of dyadic parts: a target word of primitive period \(l=2^b d\), \(d\) odd, occurs \(e/2^b\) times on the complement quotient. In fact the odd part \(d\) of the orbit period is preserved. For each \(d\mid q\), \(\operatorname{Fix}(T^{2ed})\) in the full input torsor is the repetition of the length-\(ed\) twisted torsor. The output has period dividing \(ed\), and the restriction is a type bijection by injectivity and the [all-length necklace counts](circulant_necklace_bijection_20261020/CIRCULANT_NECKLACE_BIJECTION.md). Subtract the corresponding statements for proper odd divisors of \(d\). The quotient source orbit for odd part \(d\) then has length \(ed\); equivariance gives \(ed/l=e/2^b\).

**Boundary and next test.** The full spectrum fixes every linear output statistic and detects period collapse exactly, while discarding how individual input points are oriented within a necklace. The minimum-degree problem still needs the algebraic relations among the shifted scalar polynomials. One next test is to expand the integer Walsh sum modulo \(2m\) at the first admissible Boolean degree: the two parity blocks above specify its outcome for every mask, so an ANF search can compare coefficient polynomials in the mask variables before doing a truth-table orbit check.
