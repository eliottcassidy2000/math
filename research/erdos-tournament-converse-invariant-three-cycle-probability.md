# An exact rare symmetry inside the dominant converse witnesses

[Hardy's conditioned uniqueness proof](https://github.com/eliottcassidy2000/math/blob/7248cb129eed49d071832b55a40a7a467612a409/research/hardy-tournament-switching-typical-converse-uniqueness.md) shows that ordinary stabilizers are rare given a dominant converse involution. One explicit exceptional family has an exact probability. Condition on a specified converse involution \(\tau\) with \(f\in\{1,2\}\) fixed vertices and \(m=(n-f)/2\) transposed pairs. For a fixed \(\tau\)-invariant triple consisting of one fixed vertex and one transposed pair, either specified three-cycle on it is an ordinary switching automorphism with probability
\[
 2^{-(n-3)} .
\]
Thus the probability of at least one stabilizing cycle of this particular shape is asymptotic to \(fm\,2^{-(n-3)}\). This is a lower bound on the probability of any failure of uniqueness, not an asymptotic for the whole failure set.

## Conditioned signs

Write the antisymmetric signs as \(S_{ij}\). The converse multiplier \(e_i\), determined up to common sign, satisfies \(S_{\tau i,\tau j}=-e_i e_j S_{ij}\). An edge within a transposed pair forces equal multipliers on its two vertices; if there are two fixed vertices their multipliers are opposite. Switching signs on the individual pairs therefore puts all pair multipliers at \(+1\), with fixed multipliers \(+1\) (and \(-1\) for the second fixed vertex). In this gauge, every feasible switching class has the same number of representatives: a switching that preserves the multiplier must have equal switching signs on each pair, and the condition at a fixed vertex rules out a common multiplier negation. Thus the uniform conditioned class can be read from one independent fair sign per orbit on unordered edges in this gauge, retaining its linear sign relation on paired edges.

Let \(T\) be the chosen invariant triple, \(r\) its fixed vertex, and \(\pi\) the three-cycle. On \(T\) there is a unique switching of signs \(w_x\) up to common sign that makes the tournament a directed cycle on those vertices. The two directed cycles represent the two switching classes on a triangle, and \(\tau\) acts as pure converse on either directed cycle. Comparing the transformed multiplier with this pure converse shows
\[
 w_{\tau x}=e_r e_x w_x\quad(x\in T).
\]
For \(\pi\) to be ordinary on the whole switching class, each outside column \((S_{xy})_{x\in T}\) must be a common sign times \(w\). Indeed the switching multiplier for \(\pi\) is constant on its fixed vertices by looking at fixed edges; normalize it to \(+1\) there. On \(T\) it is then uniquely \(w_xw_{\pi x}\): the internal equations determine it up to sign, and iterating the odd-order permutation on edges to an outside fixed vertex forces the product of the three signs to be \(+1\). This proves necessity and sufficiency of the column condition. When \(n=3\) it is vacuous and the result is immediate.

An outside \(\tau\)-pair has three independent signs on its first column, hence chance \(1/4\); the paired column is then automatic by the displayed relation. An extra fixed vertex has multiplier \(-e_r\), making its column have two independent signs and chance \(1/2\). Different outside orbits use disjoint sign bits. Multiplying the \((n-f-2)/2\) pair contributions and \(f-1\) singleton contributions gives \(2^{-(n-3)}\).

## Combining triples

If two distinct supports overlap in two vertices, multiplying suitable orientations of their three-cycles produces a double transposition. If they overlap in one, conjugate one cycle by the other to produce two supports overlapping in two. For \(n\ge6\) the resulting double transposition fixes some vertex, so it cannot stabilize a switching class: its restriction to a triple consisting of a swapped pair and a fixed vertex negates that triple's alternating sign. Overlapping distinct supports therefore cannot both stabilize. If the two supports are disjoint, the column conditions to the complement of their six vertices use disjoint bit sets for the two triples, since both supports are \(\tau\)-invariant. Ignoring the edges between the triples bounds the joint probability by \(2^{-2(n-6)}\). Inclusion–exclusion to second order therefore gives the asserted asymptotic across the \(fm\) choices.

A direct replay, including both choices where a singleton consistency equation leaves a free sign, verified the probability on every feasible oriented board of the canonical gauge for \(n=3,\ldots,8\). The result is within the switching-class convention, not bare tournament automorphism or an Erdős conjecture proof.

## Sharp conditional leading term for all failures

The lower bound above is in fact the whole conditional leading term. For fixed \(\tau\) with \(f=1\) or \(2\),
\[
 \Pr(\text{nontrivial ordinary stabilizer}\mid \tau)
 \sim fm\,2^{-(n-3)}.
\]
Conditional on failure, with probability \(1-o(1)\) the entire ordinary stabilizer is the cyclic group of order three on one of the invariant triples. This assertion is conditional on the specified dominant reversing involution, not a statement about the distribution of unusual reversing types.

Here is the sharper small-support bound. A nontrivial finite stabilizer contains an element \(\pi\) of prime order \(q\). For \(q=2\) it must be fixed-point-free: a swapped pair and a fixed vertex would otherwise negate a triangle's alternating sign. If \(q\) is odd and \(\pi\) moves \(s\) vertices in \(k=s/q\) cycles, put \(U=\operatorname{supp}(\pi)\cup\tau\operatorname{supp}(\pi)\), so \(|U|\le2s\). Outside \(U\) there are at least \((n-2s-2)/2\) transposed \(\tau\)-pairs. Choose one representative per such pair. All relative signs from the moving vertices of \(\pi\) into those chosen columns are independent under the conditioned gauge: \(\tau\) moves the entire first column into its unchosen partner. For a fixed candidate switching multiplier of \(\pi\), each column requires \(s-k\) independent equalities between the signs along its cycles. A multiplier has at most \(2^s\) possibilities, since the signs at fixed vertices are equal. Thus the probability for a fixed \(\pi\) is at most
\[
 2^s\,2^{-(s-k)(n-2s-2)/2}.
\]
For \(5\le s\le n/20\), \(s-k\ge2s/3\), so the exponent is at least \(0.29sn\) for large \(n\). Summing over at most \(n^s\) permutations of each support size gives \(o(n2^{-n})\). For \(s>n/20\) the original uniform bound from [Hardy](https://github.com/eliottcassidy2000/math/blob/7248cb129eed49d071832b55a40a7a467612a409/research/hardy-tournament-switching-typical-converse-uniqueness.md), \(2^s\,2^{-sn/16}\), gives a quadratic exponent loss; this also handles the fixed-point-free involutions.

The remaining case \(s=3\) has two supports \(S\) and \(\tau S\), because \(\tau\pi\tau\) is also an ordinary automorphism. If the supports overlap but differ, the earlier double-transposition veto applies. If they are disjoint, use one independent column from each \(\tau\)-pair outside the six vertices and impose both three-cycle conditions. These use disjoint sets of three signs, giving rank four per chosen column. Union-bounding the at most \(2^6\) dual multipliers and \(O(n^3)\) cycle choices gives \(O(n^3 2^{-2n})\), with constant absorbing the lost six vertices and two fixed points. Only the invariant triples remain at leading order.

Except on an \(o(n2^{-n})\) event, there is at most one eligible order-three subgroup by the intersection estimates above, and no prime-order stabilizer of another kind. A higher-order element in the remaining stabilizer would have order a power of three. If its order were at least nine, its prime-order power would contain at least three disjoint 3-cycles from a longest cycle, and would therefore fall in the excluded larger-support case. Thus all nontrivial elements of the remaining stabilizer belong to the one order-three subgroup. This identifies the group, not just one witness to failure.
