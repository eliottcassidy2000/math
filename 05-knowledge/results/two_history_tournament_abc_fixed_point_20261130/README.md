# Two deletion histories, a fixed-point decoder, and abc through a tournament edge

2026-11-30. **PROVED:** the two-boundary decoder, its loss-of-information tests, and the complementary-contact construction and obstruction. **CITED:** Grinberg–Stanley and Mason–Stothers. **CONDITIONAL ON THE INTEGER ABC INEQUALITY:** the two radical bounds explicitly marked below. This is not a proof of integer abc or of Chan–Pak.

## 1. Two histories and the seam

Fix two labelled vertices \(u,v\), with common deletion core \(S\). The histories are \(T-u,T-v\), glued along the *same labelled* \(S\). They determine every arc except \(uv\). This is a new use of the repository's [three-deletion defect](https://github.com/eliottcassidy2000/math/commit/f21b97755106073b5c39fe468f05494f22b59cb5): keep the entire pair of incoming and outgoing boundary responses, not just the counts. Compare the [spectral insertion response](../../../01-canon/theorems/THM-1920-the-spectral-insertion-response.md), [ABC difference families](../abc_difference_families_20261011c.md), [abc genealogy through the three-punctured line](../attractors_modular_triangle_world_abc_genealogy_20261028.md), [previous two-state transfer](../two_state_binary_torsion_lattice_20261130/README.md), and [frozen torus-knot flow](../frozen_flow_torus_knots_prime_codes_20261130/README.md). The hostile here is a same-spectrum flip; the low-order arithmetic near miss is a same-trace flip that cannot give an exact height step of two.

Let \(A\) be the adjacency matrix, \(X=\operatorname{diag}(x_i)\), and \(D_T(X)=\det(I-XA)\). Use \(U=(u,v)\), and write
\[
p=D_S(X_S),\qquad
G=(I-X_S A_{SS})^{-1}X_S A_{SU},\qquad B=A_{UU}+A_{US}G.
\]
The **fixed point** is \(G=X_S A_{SU}+X_S A_{SS}G\). The update adds one interior walk step. Over the formal power series ring this is a strict contraction for the total-degree filtration. In the squarefree algebra \(x_i^2=0\) the iteration from zero stabilizes in at most \(|S|\) rounds, since products with more than \(|S|\) interior visits vanish. For numerical variables all equal to \(t\ge0\), the same iteration converges when \(t\rho(A_{SS})<1\), by the geometric matrix series. The fixed state is unique in each stated regime. This is a fixed point of the boundary information, not a tournament that stays the same as its order increases.

Block elimination gives the exact gluing formula, before any squarefree quotient:
\[
D_T=p\big[(1-x_u B_{uu})(1-x_v B_{vv})-x_u x_v B_{uv}B_{vu}\big].
\]
The histories individually see the two diagonal renewals, since \(D_{S+i}=p(1-x_iB_{ii})\). Their new joint term is the product of reciprocal transfers; retaining only diagonal summaries loses it. The labelled histories do determine both transfers *through* \(S\), because they retain the contact rows and columns. Write those entries as \(b,c\) in directions \(u\to v,v\to u\), without the direct arc. For the two actual tournament completions, \(T_+\) has \(u\to v\) and \(T_-\) has \(v\to u\):
\[
D_+-D_-=p x_u x_v(b-c).
\]
This is the exact difference, not a linear approximation. Repeating the gluing at another pair of vertices is valid using the full updated adjacency or an unreduced boundary transfer that still contains the later ports.

### The Hamiltonian polynomial and a loss test

In the squarefree algebra put \(F_T(X)=\sum_{W\subseteq V} H(T[W])x_W\), with \(H(\varnothing)=1\). Then
\[
F_T(X)=\prod_i(1+x_i)\frac{D_T(-X)}{D_T(X)}.
\]
Indeed, \(-\log D_T=\sum_{k\ge1}\operatorname{tr}((XA)^k)/k\). After squarefree projection each simple directed cycle contributes once. The difference \(\log D_T(-X)-\log D_T(X)\) keeps twice each odd cycle and no even cycles. Exponentiating gives disjoint odd cycle packs; the prefactor supplies the singleton cells. The odd-cycle-collection specialization of [Grinberg and Stanley](https://arxiv.org/abs/2307.05569) identifies that coefficient with \(H\).

In this algebra the mixed response satisfies
\[
\log F_+-\log F_-=x_u x_v\big[(b-c)(-X_S)-(b-c)(X_S)\big].
\]
Powers with both endpoints in the same monomial square to zero, so for the full path-count difference one may multiply this log response by \(F_S\) and take the coefficient of \(x_V\). The mixed logarithm reads just the odd part of the difference of through-core transfers. This explains why a cycle of odd length containing the reversed arc can register while an even cycle cannot. Contributions from other disjoint odd cycles are supplied by \(F_S\).

* **Labelled decoder.** Given the two labelled histories, \(F_T\) determines the choice of seam unless \(u,v\) have identical contacts to every core vertex. If some contact differs, one orientation of the seam makes the corresponding triple cyclic and the other transitive, with coefficients 3 and 1. If all contacts agree, swapping \(u,v\) implements the reversal and does not change any induced count (subsets containing one endpoint have identical profiles to begin with).
* **Uniform-spectrum hostile.** Setting all determinant variables equal first loses this property and can even lose the *total* path count. On 6 vertices, let mask 15025 orient \(i\to j\) when the corresponding lexicographic pair \(i<j\) has bit 1, otherwise \(j\to i\). Reversing \(\{2,5\}\) keeps \(D(t)=1-7t^3-9t^4-7t^5-2t^6\), but changes \(H\) from 33 to 37. Induced counts must be decoded before discarding the labels; scalar spectral agreement is not a substitute for path equality.

## 2. The abc passage, with a controlled specialization

Set all \(x_i=t\), and put \(P_\pm(t)=D_\pm(t)\). Their exact difference is \(t^3(U-V)\), where
\[
U=A_{uS}\operatorname{adj}(I-t A_{SS}) A_{Sv},\qquad
V=A_{vS}\operatorname{adj}(I-t A_{SS}) A_{Su}.
\]
When \(P_+\ne P_-\), divide both by their common polynomial gcd \(G_0\), normalized to have constant 1. Gauss's lemma gives integer normalized polynomials \(A_0,B_0\), each with constant 1. Set \(A_0-B_0=t^m E,\ E(0)\ne0\), and \(d=\max(\deg A_0,\deg B_0)\). The valuation \(m\ge3\) is exactly the first length for which the two adjacency matrices have different traces of their powers, by the formal log identity and the unit constant. Removing \(G_0\) does not change it.

The coprime triple \(B_0+t^m E=A_0\) gives, by [Mason–Stothers](https://isa-afp.org/entries/Mason_Stothers.html),
\[
N(A_0 B_0)\ge d-N(E)\ge m,
\]
where \(N\) counts distinct complex roots. The first inequality subtracts the one root \(t=0\) and the \(N(E)\) other residual roots from the \(d+1\) required places. The second uses \(\deg E\le d-m\). Thus a late first disagreement forces many distinct non-common spectral roots in the two branches; it cannot be produced among just a few persistent eigenvalues with high multiplicities.

**Conditional arithmetic analogue.** Evaluate along \(t=1/b\) and homogenize:
\[
a_b=b^d A_0(1/b),\quad c_b=b^d B_0(1/b),\quad a_b-c_b=b^{d-m} E(1/b).
\]
Both \(a_b,c_b\) are monic integer polynomials in \(b\) of degree \(d\), coprime over \(\mathbb Q[b]\): at a nonzero common root use reciprocation; at zero at least one has nonzero constant since at least one original degree is \(d\). Hence \(\gcd(a_b,c_b)\) divides a fixed nonzero resultant. For large positive integers \(b\) the two heights are comparable to \(b^d\), and the absolute discrepancy is positive and \(O(b^{d-m})\). Apply the ordinary integer abc inequality, in the form \(z\ll_\epsilon \operatorname{rad}(xyz)^{1+\epsilon}\) for primitive positive triples \(x+y=z\), after removing their gcd and ordering the terms. Bounding the discrepancy radical by its size yields
\[
\operatorname{rad}(a_b c_b)\gg_{T,\epsilon} b^{\,d/(1+\epsilon)-(d-m)}
\quad\text{and thus}\quad
\operatorname{rad}(a_b c_b)\gg_{T,\eta} b^{\,m-\eta}\quad (\eta>0).
\]
This is about common-factor-normalized reciprocal **determinants**, not Hamiltonian counts. The specialization near the fixed origin is essential: an ordinary integer evaluation of \(t\) does not turn order of contact at zero into a small archimedean gap.

## 3. A physical delay line from Thue–Morse, and its exact +2 obstruction

Take a transitive core \(0\to1\to\cdots\) (all earlier-to-later arcs), of size \(N\ge1\). Give each core site a sign \(s_i\in\{\pm1\}\): plus means \(u\to i\to v\), minus means \(v\to i\to u\). The histories use complementary contact sets. Set
\[
L(z)=\tfrac12\sum_{i=0}^{N-1}s_i(z^i+z^{N-1-i}).
\]
Then
\[
D_+(t)-D_-(t)=t^3 L(1+t),\qquad H_+-H_-=-L(2)-L(0).
\]
For the first identity \(p=1\). The one-site contributions to \((b-c)/t\) are \(s_i\). Paths with first site \(i\) and last \(j>i\) have signed endpoint coefficient \((s_i+s_j)/2\) and internal transfer \(t(1+t)^{j-i-1}\). Sum the geometric series to obtain \(L(1+t)\). For the second identity all odd cycles in either completion use at least one port. A pack with two such cycles contains one through each port, and is the same in both completions. A changed pack therefore consists of exactly one cycle through the reversed edge, weighted 2, with no other cycle. The determinant difference records these cycles, of *both* parities, with their oriented difference in sign. In detail, in its cycle-packing expansion any changed cycle uses both ports, so only that cycle occurs, with negative sign. Thus its odd part evaluated by \(D_{\rm diff}(-1)-D_{\rm diff}(1)\) gives the displayed height difference.

For even integers \(k\ge2\), let \(N=2^k\) and \(s_i=(-1)^{\operatorname{popcount}(i)}\). The word is palindromic since \(k\) is even. Hence
\[
L(z)=\prod_{j=0}^{k-1}(1-z^{2^j}),\qquad
m=k+3,\qquad
|H_+-H_-|=1+M_k,\quad
M_k=\prod_{j=0}^{k-1}(2^{2^j}-1).
\]
Both completions are strongly connected: the extreme sites both have plus signs; an interior minus gives \(v\to i\to u\); each core vertex is reachable from \(u\) via the first site, and reaches \(v\) via the last. In particular these are genuine strong tournaments with a one-arc flip invisible to every shorter closed-walk census. The Thue–Morse vanishing at \(z=1\) is the spectral delay; substitution \(z=2\) gives a product of Fermat numbers \(\prod_{i=0}^{k-2}(2^{2^i}+1)^{k-1-i}\). No primality assumption is needed. The gap is \(4\bmod 8\).

There is a stronger **unconditional** no-go for this specific construction class. Write \(c_i=(s_i+s_{N-1-i})/2\), the reciprocal coefficient list of \(L\). If the list vanishes, the count gap vanishes. Otherwise let \(a\) be its first nonzero index, so its last index is \(N-1-a\); the two exterior signs coincide. Write \(L=z^a Q\). If \(\deg Q>0\), its top and bottom signs agree and \(|Q(2)|\ge3\): after changing the common sign to plus, bound all middle coefficients below by \(-1\). If \(a=0\) the extra \(L(0)\) has that same sign. If \(a>0\) there is a factor \(2^a\). Therefore an exact absolute gap of **2** occurs only when \(Q\) is constant and either \(N=1\), or \(N=3\) with \(a=1\) and the outer signs opposite. Those are precisely the triangle flip and the central-only three-contact form. No larger complementary-contact transitive core makes a +2 flip, however cleverly its short traces are balanced. This does not rule out noncomplementary or nontransitive cores. The appropriate next route is to retain the reciprocal response decoder but introduce a second interior channel, rather than extending the Thue–Morse delay alone.

**Second conditional abc consequence, now for the actual gap.** Every factor \(2^{2^j}-1\) divides the last, so \(\operatorname{rad}(M_k)\le 2^{2^{k-1}}-1\ll M_k^{1/2}\) uniformly: the product of all corrections \(1-2^{-2^j}\) converges to a positive constant. Apply abc to the primitive triple \(1+M_k=|H_+-H_-|\). For every \(\eta>0\),
\[
\operatorname{rad}(|H_+-H_-|)\gg_\eta |H_+-H_-|^{1/2-\eta}.
\]
The same coefficients give three different readings: high order of vanishing at \(z=1\), nested prime support at \(z=2\) of \(M_k\), and a different radical constraint after the \(+1\) required by the odd-cycle projection. This is the precise sense in which a frozen local rule exposes different information as a spectral polynomial, a path count, and an abc triple.

## Replay

Run `python3 replay.py` and `python3 -O replay.py`. Both compare the determinant seam formula on all labelled tournaments through order five, check both complete induced-count profiles of the cospectral order-six witness, check every complementary sign word through seven core sites, and verify the Thue–Morse signatures for \(k=2,4,6\). The general results use the derivations above, not finite extrapolation.
