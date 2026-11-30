# Complementary spectra on the Paley67 tower and a 32-element lift to order 63

2026-11-30. Companion to the [nested 61/63/65/67 blue frames](../polygon67_nested_blue_61_63_20261130/README.md). **PROVED:** the complementary spectral transform, regularity bounds, and the order-prime orbit criterion under their stated hypotheses. **FINITE-EXACT:** literal blue-frame witnesses and two distinct DRT63 constructions. No ordinary Hamiltonian-path count of a 61–67-vertex tournament is inferred from these spectra.

## 1. The deleted polynomial is an exact spectral coordinate

Let \(A\) be the adjacency of a doubly regular tournament of order \(N=4h-1\), with outdegree \(d=(N-1)/2\). Put \(Q(t)=t^2+t+h\). In addition to \(A+A^\top=J-I\), double regularity gives \(A^2+A+hI=hJ\). The ambient characteristic polynomial is \((t-d)Q^d\), as follows on constants and their orthogonal complement. For a deleted set \(X\) of size \(a\), let \(p(t)=\det(tI-A_X)\). Then the retained polynomial is
\[
 Q(t)^{d-a}\big[(t-d+h)(-1)^a p(-t-1)-h p(t)\big].
\]
When \(a>d\) the expression is interpreted with exact cancellation, not as a negative multiplicity.

Indeed the ambient resolvent is \(((t+1)I+A)/Q+hJ/((t-d)Q)\). Apply the complementary-principal-minor identity to its \(X\) block. For \(M=(t+1)I+A_X\), one has \(\det M=(-1)^a p(-t-1)\) and \(\det(M-J)=\det(tI-A_X^\top)=p(t)\). The determinant of \(M+cJ\) is affine in \(c\), so the difference of these two determinants is its rank-one coefficient. Multiplication by the ambient polynomial gives the formula. At fixed \(a\) the map is injective: the leading degree of \((t-d+h)(-1)^a\Delta p(-t-1)\) is strictly higher than that of \(h\Delta p(t)\) if \(\Delta p\ne0\). Its two-deletion case is consistent with [Boussaïri et al. on spectral monomorphy](https://arxiv.org/abs/2112.05460).

With \(Q=t^2+t+17\), the small factors multiplying \(Q^{33-a}\) for the nested frames are:

| Retained order | Small factor |
|---:|---|
| 67 | \(t-33\) |
| 65 | \(t^3-31t^2-31t-16\) |
| 63 | \(t^5-29t^4-58t^3-90t^2-60t-15\) |
| 61 | \(t^7-27t^6-81t^5-212t^4-285t^3-216t^2-88t-15\) |

There are **exactly three** spectra on all \(\binom{67}{4}=766480\) retained sets of order 63. The four omitted vertices have spectra \(t^4,\ t^4-t,\ t^4-2t-1\), corresponding to the transitive four, triangle with a source or sink, and strong four. Counts are 265320, 200464, and 300696. In fact the out-neighborhood of each vertex is a 33-vertex regular tournament of degree 16. A transitive four has a unique source, giving \(67\cdot33\binom{16}{2}\); the triangle extensions give \(2\cdot67[\binom{33}{3}-33\binom{16}{2}]\) by counting both source and sink. The strong case is the remainder.

### A collision even after retaining scores

The complementary transform also reads the whole one-deletion spectral deck of the retained tournament: its card at \(v\) comes from the **five** omitted sites \(X\cup\{v\}\). This separates a pair that neither full spectrum nor sorted scores can distinguish.

Keep the return \(12\to13\to\cdots\to66\to0\) and the common blue cut \(39\to40\) under reflection \(x\mapsto12-x\bmod67\). Use these pockets:

| Omitted set | Directed pocket |
|---|---|
| \(\{1,4,8,11\}\) | \(0,10,5,9,6,3,7,2,12\) |
| \(\{2,3,9,10\}\) | \(0,1,7,8,6,4,5,11,12\) |

Both omitted sets are strong fours. Both retained score histograms on degrees 29 through 33 are \((4,15,25,15,4)\). But the five-site polynomial \(t^5-4t^2-3t-2\) occurs **8** and **16** times respectively among the complementary cards. Injectivity of the transform at \(a=5\) gives distinct deleted spectral decks and hence nonisomorphism, even up to converse. Each frame is a literal Hamiltonian path after the cut. This extends the earlier [small Chan–Pak spectral collision](../affine_moore_spectral_limits_chanpak67_20261130/README.md) by identifying a next statistic that recovers information; it does not assert distinct ordinary path counts for this larger pair.

## 2. What regularity cannot survive the cut

The ambient signed skew adjacency \(S\) satisfies \(SS^\top=NI-J\). Split the squared norm of \(S\mathbf1_X\), equal to \(a(N-a)\), into deleted and retained contributions. On \(X\) its coordinates are \(2d_X^+(v)-(a-1)\). Counting transitive triples by the sum of \(\binom{d_X^+(v)}2\) gives squared norm \(a(a^2-1)/3-8c_3(X)\). On the retained sites these coordinates are minus twice their score deviations. Thus, for \(k=N-a\),
\[
 \sum_{v\notin X}\left(d_{T-X}^+(v)-\frac{k-1}2\right)^2
 =\frac a4\left[k-\frac{a^2-1}{3}\right]+2c_3(X).
\]
In particular a proper regular induced subtournament of Paley67 has order at most 53: the possible larger regular orders are odd, and for \(a\le12\) the bound is strictly positive. For an induced doubly regular subtournament, the block of \(S\) crossing to the deleted set must satisfy \(BB^\top=aI_k\), by subtracting the two skew Gram identities. Thus \(k\le a\) if \(a>0\), and the \(3\bmod4\) orders give \(k\le31\). The large reflected frames do not carry ambient double regularity with them.

## 3. The order-63 symmetry that does work: \(1+31+31\)

The [cyclic obstruction](../polygon67_nested_blue_61_63_20261130/README.md) excludes a 63-cycle automorphism at order 63 in a doubly regular tournament. There are nevertheless distinct doubly regular constructions at order 63 with an **order-31** action.

Here is an exact criterion for an order-\(p\) automorphism at order \(2p+1\), with \(p\ge5\) prime. Its orbits have sizes \(1,p,p\). One orbit and \(p+1\) fixed vertices would be impossible: a fixed vertex beating the entire orbit has used all its \(p\) outgoing arcs and must lose to every other fixed vertex, so at most one such vertex exists; by reversal at most one fixed vertex can lose to the entire orbit. Hence let the fixed vertex beat all of orbit \(A\) and lose to all of \(B\). The two diagonal signed circulants \(S_A,S_B\) and the signed cross block \(C\) obey
\[
 S_A C + C S_B=0,\qquad
 S_A S_A^\top+CC^\top=(2p+1)I-2J.
\]
Here \(C\) has row and column sum 1 by ambient regularity. It is invertible: a nonconstant degree-\(<p\) polynomial with coefficients \(\pm1\) cannot vanish at a nontrivial \(p\)th root unless it is a constant multiple of the cyclotomic polynomial. Its principal eigenvalue is 1 as well. As the circulants commute, \(S_B=-S_A\). In outgoing-step notation, write \(D\) for the positive steps in \(S_A\) and \(E\) for the negative steps in \(C\). Both have size \((p-1)/2\); \(D\) chooses one of every pair of opposing nonzero steps. The diagonal identity is equivalently that the difference multiplicities in \(D,E\) sum to \((p-3)/2\) on every nonzero shift. Conversely, the displayed identities and the row sums give the full skew Gram identity by block multiplication. Compare [Pantangi on doubly regular difference-family constructions](https://arxiv.org/abs/1905.08568).

At \(p=31\), use the square steps for \(D\). For \(E\), either use the square steps or use the nonzero field elements of trace zero in \(\mathbb F_{32}\), read in multiplicative exponents. For each nonzero shift the two distinct trace hyperplanes intersect in dimension three and share exactly seven nonzero elements. The square-step set has the same difference multiplicities, seven per shift. Both are exact constructions, not a claim that a 63-rotation has been restored. The replay verifies nonisomorphism by the out-neighborhood invariant: in the trace version 31 vertices each have exactly five pairs of out-neighbors with three common out-neighbors inside that out-neighborhood, whereas no such pair occurs in the square-step version.

## Replay

Run python3 replay.py (standard library only). It checks the complementary small factors against 280 literal large determinants modulo 1009, checks counts by four-subsets containing zero (translation multiplies by \(67/4\)), checks both same-score blue frames and the distinguishing fifth-deletion card, and constructs both 63-site DRTs. The symbolic identity, not modular interpolation alone, proves the exact factorization.
