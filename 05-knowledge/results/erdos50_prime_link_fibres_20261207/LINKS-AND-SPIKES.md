# One pentagonal link, four 17-links, and a genuinely collective spike

The [shell law](SHELL-LAW.md) uses the original totient weights. This note makes the geometric comparison exact and gives an untilted spike witnessed by a whole prime fibre, at scales where **every individual atom in the exhibiting fibre** is negligible. It does not say the same for all other atoms, or at arbitrary rational targets.

## 1. Exactly what the Pythagorean modular projection forgets

Use the determinant model of the prime-level modular triangulation. Its vertices are classes \([u]\) of nonzero vectors of \(\mathbf F_q^2\) modulo sign; edges satisfy \(\det(u,v)=\pm1\), with faces \([u],[v],[u+v]\) when \(\det(u,v)=1\), allowing representatives to change sign. For a fixed \(u\), choose \(v\) with determinant 1. The link consists of \([v+j u]\), \(j\in\mathbf F_q\), in cyclic order; the two incident faces along a given edge are represented by the third vertices \(u+v,u-v\). This follows directly from the determinant test between two neighbors. Projection of vertices to \(\mathbf P^1(\mathbf F_q)\) gives a graph covering of \(K_{q+1}\): each vertex has one neighbor lifting each other line.

At the same projected line, replace \(u\) by \(a u\). Its determinant-one neighbors can be represented by \(a^{-1}v+j a u\). Their projected affine coordinates are \(j a^2\). Consequently for \(q\equiv1\bmod4\) the distinct projected *unoriented* link cycles are indexed by square steps modulo sign, with count \((q-1)/4\). They have distinct, pairwise disjoint edge sets (the difference of coordinates determines the step up to sign). Their union is the Paley graph on the other \(q\) projective points. Thus the graph projection is still locally bijective on its neighbors at \(q=17\), but the face information has genuinely split.

Here is the face rule in coordinates. For three projective points represented by \(u,v,w\), a face lifts exactly when \(\chi(\det(u,v)\det(v,w)\det(w,u))=1\), where \(\chi\) is the quadratic character at \(q\equiv1\bmod4\). The change of representatives scales the product by a square. In the scalar group \(\mathbf F_q^\times/\{\pm1\}\) the three edge constraints prescribe the three pairwise products of lift scalars. Solving two and substituting into the third gives one square equation, hence exactly two solutions when the character is \(+1\). The link union implies that each projected edge belongs to \((q-1)/2\) projected faces. At \(\,q=17\) this is eight, with 408 projected faces; one must not treat the quotient as a surface with one vertex link.

At \(q=5\) there is one projected link cycle, and the ten quotient faces have Petersen dual. An explicit check: label \((1,j)\) by \(j=0,\ldots,4\) and infinity by 5. The ten faces in order are
\[
013,\ 015,\ 023,\ 024,\ 045,\ 124,\ 125,\ 134,\ 235,\ 345 .
\]
Index them from 0 to 9. The dual outer rim has indices \(0,1,4,3,2\) in that order. Their spoke partners are \(7,6,9,5,8\); on these five indices the inner rim takes steps of two. This recovers the [repo's Petersen reduction](../petersen_frieze_345_20261206/README.md) with the lift scalar recorded rather than silently dropped.

For a Fermat prime \(q=2^{2^n}+1\), \(n\ge1\), the repo's [valuation-two Collatz branch](../s58_fermat_pepin_collatz_20261026/README.md) is \(x\mapsto(3x+1)/4\), with \(b=x-1\) multiplied by \(m=3/4\). This multiplier generates \(\mathbf F_q^\times\): \((3/q)=-1\) by reciprocity and multiplying by a square does not change it, while the group order is a power of two. Under the link-step readout \(b\mapsto\{\pm b^2\}\), the branch therefore acts by the single cyclic permutation of length \((q-1)/4\) multiplying steps by \(m^2\). At 5 the quotient clock stops; at 17 it cycles the four steps represented by \(1,8,4,2\). This is an algebraic action on finite labels. It does not imply that actual integer Collatz iterates stay in the prescribed valuation, or that a totient subset follows the Collatz map.

## 2. Actual power from many light landings

Take \(P_{n+1}=P_n^\ell\) with fixed \(\ell>2\), and choose primes \(p_n\in[5P_n/4,7P_n/4]\), starting \(P_1\) large. Let \(t=t_0+\sum_n a_{p_n}\), where \(t_0\) is any finite prime label using only primes smaller than \(P_1\). These centers form an uncountable compact family, can be placed inside any open interval of positive log targets by choosing \(t_0,P_1\), and are genuinely infinite addresses. Indeed a finite rational anchor \(e^{-t}\) would contradict the determinant bound for the approximating finite prefixes with products \(\asymp P_n^{\ell/(\ell-1)}\) and error \(\asymp P_n^{-\ell}\); constants here may be subpower powers of \(P_n\), which do not affect the contradiction. The construction uses the scale geometry of the [earlier exceptional-set proof](../erdos50_weighted_tangents_20261207/README.md); the point below is to isolate the many-light-landings mechanism, not claim priority for the blowup of this class.

At level \(n\) fix all earlier selected primes, with mark \(x_0\) and weight denominator \(R=\prod_{\rm earlier}(p-1)\), including the finite anchor. Put \(P=P_n\), \(h=1/[P(\log P)^A]\) for fixed \(A>0\), and \(y=h^{-1}(\log(1/h))^2\). Consider the disjoint head atoms obtained by allowing **one** replacement prime \(p\in(P,2P]\) and no other primes anywhere through \(y\) except the fixed earlier marks. The center is at the prescribed \(t\): \(t-x_0=a_{p_n}+O(P^{-\ell})\). The prime interval making \(x_0+a_p\in t+hI\) for any fixed nondegenerate bounded interval \(I\) has length \((1+o(1))|I| h p_n^2\), stays inside the shell, and lies at \((1+o(1))p_n\). The error \(O(P^{-\ell})\) is \(o(h)\). Exact individual probabilities are
\[
 \frac{\prod_{p'\le y}(1-1/p')}{R(p-1)}.
\]
By prime asymptotics on intervals of logarithmic relative length and Mertens, the entire displayed fibre has mass
\[
 (1+o(1))\,\frac{e^{-\gamma}|I|\,h\,p_n}{R(\log P)^2}.
\]
In a fixed unit class mod \(q\) multiply by \(1/\varphi(q)\), by the same fixed-modulus estimate as in the shell law. Consequently at 17 all four cycle classes contribute a quarter of this spike, while at 5 the projection sees one class. Distinct classes here count disjoint prime choices with their original probabilities, not several names for the same address.

Since \(R=P^{1/(\ell-1)+o(1)}\), the fibre's mass divided by \(h\) tends to infinity. Yet **each of its atoms** divided by \(h\) is \(O((\log P)^{A-1}/R)=o(1)\). This is a genuine collective obstruction, not a large one-point weight. It persists for the full law: obtain the lower bound for a strict interior subinterval of either \([-1,0]\) or \([0,1]\) and require the independent tail beyond \(y\) to be smaller than the safety margin, which has probability \(1-o(1)\) by the mean bound. Thus there are actual two-sided spikes along these scales using only the original weights.

## 3. Why the same fibre cannot supply a spike at a rational non-anchor

For \(e^{-t}=A/B\) not a finite Euler product, a parent within \(O(1/P)\) of \(t\) has \(R\gg_{B,t}P\) by the determinant bound. So the same resolved fibre now has normalized mass at most \(O(1/(\log P)^2)\), rather than the divergent \(p_n/(R(\log P)^2)\) above. The missing question is whether many different rational-parent fibres can add up to the flat capacity in [equation (4) of the shell law](SHELL-LAW.md#proof-and-the-prefix-ledger). Equal mass across the four outer phase labels does not settle that question. Conversely a numerical deficit in one of those labels at an unresolved scale is not a deficit for the unmarked total.

The comparison therefore distinguishes three readings: an isolated link label, the whole contribution of a single earlier prefix, and overlap/placement across many prefixes. At the explicit irrational centers a single prefix already has enough collective mass to force a spike. At a rational non-anchor the very same mechanism is too small, and resolving many prefixes at once is mandatory. Erdős #50 remains open.
