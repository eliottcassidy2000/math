# The 63 crossing: ternary chains, returning tournament ports, and octonion norm defects

This session combines [the audited \(H=63\) census](../../../07-reflections/h63-unlocks-as-complete-omega.md), [the physical 61–63 flip](../chanpak_63_group_actions_20261129/PAIRS.md), [the returning Mersenne clocks](../../../session197/palindrome-mersenne-clocks/PROOF.md), [the three-port ternary clock](../../../session197/ternary-clock/PROOF.md), [the octonion/Fano experiments](../../../04-computation/lrc_octonion_associator_fano_macmini_S74.py), and [the Moore 63 projection](../moore_berggren_fusion_frames_63_20261202/README.md). None of these results claims the full Chan–Pak spectrum or degree-57 Moore existence.

## The first shared realized count

Odd numbers partition uniquely into \(b\cdot3^j\), with \(b\) odd, \(3\nmid b\), \(j\ge0\). If a count is realized, its next ternary level is realized by an ordered join with a directed triangle. Indeed a Hamiltonian path must finish the first factor before entering the second. Thus the realized part of each chain is an upper tail (possibly empty); the full conjecture reduces to its first member in each chain. In the chain of 7, the two gaps are 7 and 21, and 63 is realized: the threshold is exactly the second multiplication. This is a statement about attainable counts, not that a physical threefold extension can begin at either missing tournament.

Starting at 0, \(x\mapsto2x+1\) gives \(2^j-1\). The equation
\[
2^j-1=7\cdot3^k,\quad j\ge1,\ k\ge0
\]
has exactly \((j,k)=(3,0),(6,2)\). For \(k>0\), \(j\) is even. Write \(j=2m\): \(2^m-1\) and \(2^m+1\) are relatively prime odd integers. Neither is 1 in this case, so one is 7 and the other is \(3^k\). The only power of two neighboring 7 is 8. Thus 63 is the only **realized** intersection, and the binary clock skips the gap 21. More generally \(v_3(2^j-1)=0\) for odd \(j\), and \(1+v_3(j/2)\) for even \(j\), by the difference-of-powers valuation formula.

The simultaneous packet structure exists literally on the nonzero elements of \(\mathbb F_{64}\), a six-bit space. The scalar groups of the two subfields, \(\mathbb F_4^\times\) and \(\mathbb F_8^\times\), give 21 triads and 9 heptads. Their product has order 21, and its three cosets give three \(7\times3\) grids of singleton intersections between triads and heptads. The seven nonzero additive octonion basis labels live on the \(\mathbb F_8\)-sized alphabet, but octonionic multiplication is not field multiplication. This is a common model of the counts, not a map sending every grid to a Hamiltonian-path witness.

## Literal strong births from the two smallest 63 seeds

A row mask specifies outgoing arcs on zero-based labels. Start at
\[
(238,236,248,240,195,16,160,32).
\]
Appending one vertex at a time, with outgoing mask respectively \(96,493,500\), gives exact heights \(63,189,567,1701\). The new vertices have signatures \(96,237,244\) against the original eight, and induce a transitive triangle \(237\to244\to96\) (with \(237\to96\)). Every order of adding those three sites works, and these six paths are the only three-step exact triples from this seed. Independent canonical augmentation through order eight yields class counts \(1,2,4,12,56,456,6880\) at orders 2–8 and certifies that the two order-eight 63 owners are exactly this seed and its **converse** (e.g. one relabeling of the converse is \(128,21,17,151,129,95,159,38\)). No smaller owner occurs. The first mask list is the older exact 61/63 contact seed; independently checking every flip shows the least strictly greater neighbor is 69, so **neither** minimal owner supports \(63\to65\) by one flip. Their least downward change is the old \(-2\).

For each minimal owner the successive labelled counts of exact-tripling extension paths are \(3,6,6,0\) at targets \(189,567,1701,5103\). This is an exhaustive statement about uninterrupted one-vertex tripling from minimal seeds, not about arbitrary \(H=1701\) tours or larger 63 starting orders. There is a sharp two-site escape from the displayed 1701 board: append a vertex with outgoing mask 32 and then one with mask 2048, giving \(1701\to3105\to5103\). Both insertions are mixed exterior contacts, so all boards remain strong. Reversing directions gives the converse path.

For the exhaustive extension test, if the new vertex beats \(O\) and loses to \(I\), the new count is
\[
 \sum_{j\in O}S_j+\sum_{i\in I}E_i+\sum_{(i,j)\in I\times O} C_{ij}.
\]
Here \(S_j,E_i\) are endpoint counts and \(C_{ij}\) counts ordered two-path covers of the old sites whose first path ends at \(i\) and second starts at \(j\). Subset DP computes all the data before scanning masks. The verifier also checks the literal witness heights directly.

## A global obstruction to fixed transitive-port growth

**Theorem.** Fix a finite tournament core and a set of expandable vertices that induces a transitive tournament. Replace each of those vertices by a transitive chain of arbitrary, independently chosen positive length, retaining the quotient contacts. Fix positive odd \(b\) and odd \(p>1\) (primality is unnecessary). The resulting counts meet \(\{bp^j:j\ge0\}\) in only finitely many distinct heights. The same holds for any finite bank of such cores. It does not cover repeatedly adjoining new strong components or a cyclic set of simultaneously growing ports.

*Skeletons.* Collapse every maximal run in one expanding module to its letter. Between successive runs of a letter there must be an ordinary site; otherwise there would be a closed directed walk in a transitive tournament on the expandable letters. Each run count \(k_i\) is bounded by one plus the number of ordinary sites. Hence
\[
H(\mathbf m)=\sum_{\mathbf k}a_{\mathbf k}\prod_i k_i!\,S(m_i,k_i)
\]
where \(S(m,k)\) is a Stirling number of the second kind. Expansion by inclusion-exclusion gives a finite sum of monomials in the exponent variables \(m_i\). Also \(a_{\mathbf k}\) is divisible by \((k_i-1)!\) for each \(i\): permute the nonempty internal fragments between occurrences of letter \(i\). They each contain a distinct ordinary site and the action is free; contacts into and out of \(i\) remain unchanged.

*Any infinite intersection would imply a ray.* Apply the [Evertse–Schlickewei–Schmidt S-unit theorem](https://annals.math.princeton.edu/2002/155-3/p04) to the zero sum \(H(\mathbf m)-bp^j=0\). Its finitely many fixed monomial terms lie in a finitely generated group of rational numbers. Partition a solution into minimal vanishing subsums, and normalize each subsum by one term, so it has no vanishing proper subsum. The theorem yields only finitely many ratio patterns for every partition. Among infinitely many distinct heights, choose one common pattern and two exponent vectors with distinct \(j\), comparable coordinatewise (apply the elementary monotone subsequence lemma successively to the length coordinates after ordering by increasing \(j\)). Every term ratio is a fixed constant times a monomial in the exponents. The arithmetic ray through these two vectors keeps each ratio fixed and hence is a ray of exact equalities. Its length coordinates are \(m_i=m_i^0+a_i q\), and \(j=j_0+cq\), with nonnegative integer \(a_i\) and \(c>0\).

*The leading coefficient is even.* Incorporate any fixed-length modules into the ordinary core. In the remaining skeleton expression, the leading base is the maximum \(\prod_i k_i^{a_i}\) over skeletons with \(a_{\mathbf k}>0\). All \(a_i>0\), and the leading coefficients of the individual summands are positive, so there is no leading cancellation. This base must equal the odd number \(p^c>1\). Thus each maximizing tuple has an odd \(k_i\ge3\) for at least one \(i\), and \(a_{\mathbf k}\) is even. Each such contribution \(a_{\mathbf k}\prod_i k_i^{m_i^0}\) is even. This contradicts the odd leading coefficient \(bp^{j_0}\). The base-three barrier thus persists even if lengths are chosen by a nonperiodic search. A cyclic triple of growing letters can avoid the skeleton bound because it can loop without visiting any ordinary site.

## The octonion inverse test

For an octonion \(u\) of norm one, write \(L_u\) for real left multiplication. Norm composition from [Baez](https://math.ucr.edu/home/baez/octonions/) gives \(L_u^*L_u=I,\ L_u^*=L_{\bar u}\), so
\[
(8L_u-I)^*(8L_u-I)=(65-16\Re u)I .
\]
Thus a single octonion multiplier gives scalar singular data, even though compositions of different octonion multiplications are not governed by associativity of their arguments. For a pure imaginary unit \(J=L_u\), \(J^2=-I\), so \((8J-I)^{-1}=(-8J-I)/65\). For any real involution \(P\), by contrast, \((8P+I)^{-1}=(8P-I)/63\). These are exact split and rotation norms \(8^2-1\) and \(8^2+1\); the actual Moore panel does not require \(P^2=I\).

In the [Moore projection](../moore_berggren_fusion_frames_63_20261202/README.md), the same formula \((8P-I)/63\), now for the return permutation on 56 slots restricted to its zero-sum space, has singular values \(\sqrt{65-16\cos\theta}/63\). The return is a derangement: otherwise a fixed leaf would close a triangle. No such panel is even isoclinic (all singular values the same). In fact its smallest possible singular-value spread is exactly
\[
\delta=\frac{\sqrt{65+16\cos(\pi/5)}-7}{63}=0.02902548\ldots .
\]
If \(P\) has at least two cycles, the standard space has a fixed direction, so the minimum is \(1/9\). If any cycle is even, the maximum is \(1/7\). If all are odd, the largest cycle is at least 5, since cycles have length at least 3 and 3 does not divide 56; the maximum is increasing in the largest odd length. Type \(3^{17}5\) attains the claimed bound among derangements. A single 56-cycle has spread \((9-\sqrt{65-16\cos(\pi/28)})/63\), strictly larger (e.g. \(\cos(\pi/28)>0.99\) and \(\cos(\pi/5)<0.82\)). By the singular-value perturbation inequality, any scalar multiple of any orthogonal map of the same dimension is at operator-norm distance at least \(\delta/2\). The bound is sharp in the class of derangement panels, without claiming that the minimizing cycle type can occur in a Moore graph.

This strengthens the obstruction to a literal octonion description: even after arbitrary orthonormal changes of basis, one scalar norm-multiplicative readout cannot reproduce a real three-branch panel. Separate spectral modes or mixed tensors would be required; the result does not exclude more general uses of octonionic algebra.
