# Erdős 23: binary cut certificates, with the first Fano obstruction

November 30, 2026. [Catalog](https://conjectures.io/problems/erdos23-erdos-23). This extends the [shared-class pentagon proof](../conjectures_io_pentagon_satellites_totient_support_20261130/SHARED_CLASSES.md) in a different direction. No complete solution is claimed.

**Theorem (exact finite certificate in relation dimension four).** Let \(S\) be distinct nonzero vectors spanning \(\mathbb F_2^r\), with no three distinct vectors summing to zero. If \(|S|-r\le4\), every graph admitting a homomorphism to \(\operatorname{Cay}(\mathbb F_2^r,S)\) satisfies the Erdős \(N^2/25\) bound. This includes arbitrary nonnegative product vertex weights. For relation dimension at most three, the binary covering lemma is analytic; in dimension four, replay `node verify.js`. The cut theorem uses the published high-density tail, but the binary covering lemma does not.

There is a 32-vertex triangle-free example in relation dimension four whose optimal worst-direction failure is **\(3/13\)**. Four equally likely cuts cannot achieve failure \(\le1/4\) on every edge, even with nonlinear cuts; a fractional distribution can. The example does not map to the pentagon, Petersen, or Clebsch graph, and its unweighted edge density lies between the two outer density ranges.

## 1. Why 3/4 edge coverage suffices

Write \(m\) for the number of edges and \(p=2m/N^2\). A bank of cuts crossing every edge with probability at least \(3/4\) gives a cut leaving at most \(m/4\) edges. For \(p\le0.3197\) this is at most \(0.0399625N^2\). For \(p\ge0.3197\), use [Balogh, Clemen and Lidický, Theorem 1.2(b)](https://arxiv.org/abs/2103.14179). Their sufficiently-large-order version transfers by uniform blow-up: the minimum uncut count of a \(k\)-fold blow-up is exactly \(k^2\) times the original. The easy direction copies a cut; the reverse samples one independent representative per fibre from the blown-up cut. Also \(2m'/N'^2=p\), so the density relative to \(\binom{N'}2\) is at least \(p\). Rational blow-ups and continuity give product weights. The fractional cut-covering number in [Šámal's terminology](https://arxiv.org/abs/0911.2589) is thus at most \(4/3\) for a bank crossing all edges with probability at least \(3/4\). This criterion is a sufficient condition, not a reformulation of the conjecture.

**Robustness.** For a triangle-free graph, given vertex labels in any such template, suppose a fraction \(q\) is a pointwise upper bound for failure on the on-template edges, and \(B\) counts off-template edges. Pull the cut bank back along the labels even when the labeling is not a homomorphism: its mean loss is at most \(qm+(1-q)B\). In particular it suffices that
\[
 B/N^2\le [1/25-q(0.3197)/2]/(1-q).
\]
For \(q=1/4\) this allows \(B\le N^2/20000\). For the example with \(q=3/13\) it allows \(B\le809N^2/200000\); for \(q=1/5\) it allows \(B\le803N^2/80000\). This makes the natural structural target an **edit approximation** in the middle density band, not an exact homomorphism of every triangle-free graph.

## 2. From cuts to correction packets

Put the \(m=|S|\) generators in the columns of a matrix \(M\). Let \(H\) have as rows any basis for \(\ker M\), let \(d=m-r\), and set \(t=H{\bf1}\), all over \(\mathbb F_2\). The direction vector of a linear cut belongs to \(\operatorname{im} M^\top=\ker H\). A subset \(J\) of directions can be its exact *uncut* set iff the columns \(H_j\), \(j\in J\), sum to \(t\). Call it a packet. If \(t=0\), all directions can be cut at once. Otherwise any functional \(\ell\) with \(\ell(t)=1\) reads an odd row word \(\ell H\). This is a genuine relation on distinct nonzero \(S\), so triangle-freeness gives \(|\ell H|\ge5\).

Disjoint packets give a cut bank in which each direction fails at most once. More generally, a fractional packet packing assigns a nonnegative weight to each packet, with weight-sum at most one at each coordinate. A packing of total weight \(L\) gives a probability bank with failure \(\le1/L\). Minimize the support of each packet if desired: extra uncut coordinates cannot help this optimization.

There is no loss for the worst-edge optimization from using only characters. For a cut with sign function \(f:\mathbb F_2^r\to\{-1,1\}\), average its translations. Its failure rate in direction \(s\) is
\[
 \tfrac12(1+\mathbb E_x[f(x)f(x+s)])
 =\sum_{\chi:\chi(s)=1}\widehat f(\chi)^2 .
\]
The squares sum to one, so this is a mixture of the character cuts. If using arbitrary cuts, translation averaging first can only improve the largest failure. A specified small *integral* bank is different: Fourier weights need not have small denominators.

## 3. Why the rank-three packet packing is exact

In the column multiset first remove each \(t\) singleton and match as many complementary pairs \(h,h+t\) as possible. Discard zero columns. Let \(L\) be the number of disjoint packets obtained. Each odd row word \(\ell H\) spent exactly one count on each packet. In the quotient by \(t\), there remains at most one label for each nonzero quotient element, with an arbitrary multiplicity. For \(d\le3\) pad by zeros so the quotient has dimension two. There are three nonzero quotient elements \(u,v,u+v\). The three residual readings of a functional \(\ell(t)=1\) have a fixed XOR, and all four triples of that XOR occur (zero multiplicities are allowed). With XOR zero some row loses nothing on the residual. With XOR one the minimum residual row weight is the least of the three multiplicities, and exactly that many packets can be made by taking one of each type: their sum is \(t\). Every packet meets each odd row in at least one coordinate, so this construction proves equality between the minimum odd relation length and the maximum number of disjoint packets. It is at least five in this triangle-free setting.

## 4. A finite Fano certificate in rank four

After the same greedy removal, the quotient is now \(\mathbb F_2^3\), with seven nonzero labels. In coordinates with \(t=(0,1)\), the residual type \(u\) has signed label \((u,b_u)\) and multiplicity \(m_u\). Changing the linear section toggles \(b\) by a linear word, leaving sixteen sign patterns. If \(L\ge4\) stop. Otherwise:
* Truncate each multiplicity at 5. The test \(\min_\ell|\ell H_{\rm residual}|\ge5-L\) is unaffected: any count truncated was already at least 5 by itself.
* Enumerate the inclusion-minimal subsets of the seven labels that sum to \(t\). No minimum packet can use two copies of the same signed label.
* Let \(P(m)\) be the greatest number of disjoint packets using those capacities. Compute it by \(P(m)=\max_J(1+P(m-{\bf1}_J))\) over feasible minimal packets, or zero if none fit. This is indexed by the seven base-6 digits, in increasing order.
* When \(P(m)+L<4\) despite passing the row-weight test, the seven minimal packets are the **seven Fano lines**, each label is present, and \(7/3+P(m-{\bf1})+L\ge4\). Put mass \(1/3\) on each line using one copy per label, then use the residual integer packing and the already removed packets.

The exact integer verifier checks all sixteen patterns times \(6^7\) multiplicity vectors and all admissible \(L=0,1,2,3\). There are 36 failures of the plain integer target (28, 7, 1, 0 by \(L\)); all have the line repair. The test deliberately does not use the overall parity condition on the residual, so it also certifies that slightly relaxed input space. This is a finite arithmetic proof, not sampling or floating-point optimization.

## 5. Why four deterministic cuts really fail

Take \(H\) with two columns \(t\) and one each of the seven columns \((u,1)\), \(u\ne0\) in \(\mathbb F_2^3\), with \(t=(0,1)\). Take \(M\) with rows a basis of \(\ker H\); one explicit generator list as five-bit integers is \(15,1,22,26,2,28,4,8,16\). The nonzero words of the row space of \(H\) have weights 4, 5, or 9; in particular its generator columns in \(M\) are nonzero, distinct, and triangle-free. The smallest packets are the two \(t\)-singletons and the Fano lines. Each two lines meet, so at most three disjoint linear packets exist. The fractional packing gets \(2+7/3=13/3\). Conversely put weight 1 on each singleton coordinate and \(1/3\) on each Fano coordinate. Every packet costs at least one. The expectation and Fourier reduction give the exact lower bound \(3/13\) on worst-direction failure, even over nonlinear cuts. Uniform vertex weights give 144 edges and a minimum of 16 uncut (a singleton packet achieves it; at least one failed direction in every Fourier term proves the reverse).

To rule out four equally likely **nonlinear** cuts, use their four sign bits as a map into the graph on \(\mathbb F_2^4\) with edges at Hamming distance at least three. That graph is the Clebsch graph: its five generators are the four triples and the all-one word, with sole relation that their sum is zero. Omitting any one of the five directions has a character cut, giving worst-edge failure \(1/5\). Any four-cut cover would therefore imply a \(1/5\) cover by pullback, contradicted by \(3/13\). For the Petersen graph \(KG(5,2)\), the five cuts by membership of a specified ground-set element give the same \(1/5\) guarantee, so neither it nor the pentagon can be the example's image. The example's density \(2m/N^2=9/32\) lies strictly between 0.2486 and 0.3197. The claim here is not that the unweighted 32-site example in isolation was beyond existing methods; its **arbitrary blow-ups and homomorphic preimages** follow from the uniform bank.

## 6. What to try against the open case

A concrete search is to label middle-band triangle-free graphs by low-relation binary templates, minimizing weighted off-template contacts. The dual certificate asks for an edge weighting that defeats any proposed bank; this is a more informative obstruction than the unweighted maximum cut. Rank five changes the residual geometry from seven points to fifteen. The five-cut absorption proof pays for off-template contacts with local missing bands; here we get a small global edit allowance immediately. Combining that with a pointwise repair rule, or exploiting density to force a structured palette in the first place, is the missing global step. The [small-order flag-certificate preprint](https://arxiv.org/abs/2606.28041) attacks the same band via rooted cuts and an integrality step; the present palette proof supplies exact certificates for an unrelated class, not a replacement for its universal approximation bound.

[Cross-session bridge atlas](BRIDGES.md) separates the ideas that actually transferred from analogies that did not yet give a proof.

[Follow-up: the square-sum 25/32 bridge](../square_sum_25_32_fano_cut_bridge_20261130/README.md) builds this exact Fano graph from square-sum circuit signatures and exhibits a spanning embedding after any one of three contact deletions.
