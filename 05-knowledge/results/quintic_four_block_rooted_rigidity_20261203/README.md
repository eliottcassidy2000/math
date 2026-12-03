# Fixed-port rigidity, a four-flip repair, and reciprocal prime colors

## 1. Exact classification of the old six-flip left profile

Use the rooted statistics of [the previous repair](../prime_transport_fifth_repair_20261203/REPAIR.md): \(h=H(A)\), \(e\) counts spanning paths ending at the root \(a\), and \(R=\sum_{a\in Y}s_a(A[Y])H(A-Y)\), where \(s_a\) counts spanning paths starting at \(a\) and the empty path counts once.

**Theorem.** The conditions \(R=h,\ e=1\) hold exactly for a transitive board rooted at its sink or a transitive chain \(A-a\) in which \(a\) beats just one vertex \(w\), not the last. In the latter case \(h=1+2^k\), with \(k\) vertices after \(w\).

A pair counted by \(R\) consists of \(P,Q\) covering the vertices, with \(Q\) starting at \(a\); \(P\) may be empty. The \(h\) pairs that concatenate are exactly the spanning paths, cut at \(a\). If there are two distinct root outneighbors \(u,v\), take a Hamiltonian path \(x_1,\ldots,x_\ell\) of the complement of \(a,u,v\). At some cut \(i\), \(x_1\cdots x_i u\) and \(a v x_{i+1}\cdots x_\ell\) are directed, possibly exchanging \(u,v\). Otherwise failure in both orders at cut zero forces \(x_1\) to beat both, failure at cut one forces \(x_2\) to beat both, and so on; then the last cut succeeds. For an empty complement the cut is immediate. This pair cannot concatenate, so \(R>h\). With at most one outneighbor any nonconcatenating pair must have \(Q=(a)\), because otherwise \(P\)'s last and \(Q\)'s second vertices would be two distinct outneighbors. Thus \(R=h\) also requires no Hamiltonian path of \(A-a\) to end at an outneighbor of \(a\). It follows that \(e=H(A-a)\); if \(e=1\), Rédei's equality case gives a transitive deletion. The only allowed exceptional arc is to \(w\) before the last chain vertex. Nonterminal occurrences of \(a\) precede \(w\) immediately; arbitrary subsets of later vertices go before \(a\), giving \(2^k\) paths plus one ending at \(a\).

The old five right ports give endpoint defects \(70(h-R),108(h-R)\), and lower gain \(4(R-h)+2e\). Therefore exact septuple heights and lower gain two force the classified slice. Not even an arbitrary left board widens that rail beyond \(p=160\cdot2^k+153\) (and the transitive case \(153\)). The other proportional ports give \(p=49(h+R)-13e\) and upper gain \(12e\), hence with \(e=1\) the residue is \(36\bmod49\). Matching an adjacent suffix-rank edit \(j\to j+1\) to the gain instead requires \(j(j+1)=12e\). Prescribed-prime coverage remains open.

## 2. A new four-flip pointed repair at three prime heights

Use the proportional ports from the same packet. Their right-hand profiles are \((49,49,13),(343,343,103),(343,343,91)\) and the last two rooted prefix lists start \((1,1,3,7),(1,1,4,12)\). Keep the left chain above with \(h=R=2^k+1,e=1\). This gives \(p=98\cdot2^k+85\), and upper heights \(7p-12\to7p\). With the original local right labels (root 7), exchange labels 3 and 4 in the final donor board. In the *physical dual* orientation the two upper cores then differ by exactly three arcs, \(7\to1,\ 4\to3,\ 6\to7\). The rooted prefix increment still gives one extra pentagon through \(w\): all outneighbors of the root gain exactly one by the original two-port formula. A fourth flip exchanges suffix ranks 3 and 4, adding \(F(4)-F(3)=6\) to the five-row sum, with \(F(j)=(j^3-j)/6\). Suffixes leave Hamilton count unchanged.

| \(k\) | prime \(p\) | Five lower ranks at \(p\) | Five upper ranks at \(7p-12\) |
|---:|---:|---|---|
| 5 | 3221 | \(2,3,4,14,19\) | \(3,11,13,21,38\) |
| 9 | 50261 | \(2,3,6,12,53\) | \(3,2,17,37,100\) |
| 11 | 200789 | \(2,5,7,37,82\) | \(3,6,7,35,161\) |

Here \(H=2\sum F(j)+1\) on all recorded boards and upper suffix lengths are \(J-k-10\) for final mark \(J\) on \(w\). Four other upper marks are fixed suffix vertices, none at rank 4 before the flip. Trial division verifies the three primes. The \(k=1\) prime 281 has no such rank calibration with four distinct positive suffix ranks including 3, with 4 initially unmarked, and \(w\) as fifth mark: the sum cap forces \(J\le18\), hence the suffix length is at most 7, so a direct check of these few rows is complete. This is a simultaneous marked \(p,7p\) witness and an upper repair, not a lower \(p-2\to p\) repair for this second family.

Full Paley-seven module symmetry cannot replace either repair: the \(C_7\rtimes C_3\) action on ordered paths is free, since fixing the path fixes each vertex; and reaching \(7p=21\) at \(p=3\) is excluded already by the module's own 189 paths (keep it consecutive in one quotient path). The [translation-only seven module](../exponent_graph_and_cyclic_septuple_20261203/) does allow \(7\cdot593\) and \(7\cdot827\). This rules out a symmetry type, not all routes to [Chan–Pak](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf).

## 3. Three markings of the first 25 primes

The [five rank quintiles](../first25_spread_target_returns_20261116/QUINTILES.md) have Ogg-layer counts \((5,0,0),(1,3,1),(0,2,1),(0,0,2),(0,0,0)\) with layers \(6+5+4\) and ten other primes. The [prime-value square-sum graph](../ogg25_moser_marked_zeta_20261130/) instead has cycle-space dimension three. For the quintic the \(1\bmod5\) lane is \(11,31,41,61,71\), in quintiles \(1,3,3,4,4\). Four of these are Ogg (all but 61), but their \(F_{(p-1)/5}\bmod p\) are \(1,8,21,22,22\), all nonsplit; the signed prefix at the five quintile ends is \(-1,-1,-3,-5,-5\). The first split is 211.

For \(K=\mathbb Q(\zeta_5)\), let \(M=K((\varphi^2)^{1/5})\). A prime ideal over eligible \(p\) reads the Kummer symbol \((\varphi^2)^{(p-1)/5}\in\mu_5\); Binet gives the Fibonacci test since \(\varphi/\bar\varphi=-\varphi^2\) and \((p-1)/5\) is even. The nonidentity labels rotate with the prime ideal, whereas the identity decision descends. The [fixed ray character](../golden_quintic_recursive_colors_20261203/QUINTIC.md) pins down these choices simultaneously. For every fixed rational modulus \(m\), in every reduced progression compatible with eligibility, \(1/5\) of eligible primes split asymptotically. Enlarge \(m\) by 5: \(M\cap\mathbb Q(\zeta_m)=K\), since the F20 commutator is the translations and the intersection contains \(K\) and is abelian. Chebotarev in the compositum then gives one identity lift and four nonidentity lifts over the required cyclotomic action. Thus no fixed rational congruence filter can recover the actual colors. This concerns eligible primes colored by a Fibonacci zero, not prime integers equal to \(F_n\). For \(F_n=p\) prime and \(n>4\), \(n\) is prime and is the rank of apparition; if \(p\equiv1\bmod5\) and \(p\ne5\), \(n\mid(p-1)/5\), so the literal Fibonacci primes in that lane are already on the split side.

## 4. Actual fifth samples never converge

With the normalized fifth-power readings \(B_j\) in [FIFTH.md](../prime_transport_fifth_repair_20261203/FIFTH.md), bounded dyadic sums of \(|B_j|/j\) are equivalent to the golden Hecke GRH. A finite limit of \(B_j\) would give GRH. Under GRH, the inherited zero-wave expansion and its locally uniform \(L^2\) convergence on the log scale give log mean \(-1\) for \(B_j\) (no center zero). This alone forbids the synthetic limit zero. More strongly for any certified nonreal zero \(\rho=1/2+i\gamma\) of multiplicity \(m_\rho\), the logarithmic Fourier coefficient at that frequency is
\[
 \lim_{X\to\infty}\frac1{\log X}\sum_{j\le X}
  \frac{B_j}{j}\exp(-5i\gamma\log j)=-\frac{m_\rho}{\rho}
 \qquad\text{under GRH}.
\]
Indeed, replace the shrinking fifth cells by their weighted averages on \(y=5\log j\); the local RMS error tends to zero and \(dy\) gives weights \(5/j+O(j^{-2})\). Truncate the zero waves at fixed height, use orthogonality in the logarithmic Cesàro average, and send the height to infinity by the inherited uniform tail \(L^2\) estimate. A constant limit would have zero coefficient at every nonzero frequency. Thus no finite limit is possible, unconditionally by the dichotomy; if GRH fails the absolute dyadic sums must instead be unbounded. [Certified nonreal critical zeros](../golden_prime_seams_20261203/PRIME.md) · [Synthetic four-block coloring with limiting sample zero](../prime_transport_fifth_repair_20261203/SYNTHETIC.md).

This excludes the advertised small limit for the real rays but gives a lower/spectral test, not the needed upper bound on actual fifth readings. The arithmetic upper estimate remains equivalent to GRH for this single golden factor.

Run the [finite verifier](check.py) with Python 3.
