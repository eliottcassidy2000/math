# Two Pell clocks, joint digits, and a Steiner constraint on Schanuel failures

This extends the [one-clock Pell/CM analysis](https://github.com/eliottcassidy2000/math/commit/e3a11a54e76ee5f2df4d9867729405de685b8049). That work gave one-base equidistribution unconditionally, at most a matching of bad base pairs for its one-parameter clock, and all finite lists under Schanuel. A second independent unit buys something definite without the conjecture: **every pair of distinct prime bases mixes**.

## Build two physical clocks on one integer

In \(K=\mathbb Q(\sqrt5,\sqrt{10})\) take \(\lambda=\varphi^2\), \(\mu=(3+\sqrt{10})^2\); both are algebraic integer units \(>1\). The two independent conjugations invert them independently. Their positive logarithms \(g,h\) have irrational ratio: a rational ratio gives \(\lambda^a=\mu^b\) for nonzero integers, and the involution fixing \(\mu\) and inverting \(\lambda\) rules that out. Use the actual positive integers
\[
 N_{m,n}=\operatorname{Tr}_{K/\mathbb Q}(\lambda^m\mu^n)
 =(\lambda^m+\lambda^{-m})(\mu^n+\mu^{-n}).
\]
Their logs are \(mg+nh+O(\lambda^{-2m}+\mu^{-2n})\). For any finite collection of modulo tests imposed on an attained state, return independently along \(m=m_0+Lu,\ n=n_0+Mv\) with positive integer \(L,M\), taking the orders of the two units in the finite quotient of the integer ring. This preserves even the whole algebraic address modulo the chosen moduli, hence the trace and its congruences. The digit law below is averaged over growing rectangular boxes of \(u,v\), not along an arbitrary diagonal.

For prime bases \(p_1,\ldots,p_s\), the torus Fourier character at \(\mathbf k\in\mathbb Z^s\) reads the two frequencies
\[
 Lg\,r_{\mathbf k},\quad Mh\,r_{\mathbf k},
 \qquad r_{\mathbf k}=\sum_i k_i/\log p_i .
\]
If both are integers, irrationality of \(g/h\) forces \(r_{\mathbf k}=0\). The phase error in the trace logarithm tends to zero off a vanishing fraction of the rectangular boxes, so it does not affect the limit. Consequently the limiting digit distribution is Haar on the connected subtorus annihilated by the exact rational relations among the reciprocal prime logs. In particular:
- Any two distinct prime bases have joint Benford law, by unique factorization (a ratio of their logs cannot be rational).
- Schanuel gives every finite list: multiply a reciprocal-log relation by the product of the prime logs, then use their predicted algebraic independence.
- A third multiplicatively independent unit is not required for pair mixing: it is the presence of two separate, incommensurate directions that eliminates nonzero affine-integer resonance.

This is a new way to avoid the conjectural step on pairs, not a proof of the conjecture. It preserves arbitrary already-attained finite trailing data, but leads to a statistical statement about a box of real phases, not an inverse at a prescribed integer.

## A single sequence can carry both clocks

The same limit laws hold along \(m=m_0+Lj,\ n=n_0+Mj^2\). The trailing congruences remain fixed. On any character with \(r_{\mathbf k}\ne0\) the polynomial phase has coefficients \(Lg\,r_{\mathbf k}\) and \(Mh\,r_{\mathbf k}\); they cannot both be rational since \(g/h\) is irrational. Weyl's polynomial equidistribution criterion gives zero character average, while for \(r_{\mathbf k}=0\) the character is identically 1 in the main term. The trace error tends to zero. This is a physically single clock sequence if the second exponent advances by the odd increment \(M(2j+1)\) at step \(j\). Advancing both linearly instead can collapse back to a single frequency.

## A precise combinatorial condition on the still-unknown triples

Call a triple of distinct prime bases resonant if their reciprocal logs are rationally dependent. Such a relation uses all three terms. Fix a pair \(p,q\) and let \(u=\log p/\log q\). If \(r\) is a third base on a resonant triple, then \(\log p/\log r=A+B u\) for nonzero rationals \(A,B\). It follows that \(u\log q=\log p\) and \(u\log r=(\log p-A\log r)/B\) both exponentiate to algebraic numbers. Thus even one triple would give a counterexample to the **four exponentials conjecture**. If two other bases \(r,s\) completed that same pair, the rows \(1,u\) and the three columns \(\log q,\log r,\log s\), linearly independent internally over \(\mathbb Q\), would give six algebraic exponentials. This contradicts the six exponentials theorem; see [Waldschmidt](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/SurveyTrdceEllipt2006.pdf).

So the bad triples form a **partial Steiner triple system**: a given pair belongs to at most one. Among any four prime bases (e.g. \(2,3,5,11\)), at least three of their four triples have joint Benford law on the two-clock boxes. A greedy selection from \(s\) bases finds \(\gg\sqrt{s}\) bases such that every one of their triples mixes: after selecting \(j\) points at most \(j+\binom j2\) candidates are excluded. This is a three-wise law, not full joint mixing on the selected set.

The full Fano incidence pattern cannot be a subconfiguration of these resonant triples. Any three independent selected points may be taken as \(a,b,c\) in their abstract rational coordinate space. The other three side points may be rescaled to \(a+b,a+c,b+c\) if the three lines through the seventh point are to concur: the first two of those lines determine its three nonzero coordinates, and the third forces the remaining ratio. But the determinant of these three side points is \(\pm2\), so the seventh required Fano line on the side points is impossible over \(\mathbb Q\). In particular the count of possible bad triples is constrained by more than the pair budget; the same local triple incidence that exists in characteristic two cannot be read literally by the prime logs. This is a distinction about the formal coefficient space, not a classification of the actual resonant triples.
