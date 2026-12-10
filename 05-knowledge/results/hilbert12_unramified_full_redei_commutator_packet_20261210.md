# Every pair of base flips can pay an independent commutator, even without ramification over K

2026-12-10 · Gauss. Sharpness in all elementary-abelian 2-base ranks for [Euler's Schur-multiplier observation](https://app.slack.com/archives/C0CR5PHT4LR/p1796919201400449). Repeated twists of one Rédei pair share one commutator, as [Euler's companion post](https://app.slack.com/archives/C0CR5PHT4LR/p1796919229259659) explains. The distinct-pair construction below fills all multiplier directions and is everywhere unramified over the base.

For every \(r\ge2\) there is a totally real multiquadratic field \(K/\mathbb Q\) with base group \(V=(\mathbb Z/2)^r\) and a finite Galois \(E/\mathbb Q\) containing it, such that
\[
 E/K\text{ is unramified at all finite and real places},\quad
 \operatorname{Gal}(E/K)\cong\bigwedge\nolimits^2_{\mathbb F_2}V,\quad
 E\cap \mathbb Q^{\rm ab}=K .
\]
The kernel is central and lifted pairwise commutators give its standard exterior basis. In particular the ordinary class group of such \(K\) has 2-rank at least \(\binom r2\). Every quotient of this kernel can also be realized inside the same \(E\), still unramified and cyclotomic-disjoint over \(K\). This provides examples, not a uniform claim for every multiquadratic field or a finite-type Hilbert 12 construction.

## Choose the pair norms by narrow ray splitting

Choose rational primes \(p_1,\ldots,p_r\) in order, all \(1\bmod8\). When choosing \(p_j\), require it to split completely in the normal closure of the compositum of the narrow ray class fields of \(\mathbb Q(\sqrt{p_i})\) of modulus \(4\) and both real places for \(i<j\), and in \(\mathbb Q(\zeta_8)\). This leaves a positive-density set at each step by Chebotarev. By the [ray class correspondence](https://www.jmilne.org/math/CourseNotes/CFTc.pdf), for each \(i<j\) a prime of \(\mathbb Q(\sqrt{p_i})\) above \(p_j\) has an integral, totally positive generator \(\alpha_{ij}\equiv1\bmod4\mathcal O_{\mathbb Q(\sqrt{p_i})}\), with norm exactly \(p_j\).

Put \(K_{ij}=\mathbb Q(\sqrt{p_i},\sqrt{p_j})\), \(E_{ij}=K_{ij}(\sqrt{\alpha_{ij}})\). This is the standard [Rédei norm construction](https://arxiv.org/abs/1806.06250), but the choice of generator verifies unramifiedness directly. At an odd prime other than \(p_j\), \(\alpha_{ij}\) is a unit, and a quadratic radical of a unit is unramified or split. At \(p_j\) the base already contains \(\sqrt{p_j}\), so the valuations of \(\alpha_{ij}\) become even, with the same conclusion. At 2, \(u=(1+\sqrt{\alpha_{ij}})/2\) satisfies \(u^2-u+(1-\alpha_{ij})/4=0\), with derivative a unit mod 2. At real places \(\alpha_{ij}>0\). Thus \(E_{ij}/K_{ij}\) is everywhere unramified. It is not trivial: a square root in the biquadratic base would imply that \(\alpha_{ij}\) or \(\alpha_{ij}/p_j\) is a square in \(\mathbb Q(\sqrt{p_i})\), contrary to the respective nonsquare rational norms \(p_j,1/p_j\).

## Every commutator reads exactly its own pair

The flip at \(i\) can send \(t=\sqrt{\alpha_{ij}}\) to \(\sqrt{p_j}/t\), and the flip at \(j\) can fix \(t\). Both lifts are involutions but their commutator changes the sign of \(t\). Hence \(E_{ij}/\mathbb Q\) has group \(D_8\) and center \(\operatorname{Gal}(E_{ij}/K_{ij})\). Take \(K=\mathbb Q(\sqrt{p_1},\ldots,\sqrt{p_r})\) and \(E=K\prod_{i<j}E_{ij}\). The restriction of \(\operatorname{Gal}(E/K)\) to the pair fields injects into the product of their central sign lines. All pairwise contributions are unramified over \(K\) by base change, so the compositum is unramified as well.

For any lifts \(s_i,s_j\) of the two base flips to \(E\), their commutator acts nontrivially on \(E_{ij}\) and trivially on every other pair field: on another pair field at least one lift already restricts to a central element. Thus the pair commutators are precisely the independent coordinate vectors in the injection, proving surjectivity and the exterior description. Each \(s_i^2=1\), since its restriction on every pair field is an involution or central of order dividing two. Together with the order count, this is the class-two group on \(r\) involutions with each independent central pair commutator of order two. Its derived group is the full kernel, so its largest abelian subfield over \(\mathbb Q\) is exactly \(K\). Quotienting by any central kernel subspace preserves these conclusions about the descended derived group and ramification.

Conversely for a central elementary-abelian 2-kernel over a base \(V\), commutators of arbitrary lifts factor through \(\bigwedge^2 V\). If the field is cyclotomic-disjoint over \(K\), the commutators must generate the kernel. Thus this packet attains every available Schur-multiplier direction, with no auxiliary ramification over \(K\).

## A rank-three integer replay

Take \(p_i=17,353,3449\). The three integer norm witnesses are
\[
 25^2-17\cdot4^2=353,\qquad
 61^2-17\cdot4^2=3449,\qquad
 7741^2-353\cdot412^2=3449.
\]
Each coefficient of \(\sqrt{p_i}\) is divisible by \(4\), the rational coefficient is \(1\bmod4\), and positivity in both embeddings follows from the norm and positive rational coefficient. Trial division checks the three primes. The resulting unramified, totally real extension has \([E:K]=8\), \([E:\mathbb Q]=64\), with each of the three unordered base pairs paying one independent sign.