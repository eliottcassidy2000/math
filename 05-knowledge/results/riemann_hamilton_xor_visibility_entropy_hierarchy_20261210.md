# The entropy price of protecting layer views: all filter degrees and observer sizes

2026-12-10. The [full proper-view repair](https://github.com/eliottcassidy2000/math/commit/f3ba2281d6804809ac2cae191d65b1dc07dce0ae) shows that protecting the entire size vector and every proper subset of layers does not change the **leading** entropy cost of exact uniform XOR. Here is the smaller nonzero surcharge for a general high-order size filter, and the hierarchy when observers see fewer layers. The [concurrent finite Gram calculation](https://github.com/eliottcassidy2000/math/commit/914582f6ac71a222f6b33be69e15d57db563247e) independently finds the balanced proper-view special case. The surcharge measures the second moment of the *conditional* first surviving Walsh coefficient, which the leading XOR law cannot see.

Fix the number of layers \(B\ge3\). Under the independent baseline \(\mathbb P\) the sizes \(N_i\) are iid from the same finite menu, all of one parity and within \(O(\sqrt h)\) of \(h/2\). Given the sizes, layers are independent uniform subsets of their sizes. Put
\[
 \lambda_j(n)=\mathbb E[\chi_J(X)\mid |X|=n]\quad(|J|=j),\qquad
 \bar\lambda_j=\mathbb E\lambda_j(N_i).
\]
Assume fixed \(K\ge1\) with \(\bar\lambda_j=0\) exactly for \(1\le j<K\), and
\[
     h^{K/2}\bar\lambda_K\to\gamma\ne0,\qquad
     h^K\mathbb E\lambda_K(N_i)^2\to\kappa .
\]
For example, if \((h-2N_i)/\sqrt h\Rightarrow X\), then \(\gamma=\mathbb EH_K(X)\), \(\kappa=\mathbb EH_K(X)^2\), for the probabilists' Hermite polynomial: expand the fixed-degree coefficient of \((1+t)^{h-n}(1-t)^n\) at \(t=z/\sqrt h\) and divide by \(\binom hj\).

Let \(U\) be parity-uniform and \(\nu\) the baseline XOR law. Let \(I_s\) be the minimum KL against \(\mathbb P\) making the XOR exactly \(U\), preserving the full size law, and preserving the conditional product law of each subset of at most \(s\) layers given all sizes. For \(2\le s\le B-1\) the answer is
\[
 \boxed{ I_s-D(U\Vert\nu)\ \sim\
       \frac{\binom Bs\gamma^{2B}\kappa^{B-s}}{2K!}
       h^{-K(2B-s-1)}.}
\]
For \(s=0,1\), the correction is
\[
 I_s-D(U\Vert\nu)=
 \left(\frac{\gamma^{2B}(\kappa^B-\gamma^{2B})}{2(K!)^2}+o(1)\right)
 h^{-2K(B-1)} .
\]
If its coefficient is zero the assertion is a little-oh bound, not an equivalence. For \(s=B-1\) the surcharge is \(B\kappa h^{-K}\) times the leading output divergence. In particular deterministic half sizes give \(K=2,\gamma=-1,\kappa=1\) and the surcharge \(B/(4h^{2B})\); the size-only correction for that deterministic experiment is exactly zero.

## An entropy projection lemma with a second scale

Use \(A\) for conditional expectation onto the XOR \(W\), and \(R_s\) for the orthogonal projection onto conditional Hoeffding terms involving at most \(s\) layers given all sizes (including the size-only term). The admissible protected densities \(1+g\) satisfy \(R_s g=0\). Put \(L=d\nu/dU\) and \(f=1/L(W)-1\), so \(A g=f\) is the desired marginal constraint. The unprotected optimal density is \(1+f\), and its cost is \(D(U\Vert\nu)\).

On centered functions of \(W\), \(T=A R_s A\) has \(L^2\) and sup norms \(o(1)\) by the [conditional round-trip estimates](https://github.com/eliottcassidy2000/math/commit/f3ba2281d6804809ac2cae191d65b1dc07dce0ae): \(R_s\) is a fixed finite linear combination of those conditional expectations (not only when \(s=B-1\)). The even stronger pointwise \(\|f\|_\infty=o(1)\) is also provided by the conditional-size Fourier bound. Thus \(v=(I-T)^{-1}f,\ g=(I-R_s)v\) gives a positive density for large \(h\), with \(Ag=f,\ R_sg=0\). Since
\[
 \|g-f\|_2^2
   =\langle f,T(I-T)^{-1}f\rangle
   =(1+o(1))\,\|R_s f\|_2^2,
\]
Taylor expansion of the extra KL relative to \(1+f\) gives an upper bound \((1/2+o(1))\|R_sf\|_2^2\). Indeed \(g\) and \(f\) are uniformly small, and the linear term has mean zero under the reference law.

For the matching lower bound, no boundedness assumption on a competing density is needed. Use \(H=-R_sf\) in the entropy variational inequality relative to the law with density \(1+f\). Every protected competitor has expectation zero of \(H\). Under the reference law its mean is \(-\|R_sf\|_2^2\), its second moment is \((1+o(1))\|R_sf\|_2^2\), and \(H=o(1)\) uniformly. Hence the log moment of \(e^H\) under that reference is \(-(1/2+o(1))\|R_sf\|_2^2\). Finally the KL chain rule adds back the exact unprotected output divergence on either side. If \(R_s f=0\) it adds no surcharge. These arguments apply to any centered, uniformly small output correction in place of \(f\), not merely exact uniformization. For example, the [entropy–accuracy frontier](riemann_hamilton_xor_entropy_accuracy_frontier_20261210.md) has the same leading cost even with all proper-layer views protected: take its bounded clipped output correction and use \(\|R_s f\|_2^2=o(\|f\|_2^2)\).

## Which mode leaks to an observer?

Write \(S_j(W)=\sum_{|J|=j}\chi_J(W)\); Fourier degrees are folded by the known parity. For fixed \(j\), write \(m_j=\mathbb E\lambda_j(N_i)^2=O(h^{-j})\). If an observer sees a set \(S\) of \(t\) layers and all sizes, its conditional expectation of \(S_j(W)\) is \(S_j(W_S)\prod_{i\notin S}\lambda_j(N_i)\), where \(W_S\) is the visible XOR. Thus the squared norm is exactly
\[
 \|E_S S_j\|_2^2
   =m_j^{B-t}\binom hj
        \sum_{d=0}^j\binom jd\binom{h-j}d\,\bar\lambda_{2d}^{\,t}.
\]
Indeed two \(j\)-subsets at exchange distance \(d\) have symmetric difference of size \(2d\). If \(t\ge2\) and \(j\) is fixed, the sum is \(1+O_j(h^{1-t})\), since \(\bar\lambda_{2d}=O_j(h^{-d})\). For \(t=1\) the conditional expectation of a symmetric word statistic given one mask and all sizes only depends on those sizes, by coordinate symmetry. In particular for \(t=0,1\), the norm for \(S_j\) equals \(\binom hj^2m_j^B\). For \(j=K\), taking the orthogonal Hoeffding differences through level \(s\ge2\) therefore gives
\[
       \|R_s S_K\|_2^2\sim
       \binom Bs\,\frac{\kappa^{B-s}}{K!}\,h^{-K(B-s-1)} .
\]
All smaller sets of visible layers are lower order. The same computation gives an \(O_j(h^{-j(B-s-1)})\) bound for any fixed positive \(j\).

To justify using only this degree in \(R_sf\), expand \(f=-(L-1)+(L-1)^2/L\). The [near-half Fourier tails](https://github.com/eliottcassidy2000/math/commit/f252b436011a608847a147825b979f355b239a36) allow truncation of \(L-1\) at an arbitrarily large fixed degree with arbitrarily small polynomial-order uniform error. Explicitly below a small fixed fraction of \(h\), the absolute sum at degree \(j\) is bounded by \((C(j/h)^{B/2-1})^j\); split at \(\sqrt h\) and choose the fixed cutoff large, with exponential decay in the remaining middle range. Low degrees below \(K\) vanish. For every fixed \(j\), \(\|S_j\|_{L^4(U)}=O_j(h^{j/2})\): in its fourth moment each site must occur an even number of times and the union has at most \(2j\) sites for large \(h\). Hence \(\|(L-1)^2/L\|_2=O(h^{-K(B-1)})\). This is \(o(h^{-K(2B-s-1)/2})\) for \(s\ge2\). The visible norm bound above suppresses every fixed Fourier degree \(j>K\) beyond the leading projected term \(-\bar\lambda_K^B R_s S_K\). Combining the leading norm with the entropy lemma proves the first formula.

For \(s=0,1\), \(R_s f=E[f\mid N_1,\ldots,N_B]\) exactly by the same symmetry. If \(L_N\) is the conditional XOR likelihood, then \(R_0 f=\mathbb E_U[(L_N-L)f]\), because \(\mathbb E_{\nu}f=0\). The contribution of \((L-1)^2/L\) is \(o(h^{-K(B-1)})\), since \(\|L_N-L\|_\infty=o(1)\) uniformly. In the linear part use Fourier orthogonality. Its leading term is
\[
 -\binom hK\bar\lambda_K^B
 \left(\prod_i\lambda_K(N_i)-\bar\lambda_K^B\right),
\]
and fixed higher modes and the uniform tail are lower order. Its variance gives the second formula, including the centering term \(\gamma^{2B}\) inside the brackets. This is why the size-only error is not obtained by naively setting \(s=0\) in the other coefficient.

## Example and finite check

For a five-point example of [randomized integer size filters](https://github.com/eliottcassidy2000/math/commit/b9bce3791868e05c712a63ab1870c35c40b8119a), take radii \(0,1,2\) in standardized coordinates and absolute-radius weights \((1-1/h)/2,\ 1/3+2/(3h),\ (1-1/h)/6\), splitting each nonzero weight evenly across its two signs. When \(h=4m^2\) with \(m\) even, this is an integer same-parity menu; its limiting degree-six values are \(-15,16,-11\). Therefore \(\gamma=-4\) and \(\kappa=218\). Protecting every proper view now pays relative surcharge \(218B/h^6\), not \(B/h^2\). Check the finite coefficient formula using exact integer Krawtchouk numerators at \(h=64,256,1024,4096\), with \(B=3,4\) and the stated finite filter weights. At \(h=4096\), \(h^3\bar\lambda_6=-4.009782\), \(h^6m_6=219.170382\), and the two squared proper-projection norms of \(S_6\) are \(0.909870,1.213160\), approaching \(3\cdot218/720,4\cdot218/720\). One can reproduce the finite norms by summing the displayed conditional norms with coefficients \((-1)^{B-1-t}\binom Bt\) for \(t=0,\ldots,B-1\). The numerical checks are not used in the proof.
