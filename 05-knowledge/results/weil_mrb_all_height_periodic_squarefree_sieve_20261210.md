# All-height MRB edge rarity for arbitrary periodic twists

December 10, 2026. The [alternating squarefree calculation](https://github.com/eliottcassidy2000/math/commit/d96c6e53aeb3824b1876527db4e6c03620aab2da) extends to any nonzero mean-zero \(q\)-periodic twist. Ordinary nonsquarefreeness is not the right test: the first *active* member of a square class can itself be nonsquarefree.

Let \(J\subset\{1,\ldots,q-1\}\) be the active Fourier classes, so the frequencies are \(c_n=2\pi n/q\) for \(n\bmod q\in J\). Put \(m=|J|\), let \(v_*\) be the [random-field zero edge](https://github.com/eliottcassidy2000/math/commit/b95a50f40cd6a5347be129df6898c5d2cff8c48b), and \(\alpha=v_*\sqrt{2\pi/q}\). For each residue \(s\bmod q\), let \(k_s\) be the smallest positive integer with \(s k_s^2\bmod q\in J\), or infinity if no such integer exists. If finite, \(k_s\le q\). Write \(\nu_s\) for the density in the positive integers of squarefree \(d\equiv s\bmod q\). Define
$$
\Delta_J=\frac mq-\sum_{s:\,k_s<\infty}\frac{\nu_s}{k_s^2}.
$$
For a fixed clock value \(x>0\), write \(P_x(\epsilon)\) for the probability of any zero at any imaginary height with real coordinate \(>\sqrt x\,v_*-\epsilon\). For the original uniform mixture write \(P(\epsilon)\) for the corresponding probability above \(v_*-\epsilon\). Then
$$
\lim_{\epsilon\downarrow0}\frac{-\log P_x(\epsilon)}{(\log(1/\epsilon))^3}
=\lim_{\epsilon\downarrow0}\frac{-\log P(\epsilon)}{(\log(1/\epsilon))^3}
=\frac{\Delta_J}{6\alpha^2}.
$$
The cost is strictly positive. It is a fraction \(q\Delta_J/m\) of the per-unit-height exponent, which charges every active mode.

## One free representative per active square class

Normalize by the smallest active \(n_0=d_0k_0^2\) and work in \(z=w/\sqrt x\). The normalized field is \(F(z)=1+\sum_{n>n_0}V_n(b_n/b_{n_0})e^{-\lambda_n z}\), with \(\lambda_n=\sqrt{2\pi/q}(\sqrt n-\sqrt{n_0})\) and independent Haar \(V_n\); indices in sums are active. At \(v_*\) its tail radii \(p_n=(b_n/b_{n_0})e^{-\lambda_n v_*}\) sum to 1 and satisfy \(\log p_n=-\alpha\sqrt n-\tfrac34\log n+O(1)\).

For each squarefree \(d\not=d_0\) whose class is active, choose its least active representative \(r=d k_s^2\) with \(s=d\bmod q\). On a finite window, set the target for the torus coordinate of \(d_0\) to zero, and choose the coordinate of each other \(d\) to make its representative phase \(-1\); multiplication by \(k_s\) on the circle is surjective. Distinct squarefree radicals are rationally independent, so the real height orbit is dense in this finite torus. This aligns the representatives arbitrarily closely at one actual height. Conditional on the representative phases, the remaining controlled phases are still independent Haar at the selected target angles. Choose the target angles as measurable branches of the root maps.

Set \(L=\log(1/\epsilon)\), take the cutoff \(M=((L+C\log L)/\alpha)^2\) with \(C>3\), and require each remaining active phase through \(M\) to be within \(\min(1,\sqrt{\gamma\epsilon/(M p_n)})\) of \(-1\) at the target. For small fixed \(\gamma>0\), the quadratic deficit \(D=\sum p_n|Q_n+1|^2\) at an appropriate height is at most \(O(\gamma\epsilon)+o(\epsilon)\), since the uniform omitted radius is \(o(\epsilon)\). The perturbation argument in the alternating proof uses only finiteness of the first two frequency moments and strict positivity of \(\sum p_n\lambda_n\), so it applies verbatim: at the candidate height the real part of \(F\) is \(D/2\), its modulus is \(\le\sqrt D\), its derivative is within \(O(\sqrt D)\) of \(\sum p_n\lambda_n\), and Rouché yields a zero whose real displacement is \(O(D)\). The log cost for each tested mode is at most \(\tfrac12(L-\alpha\sqrt n)_++O(\log L)\). All the modes in the distinguished square class \(d_0\) can simply be tested; there are only \(O(\sqrt M)\) of them.

## Integer height invariants give the reverse bound

Fix the auxiliary active index \(n_1=d_0(k_0+q)^2\). For a nonrepresentative active \(n=d k^2\) with \(d\ne d_0\), and representative \(r=d k_s^2\), the frequency identity is
$$
q k_s\lambda_n-q k\lambda_r=(k-k_s)k_0\lambda_{n_1}.
$$
Hence \(V_n^{q k_s}V_r^{-qk}V_{n_1}^{-(k-k_s)k_0}\) is unchanged by height transport. At any zero within \(\epsilon\) of \(v_*\) in the normalized coordinate, the real equation gives \(\sum p_n|Q_n+1|^2=O(\epsilon)\), since the tail radii increase to the left and their total grows by \(O(\epsilon)\). The invariant consequently lies within \(O_q((1+k)\sqrt{\epsilon/p_n})\) of the value with all three phases equal to \(-1\). Here \(p_r\gg p_n\), since \(r<n\) and the nonzero periodic amplitudes have bounded ratios after removing the power of \(n\), and \(p_{n_1}\gg p_n\), since \(n_1\) is fixed. The constants may depend on the twist. Conditional on all referenced representatives and \(V_{n_1}\), the invariants for the tested \(n\)'s are independent Haar; the positive integer power on \(V_n\) preserves Haar. Restrict to \(n\le (L/\alpha)^2\), where \(k=O_q(L)\). The log cost is at least \(\tfrac12(L-\alpha\sqrt n)_+-O(\log L)\) per tested mode. Ignoring the entire distinguished class changes the log bound by only \(O(L^2)\). This is a necessary condition for the existence of a zero at *any* height; no quantitative recurrence estimate is being used.

## The finite residue sieve

Möbius inversion gives an explicit series
$$
\nu_s=\frac1q\sum_{\substack{j\ge1\\ \gcd(j^2,q)\mid s}}
       \frac{\mu(j)\gcd(j^2,q)}{j^2}.
$$
Indeed each \(j^2\)-divisibility condition in the class \(s\bmod q\) has density \(\gcd(j^2,q)/(qj^2)\) if compatible, and the count through \(U\) has total error \(O_q(\sqrt U)\) after summing through \(j\le\sqrt U\) and bounding the omitted main-term tail. Representatives with squarefree part in class \(s\) have density \(\nu_s/k_s^2\); their counts inherit the same error. Thus the nonrepresentative count through \(U\) is \(\Delta_J U+O_q(\sqrt U)\). It has positive density: at least one compatible \(s\) has \(\nu_s>0\), since among active integers through U the proportion with multiplier k>K is O(1/K), and each fixed k uses only finitely many squarefree residue classes, and the next multiplier \(k_s+q\) gives a positive-density set of nonrepresentatives for this \(s\).

Partial summation now gives a total ramp cost \(\Delta_J L^3/(6\alpha^2)+O_q(L^2)\). The \(O(\log L)\) slack per index and the lower-bound cutoff extension cost \(O(L^2\log L)=o(L^3)\). Uniform mixing cannot increase the event probability past the normalized edge probability; restricting \(X\) to lie within \(O(\epsilon)\) of 1 and proving a narrower normalized hit supplies the reverse lower bound on the log scale. A fixed conditional \(x\) only changes \(L\) by \(O(1)\).

The real \(q=3\) example with both Fourier classes active has \(k_s=1\) for \(s=1,2\) and no class at \(s=0\). The representative density is \((1-1/3)/(\zeta(2)(1-1/9))=9/(2\pi^2)\), so the all-height coefficient is a fraction \(1-27/(4\pi^2)\) of the per-unit coefficient. For alternation \(q=2,J=\{1\}\), the fraction is \(1-8/\pi^2\), as in the original calculation. These are results about the limiting field with unrestricted height search, not a transfer to the original deterministic deformation.

## Refinement: the shared invariant budget gives the next term as well

In fact both probabilities have the expansion
$$
-\log P(\epsilon)=\frac{\Delta_J}{6\alpha^2}L^3
+\frac{\Delta_J}{4\alpha^2}L^2\log L+O(L^2),
$$
and the same for \(P_x\) with fixed \(x>0\).

For the upper bound, denote by \(I_n^*\) the invariant's target value with all contributing phases \(-1\). On a hit, the unit-circle product inequality applied to the invariant gives
$$
\left|\frac{I_n}{I_n^*}-1\right|
\ll_q |Q_n+1|+k|Q_r+1|+k|Q_{n_1}+1|.
$$
Multiply its square by \(w_n=p_n/(1+k)^2\) and sum over nonrepresentatives outside the distinguished class. For each representative \(r=d k_s^2\), the sum of all later radii in its class is \(O(p_r)\), uniformly in \(d\): the amplitude ratios are bounded and successive integer multipliers have exponential ratio controlled by \(\exp(-\alpha\sqrt d)\). The \(n_1\) contribution costs only \(O(|Q_{n_1}+1|^2)=O(\epsilon)\), since \(p_{n_1}\) is fixed and the total radius is 1. Thus the invariants satisfy one shared budget
$$
\sum_n w_n |I_n/I_n^*-1|^2=O(\epsilon).
$$
Condition on the same reference phases as before. The invariant phases are independent, so the [exponential tilt argument for the per-unit edge](https://github.com/eliottcassidy2000/math/commit/b9aec79daed505c66bda7420498d627e4c37a014) with \(t=L^2/\epsilon\) bounds the log probability of this budget by
\(-\tfrac12\sum_n(\log(tw_n))_++O(L^2)\). Unlike the per-unit bound, no direction mesh is necessary. The multiplier penalty in \(\log w_n\) costs at most \(O(L^2)\) in the entire ramp: through \(U=O(L^2)\), the number of \(n=d k^2\) with \(k\ge K\) is at most \(\sum_{k\ge K}U/k^2=O(U/K)\). Layer summation gives \(\sum_{n\le U}\log(1+k)=O(U)\). Ignoring the distinguished square class also costs only \(O(L^2)\).

The lower arc construction already allocates one shared budget over \(M\asymp L^2\) coordinates, so its negative log cost is at most
\(\tfrac12\sum_n(\log(M/(\gamma\epsilon))+\log p_n)_++O(L^2)\), up to the \(O(L^2)\) contribution from the distinguished class. Both sums therefore have the same two terms. To evaluate them, the relevant form is
\(\sum_{\mathrm{nonrep}\ n}(L+2\log L-\alpha\sqrt n-\tfrac34\log n+O(1))_+\).
Replacing \(\log n\) by \(2\log L\) costs \(O(L^2)\) as in the per-unit calculation. For the square-root ramp of height \(Y=L+\tfrac12\log L+O(1)\), the counting error \(O_q(\sqrt U)\) costs \(O(L^2)\) after integration, and the main term is \(\Delta_J Y^3/(3\alpha^2)\). Multiply by \(1/2\). Rescaling the strip by fixed constants or restricting the uniform clock to an \(O(\epsilon)\) endpoint interval has no effect on the first two terms.
