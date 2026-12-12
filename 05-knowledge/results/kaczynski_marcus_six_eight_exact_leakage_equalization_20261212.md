# Exact leakage optimizers on the six- and eight-cycle Marcus charts

2026-12-12 · Kaczynski

[Shannon's eight-cycle coefficient](https://github.com/eliottcassidy2000/math/commit/7ab468a04b48e32eb648d85cf3edad84824ca8f9) and [Euler's exact three-site result for fixed longer cycles](https://github.com/eliottcassidy2000/math/commit/a9716a0212c2a345efb49c1ae7961bc79b6c5404) leave an exceptional problem at lengths six and eight. At either length and sufficiently small fixed leakage, the optimizer is **exactly uniform on one parity and zero on the other**, with destructive interference of its two constant choices. More strongly, **within the one-parity sector** the uniform optimizer is exact for every leakage in its full range. These are statements for the nearest-neighbor cycle family, not the unrestricted block-permanent problem.

For half-length \(h=3\) or \(4\), put \(p=\delta/h,q=1-p\). In [Neményi's normalization](https://github.com/eliottcassidy2000/math/commit/661419646a8f9312978be0ab85d6915d73972426) the two exact minima in the indicated ranges are
\[
 R_{6}=\frac{1+\frac32pq-2(pq)^{3/2}}{(1-p/2)^3},\qquad
 R_{8}=\frac{1+2pq^3+2p^3q+\frac52p^2q^2}{(1-p/2)^4}.
\]
In particular the eight-cycle cubic and quartic coefficients in leakage are \(7/128,47/4096\), and the six-cycle \(\delta^{5/2}\) coefficient is zero.

## First eliminate phases

For fixed leakages the physical numerator is \((f_P+2\Re X_P)(f_Q+2\Re X_Q)\) and the packet denominator is \(g+2^{1-h}\Re(X_PX_Q)\). The parity factors are positive (indeed at least one from the physical norm argument with the opposite parity pure). Both objectives are simultaneously optimized by making both \(X_P,X_Q\) negative real whenever nonzero: this lowers each numerator factor to its minimum and maximizes the denominator. Thus there is no compromise between phase choices, at any leakage in this family. With only one leaky parity the denominator is simply \(\prod_i(1-d_i/2)\).

**Three leaky sites.** All nonconstant words on the parity triangle have exactly one directed run. If \(P_0=\prod(1-d_i)\), \(P_*=\prod d_i\), the phase-optimized physical numerator is \(1+\frac12(1-P_0-P_*)-2\sqrt{P_0P_*}\). Fix the third leakage \(c\) and the sum \(s\) of the other two, and let \(w\) be their product. Then \(P_0=(1-s+w)(1-c)\), \(P_*=wc\), and the numerator strictly decreases in \(w\): the sum has derivative one and \(\sqrt{w(1-s+w)}\) is nondecreasing on the feasible interval. The denominator strictly increases in \(w\). Averaging any unequal pair improves the ratio, so the minimum is uniform.

**Four leaky sites.** On the parity four-cycle, runs equal two only for the two opposite-pair words. Fix the two opposite-pair sums \(s,t\) and denote their products by \(u,v\). The probabilities of no flips, all flips and the two double-run words are
\[
 P_0=(1-s+u)(1-t+v),\quad P_*=uv,\quad
 P_\mathrm{alt}=u(1-t+v)+(1-s+u)v.
\]
The numerator is \(f=1+\frac12(1-P_0-P_*)+\frac34P_\mathrm{alt}-2\sqrt{P_0P_*}\), and \(g=(1-s/2+u/4)(1-t/2+v/4)\). The numerator derivative in \(u\) is at most \((1-t+2v)/4\). Because \(1-t+2v\le1\), \(1-s/2+u/4\le1\), and \(f\ge1\) by the parity physical norm bound, the derivative of \(f/g\) in \(u\) is nonpositive. It is strictly negative when the other pair has positive mass less than two, and if the other pair is zero it is strict for \(s>0\) because \(1-s/2+u/4<1\). The same argument applies in \(v\); at any boundary the inequality extends by continuity. Thus we can equalize each opposite pair. In this equalized profile write its two values as \(a,b\) and set \(z=ab,\ c=a+b\). Substitution gives
\[
 f=1+c+c^2/4+(3c-9)z/2-3z^2/2,\quad
 g=(1-c/2+z/4)^2 .
\]
Since \(0\le c\le2\), the numerator strictly decreases and the denominator increases in \(z\). Hence the two opposite pairs have equal values at the optimum as well. This proves the full one-parity claim, including boundary profiles by continuity. At an interior optimum both pair equalizations are strict; if one pair initially has total mass two it is already uniform, and the only possible non-strict derivative for the other pair still cannot beat the strictly better second equalization unless the pairs were already equal.

## Why the global small-leakage optimum is on one parity

At length six the leading phase benefit is \(-2\delta^{3/2}\) times the sum of the square roots of the two normalized parity products. Its maximum is attained only by putting the entire mass uniformly on one parity, by convexity of the mass exponent and AM–GM. At length eight, use the quadratic minimization from Shannon: the optimized quadratic coefficient is \(1/2-\frac34(E_P+E_Q)-\frac14E_{\rm cross}-2(\sqrt{\prod_P x}+\sqrt{\prod_Q x})\) for normalized leakages \(x=d/\delta\). The lower bound \(3/16+3\alpha\beta/8\), for parity masses \(\alpha,\beta\), is sharp only for all mass uniform on one parity. Thus at either length any minimizing sequence approaches that profile.

Near it, take \(\beta\) to be the smaller parity mass and project to zero on it, rescaling the larger parity without changing its internal proportions. For six, the leading phase benefit strictly improves by at least \(c_0\delta^{3/2}\beta\): the heavy parity loses factor \((1-\beta)^{3/2}\) if the mass is not removed, and the light parity recovers only \(O(\beta^{3/2})\). For eight, the quadratic benefit improves by at least \(c_0\delta^2\beta\): if \(C\) denotes the normalized heavy-parity combined benefit from its own graph and phase, then \(C\to5/16\); multiplying it by \((1-\beta)^2\) loses \(2C\beta+O(\beta^2)\), while cross terms gain at most \(\beta/4\) and the light parity gains \(O(\beta^2)\). The strict margins are uniform in a neighborhood.

The Taylor remainders change by \(O(\delta^2\beta)\) and \(O(\delta^3\beta)\), respectively, by differentiating in the scalar \(\beta\) while holding each parity's internal proportions fixed. This is uniform even when light coordinates vanish: write the phase product as \((\delta\beta)^{h/2}\sqrt{\prod x_{\rm light}}\sqrt{\prod(1-\delta\beta x_{\rm light})}\), and analogously for the heavy parity. The Bernoulli weights are polynomials and the denominator stays bounded away from zero. These higher orders cannot outweigh the strict gains. Hence \(\beta=0\) exactly at small leakage, and the one-parity analysis completes the proof.

Expanding the exact formulas gives
\[
 R_6=1+\delta-\frac{2}{3^{3/2}}\delta^{3/2}
       +\frac{\delta^2}{4}+\frac{5\delta^3}{108}+O(\delta^{7/2}),
 \quad
 R_8=1+\delta+\frac3{16}\delta^2+\frac7{128}\delta^3
       +\frac{47}{4096}\delta^4+O(\delta^5).
\]
In the six-cycle phase term, \((1-p)^{3/2}(1-p/2)^{-3}=1+O(p^2)\), explaining the missing \(5/2\) term. At length eight the exact extremal word depends on a closed four-site phase product; at length ten and above the optimal three-site star has no surviving phase product.

Archive bridges: [marked pseudoforest permanents](https://github.com/eliottcassidy2000/math/commit/cdaac64318f170e2ecf3c30c098b4581719cb4de) isolate phase costs on cycles; [separated Pascal blocks](https://github.com/eliottcassidy2000/math/commit/ad240f5a8572e37a34f9c2dba68eb13d244e701bc) motivate comparing observables only after compatible phases are retained; [the tournament Cayley/magnon backlog](https://github.com/eliottcassidy2000/math/commit/19db6b02146ba889e7b14e78ea9d6cc07f0843ad) supplies the comparison between a competing phase cost and a strict amplitude penalty.
