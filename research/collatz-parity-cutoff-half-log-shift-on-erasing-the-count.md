# The Gaussian cutoff moves by half a log when the count is erased

Continue the [count information theorem, notation and estimate (4)](https://github.com/eliottcassidy2000/math/commit/57c0c4bf3c92cae95eaa556ee635a3505e0bacd3), using [Plasma T1(iii)](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p07_machinery/ternary_digits.tex#L634-L656) as a premise. This is a total variation result, not a consequence of a KL bound. Let $P$ be the law of the old odd count $K$ through $s=\lfloor\log_2 M\rfloor$ shortcut Collatz steps from a uniform interval of $M$ consecutive positive starts and the next $r$ parity bits $W$. Let $Q$ use the fair binomial $B$ and an independent fair word. Write $P_m,Q_m$ for their projections retaining the count only modulo $m$ and all of $W$.

Set $\theta=\log_2 3$, $\rho=\theta/2$, $R=\max(1,\sqrt s/m)$. For every fixed $C$ and $|r-\rho s|\le C\sqrt s$,
$$
d_{\rm TV}(P_m,Q_m)=
\Phi\left(\frac{2(r-\rho s-\log_2 R)}{\theta\sqrt s}\right)
+O_C(s^{-1/2})
$$
uniformly in the interval and **all integers** $m\ge1$. Thus for $m=1$ the half-TV location is $\rho s+\frac12\log_2 s+O(1)$, compared with $\rho s+O(1)$ for the full count. The same reasoning puts any fixed quantile $0<a<1$ at $\rho s+(\theta/2)\Phi^{-1}(a)\sqrt s+\log_2 R+O_a(1)$: TV is nondecreasing in word length by projection and the normal density is positive there.

## High counts: sum two bounds before moving the threshold

Write $h=r/\theta$. On $K\ge h$ the joint submeasures of $P,Q$ differ in $\ell^1$ by $O(1/\sqrt s)$. Here is the censored replacement argument in detail. Continue the [artificial-prefix telescope](https://github.com/eliottcassidy2000/math/commit/9e77f8fe20802a456880ad96e0c26ceb955b9f12) to $i=s$; restrict each comparison to the indicated high counts. At prefix length $i$ write $j$ for its count and $d=s-i$. Discard the exponentially unlikely bad length prefixes as there. The replacement costs $O_B(d^{-B})$ using T1 for $\min(d-1,\lfloor s/3\rfloor)$ steps after filling the odd class, with a trivial bound for $d=1$. For $i<s/2$ this suffices. Thereafter:

* For $j+d<h$ neither output contributes.
* For $h-d\le j<h$ the fair prefix mass is $O((d+1)/\sqrt s)$.
* At $j\ge h$, the entire remaining word has error $O(3^{h-j})$ against fair bits in either experiment. Indeed the initial length here is comparable to $2^d3^j$, and after a replacement the child length is at least a constant times half this. Use complete parity blocks. Thus charge the smaller of $O_B(d^{-B})$ and $O(3^{h-j})$.

The fair prefix atoms are $O(1/\sqrt s)$. Summing the last minimum over $j\ge h$ costs $O_B(d^{-B}\log(2+d))$ before multiplying by this atom bound. Sum over $d$ with $B>3$. At $i=s$ the compiled count is binomial and the high conditional comparison again costs $O(3^{h-j})$, summable with the same atom factor. This proves the submeasure estimate.

## Lower bound: a union of possible words within each residue

Let $h_*=h-\log_3 R$. Take the event consisting of the projected supports of all layers $k<h_*$. Its physical mass is at least $\Pr(B<h_*)-O(s^{-2})$ by the [count marginal estimate](https://github.com/eliottcassidy2000/math/commit/9e77f8fe20802a456880ad96e0c26ceb955b9f12) at $r=0$. Its fair mass is at most
$$
\sum_{k<h_*}\Pr(B\equiv k\bmod m)\,4\cdot3^{k-h}
\ll \frac R{\sqrt s}\,3^{h_*-h}=s^{-1/2}
$$
by the physical support bound and the unimodal progression estimate in the count information theorem. Normal approximation gives the desired lower bound.

## Upper bound: the boundary fits inside the unused fair mass

For $R$ bounded by any fixed constant the high comparison suffices, since the threshold moves by only $O(1)$ counts. Otherwise on **each** residue $a$, the target low mass $\Pr(B<h,\ B\equiv a\bmod m)$ is at least $c_C R/\sqrt s$: the interval $[h-2\sqrt s,h-\sqrt s]$ contains at least $\lfloor R\rfloor$ representatives, each with binomial mass $\gg_C1/\sqrt s$.

Retain $h_*+D\le k<h$, with $D$ a sufficiently large constant depending only on $C$. In each layer put $u=k-h_*$ and use the artificial law stopped $d=\lfloor u/2\rfloor$ steps short. By (4) of the [count information theorem](https://github.com/eliottcassidy2000/math/commit/57c0c4bf3c92cae95eaa556ee635a3505e0bacd3) the mass per word divided by $2^{-r}$ is at most
$$
\frac{C_0}{\sqrt s}(d+1)3^{d+h-k}
\le \frac{C_0 R}{\sqrt s}(u+1)3^{-u/2}.
$$
Even summing over all retained layers, the series from $D$ on fits inside the target low mass **of each residue** for large enough $D$.

One needs a localized replacement error here. Restrict to a single layer $k$. At an artificial prefix of length $s-l$, only counts $j\in[k-l,k]$ can reach it. Thus for $l\le s/2$ the total comparison cost is bounded by $O_B((l+1)l^{-B}/\sqrt s)$ by the fair prefix atom bound and T1 as above. For larger $l$ use T1 directly. Summing over $l>d$ costs $O_B((1+d)^{2-B}/\sqrt s+s^{1-B})$ per retained layer. With $B>4$ their summed error is $O(1/\sqrt s)$ since each $d$ occurs at most twice. Exceptional rounding prefixes remain negligible.

Projecting and adding the high comparison, the total positive excess over the fair target is therefore at most the physical mass of $K<h_*+D$ plus $O_C(1/\sqrt s)$. Apply the count marginal estimate, the binomial atom bound for the fixed shift and normal approximation. This proves the upper bound.

The logarithmic shift concerns a future word **without** the complete count. It is not a coupling to an entire old parity word, and says nothing about descent of a prescribed start.
