# Erdős #50: the positive-slope tangent survives a fixed power cutoff

This strengthens the [near-reciprocal star cutoff](../erdos50_star_moore_platonic_20261207/STAR-CUTOFF.md). It is a reduction, not a resolution of [Erdős #50](https://www.erdosproblems.com/50). The prime input is [Guth–Maynard, Corollary 1.3](https://arxiv.org/html/2405.20552v2). For the underlying singular distribution see [Erdős's paper](https://www.renyi.hu/~p_erdos/1938-09.pdf).

Write \(Y=\sum_p B_p a_p\), \(a_p=-\log(1-1/p)\), \(B_p\) independent with mean \(1/p\). Let \(\mu\) be its law and \(\nu_y\) the law restricted to \(p\le y\). The logarithm is a smooth coordinate at any interior positive totient ratio. Suppose the distribution of \(Y\) has a finite derivative \(\lambda>0\) at \(t\). For every \(30/43<\alpha\le1\),
\[
h^{-1}\nu_{h^{-\alpha}}(t+h\,\cdot)\longrightarrow\lambda\,dx
\]
vaguely and uniformly on compact \(\alpha\)-intervals in this range (each fixed compactly supported Lipschitz test). It is essential here that the coefficient is the *same* \(\lambda\): unsigned upper estimates or testing only against mean-zero functions do not give this.

## 1. Discard the real tail, then smooth one prime per star

Fix \(1\le s\le S<43/30\), take \(h=y^{-s}\), \(z=1/h\), \(L=\log y\), and keep a compact Lipschitz probe \(g\) supported in \([-C,C]\). The part of \(Y\) beyond \(z\) has mean \(O(h/\log z)\) by partial summation. Since \(\mu([t-r,t+r])=O(r)\) locally, conditioning that this independent positive tail is at most \(h\) gives the bound \(O(r+h)\) for the law through \(z\). A further conditioning on its displacement \(v\) shows the change to the probe integral is \(O_g(v)\): for \(v\le h\), multiply its Lipschitz change by \(O(h)\) local mass; for \(v>h\), use the \(O(v+h)\) window encompassing both positions. Thus removal of the tail costs \(o(h)\). The head \(\nu_y\) has the same centered mass bound \(O(r+h)\), because the empty-band probability \(P_0=\prod_{y<p\le z}(1-1/p)\sim 1/s\) is bounded away from zero uniformly.

Expand the band by its finite activated subsets. A \(k\)-element subset has weight \(P_0\prod q_p\), with \(q_p=(p-1)^{-1}\), and \(\Lambda=\sum q_p=O_S(1)\). Write \(r=t-x\) for the deficit at head location \(x\). Designate the unique largest displacement \(a\); at a successful star, \(a\gg r/k\) if \(r>(2C+1)h\). Given the other \(k-1\) primes, the pivot displacement lies in an interval of width \(O_g(h)\). Brun–Titchmarsh in a containing prime interval of length comparable to \(hp^2\) gives total pivot relative weight \(O_g(h/(a L))\), using \(|da/dp|=1/[p(p-1)]\); at \(a=O_g(h)\) the same bound follows by counting primes of comparable size. The logarithm of \(hp^2\) is comparable to \(L\) for all band primes. Integrate \(1/r\) dyadically against \(\nu_y\) over \(h\ll r\ll k/y+h\). The centered mass bound gives cost \(O(1+L+\log k)\); the other primes sum to at most \(\Lambda^{k-1}/(k-1)!\). With the factor \(k\) from \(a\gg r/k\), this makes the normalized contribution from \(k>J\) uniformly \(o_J(1)\). At \(r=O(h)\) one can use the centered mass bound directly and sum the factorial weights.

For \(k\le J\), discard \(r\le Kh\) and \(r\ge a_y/2\) for fixed large \(K\). In the first region a successful nonempty star picks only small displacements \(a\le(K+C)h\). Their total relative weight is \(O_K(1/L)\), and the head region has mass \(O_K(h)\). In the second region integrate the pivot bound over \(a_y/2\le r\le J a_y+Ch\), only a bounded number of dyadic intervals. Both errors are \(o(h)\) for fixed \(K,J\); these bounds also cover \(r<0\) near the window. Here \(a_y=-\log(1-1/y)\) denotes the continuous extension.

In the interior discard stars with another displacement \(a'\ge a/K\). Before summing the pivot such a nonpivot must lie in \([r/(2JK),2r]\), of total relative prime weight \(O_J((1+\log K)/L)\). Multiply that small weight by the same pivot bound and integrate as above. For the remaining configurations, with nonpivot sum \(b\), the pivot's required center is \(r-b=r(1+O(J/K))\). The cutoff \(a'<a/K\) on all the other primes can now be replaced by \(a'<r\). To justify the enlargement, classify the new configurations as significant comparables whenever a nonpivot is in \([r/(2JK),2r]\), and bound their pivot weight before smoothing if the pivot is comparable to \(r\). Equivalently, one can first replace the condition by \(a'<r/(2K)\), using the same comparable-prime bound and the admissible pivot \(a=r(1+O(J/K))\); after smoothing, extend the resulting product over nonpivots to \(a'<r\), whose added factors have weight \(O_J((1+\log K)/L)\). This latter order avoids requiring the true pivot bound on configurations with a large nonpivot sum or a negative would-be pivot.

Over the good interval, inverting \(a(p)\) sends bins of displacement length \(\delta h\) to intervals of length \(\asymp \delta hp^2\) at \(p\ge y\). Since \(s\le S<43/30\), \(hp^2\ge p^{2-S}\) with \(2-S>17/30\). Guth–Maynard gives a uniform asymptotic in each fixed mesh bin. If a bin exceeds their upper size \(p^{0.99}\), subdivide it into intervals within their range (choose comparable lengths around \(p^{0.98}\)); this preserves the uniform error. Under the smooth approximation the relative weight density in \(a\) is \(p(a)/\log p(a)\), with \(p(a)=(1-e^{-a})^{-1}\), since \(q_p\,|dp/da|=p\). Thus the pivot test has integral
\[
\frac{h}{r\log(1/r)}\big(\int g+O_{g,J}(\delta+1/K)+o(1)\big).
\]
The error integrates with the same centered mass bound. Let \(y\to\infty\) first, then refine the mesh and enlarge \(K\) for each \(J\), then enlarge \(J\). The remaining unordered subsets of nonpivots can be summed exactly including the empty one. Mertens' theorem evaluates
\[
P_0\prod_{y<p\le z:\ a_p<r}(1+q_p)=\prod_{y<p\le z:\ a_p\ge r}(1-1/p)
=(1+o(1))\frac{L}{\log(1/r)}.
\]
Changing the integration endpoints to \(h\) and \(1/y\) costs \(o(h)\) in the unnormalized probe for the same boundary reasoning. At \(s\) so close to 1 that the interior is empty, its kernel integral is itself \(O_{K,J}(1/L)\). Altogether,
\[
h^{-1}\int g((x-t)/h)d\mu(x)
=P_0 h^{-1}\int g((x-t)/h)d\nu_y(x)
+ \left(\int g\right)\int_h^{1/y}\frac{L}{r(\log(1/r))^2}\,d\nu_y(t-r)+o(1).
\tag{*}
\]
The last integral is notation for integrating over the image of \(x<t\) under \(r=t-x\). Errors are uniform for \(1\le s\le S\).

## 2. Recover the amplitude, rather than only the shape

Testing (*) with \(\int g=0\) shows every subsequential tangent of the heads at those scales is a multiple of Lebesgue measure. In fact set \(F_y(r)=\nu_y([t-r,t))/r\). On any sequence of \(y\to\infty\) and \(s\in[1,S]\), the centered \(O(r+h)\) bound gives vague subsequential compactness, and the resulting flat limits have boundary-free masses on \([-1,0)\). Therefore the rescaled head probe equals \(F_y(h)\int g+o(1)\) uniformly, by contradiction and subsequence extraction. Atoms at endpoints cost \(o(1)\) on this scale by the same argument. Integrating the star term by parts yields
\[
\lambda=\frac{F_y(y^{-s})}{s}+\int_1^s F_y(y^{-u})\,\frac{du}{u^2}+o(1).
\]
Indeed the endpoint contributions are \(O(1/L)\); the derivative of the \(r\)-kernel is \((-1+2/\log(1/r))\) times the kernel divided by \(r\). The constant function \(\lambda\) solves this Volterra equation. Subtracting it gives for the absolute error a bound of the form \(o(1)+S\int_1^s|F_y(y^{-u})-\lambda|du\) uniformly. The elementary Grönwall inequality forces uniform convergence to zero. Replace \(s\) by \(1/\alpha\).

## 3. Marked version: the finite band still has its own law

Condition on \(Y\in t+hI\) for a bounded interval \(I\) of positive length, and keep only selected prime labels with \(y<p\le z\), written \(v=\log p/\log y\in(1,s]\). Then the count vector on disjoint fixed subintervals converges to that for a Poisson point process of intensity \(dv/v\). In particular the chance of an empty **finite band** tends to \(1/s=\alpha\). The infinitely many primes after \(z\) are not asserted to have an empty tail.

For a piecewise constant probability generating function mark \(w(v)\in[0,1]\), insert \(w\) for each selected band prime. The tail comparison remains valid since the corresponding weighted law through \(z\) is dominated by the unweighted one. A finite number of pivot neighborhoods of mark jumps costs \(o(h)\): for fixed \(J,K\) the pivot near a jump implies \(r\) lies within a comparable factor of that jump displacement, and the same dyadic integral over a bounded number of bins is \(O(1/L)\) after normalization. In the remaining good regions the pivot picks up \(w(u)\) and the smaller-displacement nonpivot product becomes \(\exp(\int_u^s w(v)dv/v)\). Use the now-proved \(F_y(y^{-u})\to\lambda\) uniformly. This also justifies integrating over the finitely many smooth pieces by parts; the \(O(1/L)\) boundary terms are unchanged. Dividing by the original landing mass and approximating the interval indicator by Lipschitz tests gives the limit
\[
\frac{1+\int_1^s w(u)\exp(\int_u^s w(v)dv/v)\,du/u}{s}
=\exp\!\left(\int_1^s (w(v)-1)\frac{dv}{v}\right).
\]
Thus the largest removable choices do not create a nonflat tangent hidden from the head. The next obstruction has to act on the retained weighted head itself (or require a method below the short-interval cutoff). No unproved hypothesis on prime spacings is used; the conclusion is conditional only in the sense that it constrains a hypothetical counterexample to #50.

One necessary arithmetic condition at such \(t\): near any bounded \(h\)-window, every atom of the finite head has mass \(o(h)\). An atom labeled by a squarefree product \(D\) of activated primes through \(y\) has mass \(\prod_{p\le y}(1-1/p)/\varphi(D)\) (different subsets have different locations, by the largest prime in their symmetric difference). Hence \(\varphi(D)h\log y\to\infty\) uniformly over the head atoms in those windows. What remains missing is a way to force spikes or deficits there.
