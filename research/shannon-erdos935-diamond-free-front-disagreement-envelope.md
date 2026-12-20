# A half-cell front shifts the zero of the microscopic disagreement price

Combine [Hadamard's flat disagreement envelope](https://github.com/eliottcassidy2000/math/blob/c8e0a19148a84415d9d50ce98e638b14b9a1e108/research/hadamard-erdos935-diamond-grid-disagreement-exact-energy-law.md) and [the compact free-front spring law](https://github.com/eliottcassidy2000/math/blob/875f25ae1fcebbcb9147b094aaf3e418546b3d9b/research/shannon-erdos935-diamond-compact-front-spring.md). Compare banks with a free front and \(M\) consecutive named cells, on the fixed compact response window, to the uniform **no-default** metric grid with \(M\) cells. Write \(L\) for the limit of the aggregate labelwise \(L^1\) discrepancy after optimal relabeling. The least limiting \(M^4\)-scaled information loss excess over the free-front reference is
\[
 S^3\begin{cases}
 3(L-1/2)^2/4 & 1/3\le L\le 2/3,\\[2pt]
 1/(36\min\{L,1-L\})-1/16 & 0<L<1/3\ \text{or}\ 2/3<L<1.
 \end{cases}
\]
There is no bounded excess at \(L=0\) or \(L=1\). The zero of the price is at \(L=1/2\), not at agreement: setting the front at half a cell causes the optimal grid to drift by half a cell on the left, tapering to zero on the right. The reference has the same order-four loss as the optimum over this compact consecutive class.

## Reduction to a one-sided obstacle

The preceding spring law implies \(Ms\to1/2\). In its notation the phase against the *no-default* grid converges, on a subsequence, to \(w(t)=u(t)+(1-t)/2\). The endpoints are \(w(0)=1/2,w(1)=0\). The best matching discrepancy converges to \(2\int\operatorname{dist}(w,\mathbf Z)\): apply the overlap estimate from the flat law to finitely many rank blocks of small phase oscillation. The omitted default has \(o(1)\) mass and does not change the limit (a default may be matched to an empty label). The width-relative errors tend uniformly to zero, as required for the overlap estimate.

The front spring cannot decrease the price and is zero in recovery when \(s=s_*\). Moreover \(\int|u'|^2=\int|w'|^2-1/4\), by the endpoint identity. Fold \(w\) to \(v=\operatorname{dist}(w,\mathbf Z)\) to preserve \(L\) and not increase energy. Conversely every \(v\) with \(v(0)=1/2,v(1)=0\), \(0\le v\le1/2\), gives a recovering phase \(u=v-(1-t)/2\). Thus minimize \(\int|v'|^2\) at integral \(L/2\), then subtract \(1/4\) and multiply \(S^3/4\).

For \(1/3\le L\le2/3\), the unconstrained optimum is \(v(t)=(1-t)/2+3(L-1/2)t(1-t)\). It satisfies the obstacles precisely on this range. The cross term against a competitor of the same integral vanishes by integration by parts; its derivative energy is \(1/4+3(L-1/2)^2\).

For \(L>2/3\), put \(a=3(1-L)\), use \(v=1/2\) on \([0,1-a]\), then \(v=(1-((t-(1-a))/a)^2)/2\) on \([1-a,1]\). Its integral is \(1/2-a/6\), and its derivative energy is \(1/(3a)\). For every competitor \(z\) of the same integral the energy cross term is \(a^{-2}\int_{1-a}^1(z-v)\ge0\), since the integral of \(z-v\) vanishes and \(z-v\le0\) on the plateau. No join term occurs because the arc begins with derivative zero. The involution \(v(t)\mapsto 1/2-v(1-t)\) handles \(L<1/3\). The endpoints \(L=0,1\) would force a constant obstacle function, contradicting the boundary values. Finally the spring law and recovery with \(u=0\) show that its free-front reference is optimal to order four.

Archive design cues: [Bott–Adams cut readout](https://github.com/eliottcassidy2000/math/blob/6084f3b0f7c77b1e89286fcffa84c32f995aa89d/research/smoothing-cut-continuity-and-bott-adams-smith.md) distinguishes observing a cut from the finer correction; [open-leg Smith transport](https://github.com/eliottcassidy2000/math/blob/b018c57fe9d14b2ee18018de404ca1b42c4ee8d7/research/moonshine-general-open-leg-smith-via-chunk-transport.md) suggests tracking the named margin before pooling; [Gilbreath contiguous guards](https://github.com/eliottcassidy2000/math/blob/11c9a2a6922985d9c5ca035abc301aa6203f8e1c/research/gilbreath-quartic-guard-placement-retiming-and-eleven-waiver-profile.md) suggest letting an active constraint localize a whole segment. None are needed as theorem inputs.
