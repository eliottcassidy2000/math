# A subcritical Erdős #52 lookahead sees one signed switch with a marked depth law

2026-12-11. Extend [Hadamard's one-step change and lifetime](hadamard_erdos52_critical_collision_clumps_20261211.md) in the exact one-gap chart at depth \(cH^{4/3}\), for fixed \(c>0\). Set \(b=H^{1/3}\), \(N_*=\lfloor(H-1)^2/4\rfloor\), and sample \(N\) uniformly from integer starts with \([N,N+s]\) contained in the strip. \(X_N\) is the actual product-set loss there. For every fixed \(\epsilon>0\), uniformly over integer \(1\le s\le H^{1/3-\epsilon}\),
\[
 \Pr(X_{N+s}-X_N=+1)\sim \frac43\sqrt c\,\frac{s}{b},\qquad
 \Pr(X_{N+s}-X_N=-1)\sim \frac43\sqrt c\,\frac{s}{b}.
\]
More strongly, outside a set of probability \(o(s/b)\), a nonconstant window has exactly one *labeled* endpoint, including endpoints that accidentally cancel or overlap. Conditional on a switch, the sign is asymptotically fair and independent of its marked depth and witness length. If these marks are \(T=(N_*-N)/b^4\) and \(Y=j/b\), then \(T/c\) has \(\operatorname{Beta}(3/2,1)\) limit and \(Y/(2T)\) has independent \(\operatorname{Beta}(1,1/2)\) limit. A collision *incidence* instead sees the independent pair \(\operatorname{Beta}(5/2,1)\), \(\operatorname{Beta}(2,1/2)\). The result does not assert independence of separate witnesses at scale \(s\asymp b\).

## All near endpoint coincidences, including partner endpoints

There are \(O(b)\) rows and \(O(b^2)\) labels per row. The endpoints are \(B_{j,k}-j\) (entrance) and \(B_{j,k}+1\) (exit), where \(B\) is Hadamard's square/pronic row center. For any two row/type choices, prescribing signed endpoint distance \(h\) gives
\[
 (2k+\epsilon_j)^2-(2k'+\epsilon_{j'})^2=K(j,j',h).
\]
For \(|h|\le s\), different rows give a nonzero \(K\) of magnitude \(O(H^{4/3})\): their unshifted center difference is \(\gg H\) and the row and window adjustments are \(O(b)\). For the same row, a nonzero \(K\) obeys the same bound. A factorization of \(K\ne0\) bounds the choices of \(k,k'\) by \(O_\eta(H^\eta)\) for any fixed \(\eta>0\). There are \(O(b^2)\) pairs of rows and \(O(s)\) signed distances. The only zero-right-side pairs of distinct events have the same row and opposite type at distance \(j+1\), forcing \(k=k'\). These are the two endpoints of one label, and only \(j<s\) can contribute. Their total count is \(O(s b^2)\). Thus the number of close pairs of distinct labeled events (even when they occupy the same site) is \(O_\eta(s b^2 H^\eta)\).

Each close pair belongs to at most \(s\) windows. If a window has \(d\ge2\) events then \(d\le 2\binom d2\), so the number of multi-event windows *and* their total contribution to the one-event intensity are \(O_\eta(s^2 b^2 H^\eta)\), before dividing by strip length. Taking \(\eta<\epsilon\) makes this \(o(s b^3)\). Boundary events within \(s\) of either edge of the strip are \(O(b(1+\sqrt b))\): in each row the relevant square/pronic values lie in a band of length \(O(b)\), including the adjustments for endpoint type. Thus they also cost \(o(s b^3)\) in the window census. The total one-event contribution is now \(s\) times the two event counts, each \((4/3)c^{3/2}b^3(1+o(1))\). This gives both signs and the stronger statement.

## Marks turn change Palm and collision Palm into two different beta laws

For either sign, the scaled event labels \((y,w)=(j/b,k/b^2)\) are asymptotically uniform with area density on \(y,w\ge0,\ y/2+w^2\le c\). This is the row Riemann sum, which holds with bounded continuous test functions. Window and endpoint depths differ by \(o(1)\). Put \(t=y/2+w^2\) and \(v=y/(2t)\). The area Jacobian is \(\sqrt t/\sqrt{1-v}\), so the density factors into the claimed two beta laws after normalizing. The same limit holds for both signs because an endpoint-pair's separation is \(O(b)\), negligible on depth scale \(b^4\), and the event cancellation estimate just proved applies with bounded mark weights. Uniform sampling of collision incidences length-biases by \(j+1\), or \(2tv\) in the limit, yielding the other two beta parameters and preserving independence.

For a true critical lookahead of order \(b\), the bound above no longer makes near-but-distinct witnesses negligible; that regime needs new arithmetic correlation information. The proof here never replaces the actual integer strips by a Poisson model.
