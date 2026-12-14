# Joint uniform-driver reset is a one-rail clock plus one independent wait

Choose each driver independently and uniformly from \(\{0,\ldots,C\}\), \(C\ge1\). Start with every integer in \([a,a+n]\subseteq[0,C]\), \(n\ge1\), and track the two initial parity rails separately. Put \(Q=C+1\). Let \(T_k\) be the single-rail time for width \(2k\), with \(T_0=0\), as in the [uniform width-chain result](https://github.com/eliottcassidy2000/math/commit/8e7853bf8cfd312dc0c322afa84d50b2df4be473). Then the time \(J_n\) for both rails to be singletons satisfies **exactly**
\[
J_{2k+1}\ \stackrel d=\ T_k+G_2,\qquad
J_{2k}\ \stackrel d=\ \tfrac12\text{-mixture}(T_{k-1},T_k)+G_2,
\qquad G_2\sim\operatorname{Geom}(2/Q),
\]
where sums on the right are independent and the geometric variable counts trials including success. Use the formulas only for \(n\ge2\); width 1 is already reset and gives \(J_1=0\). In particular the two-rail mean coefficient tends to \(\tau_\infty+1/2\), about \(2.3362\), not twice the one-rail coefficient. The independence concerns this distributional decomposition, not the two physical rails.

## Why the negative information is worth one half-geometric wait

The combined image is an integer interval throughout: consecutive heights either coincide or map to consecutive heights. At each time the two original rails are exactly the two **current** parity slices, possibly exchanged, since every fold changes all input parities by the same driver parity. The whole interval width never increases. If an interior driver has relative position \(j\) in integer width \(n\), the next width is \(\max(j,n-j)\); exterior drivers preserve it. Thus any run from \(n\ge2\) passes through width 2 before width 1, and while the width exceeds 2 neither rail is a singleton. Let \(H\) be the time it first reaches width 2. Then exactly one rail is already a singleton, and the other waits until the unique current center is sampled. Its remaining time \(G\) is an independent \(\operatorname{Geom}(1/Q)\), since the hazard is \(1/Q\) each step regardless of the location of the two surviving heights. In particular \(J_n=H+G\).

Choose an initial rail by an independent fair coin. Conditionally on the whole path, its completion time is \(H\) or \(H+G\) with equal probabilities. Therefore as generating functions,
\[
\mathcal T(z)=\mathcal H(z)(1+\mathcal G(z))/2,\qquad
\mathcal J(z)=\mathcal H(z)\mathcal G(z).
\]
If \(p=1/Q\), then \(\mathcal G(z)=pz/[1-(1-p)z]\), and \(2\mathcal G/(1+\mathcal G)=2pz/[1-(1-2p)z]\), exactly the pgf of \(G_2\). This proves the independent convolution representation. The widths of the two initial rails are \(2k,2k\) at odd width \(2k+1\), and \(2k-2,2k\) at even width \(2k\), giving the stated laws.

## A common scale limit with an explicit error

The one-rail chain can be sampled by a strictly decreasing jump chain on \(j>0\) with transition probabilities independent of \(C\), and independent holding times of parameter \((2j-1)/Q\) given that chain. In the scaling \(T_k/Q\), replace those holding times by exponentials of rate \(2j-1\); denote the resulting sum by \(S_k\). For mean-1 exponential \(E\), couple a geometric with parameter \(x=(2j-1)/Q\) by \(\lceil E/[-\log(1-x)]\rceil\). Its difference after dividing by \(Q\) from \(E/(2j-1)\) is at most \((1+E)/Q\), since \(0\le1/x-1/[-\log(1-x)]\le1\). At any jump at state \(j\ge2\), its width index falls by at least \(j/4\) with probability at least \(1/2\) (look at the middle half of the interior drivers). Thus the expected number of visited states is \(O(\log(k+1))\). The 1-Wasserstein distance, the smallest achievable mean absolute difference over couplings, is
\[
W_1(T_k/Q,S_k)=O(\log(k+1)/Q).
\]
The laws \(S_k\) increase stochastically in \(k\): for the discrete model use nested intervals of one parity driven by the same word, then send \(C\) to infinity with the two widths fixed. Their means are \(\tau_k\), bounded and increasing, so their quantile coupling converges to an integrable \(S_\infty\), with \(W_1(S_k,S_\infty)=\tau_\infty-\tau_k\le2/(k+1)\). Consequently, for any widths tending to infinity within the cap, the one-rail rescaled time tends to \(S_\infty\) and the joint rescaled time tends to \(S_\infty+\operatorname{Exp}(2)\) independently. For the joint clock one may use the smaller rail size index in the displayed error bounds.

The [adjacent two-driver two-rail calculation](https://github.com/eliottcassidy2000/math/commit/f66e711fc6eaa1d5b9d47f8f2aba102e0ed8e5ba) has a different scale and mechanism; the [bounded-driver reset](https://github.com/eliottcassidy2000/math/commit/02a185ea13da9ec76f3b5d90a90f6690acc79f5a) supplied the width invariant; [mixed-edit edge queries](https://github.com/eliottcassidy2000/math/commit/aa01f77d333aa21bc9aadd3cc7230d2b37f8658f) suggested using a marked stopping event before pricing the final unresolved bit. These are model connections, not evidence of iid prime-gap drivers.
