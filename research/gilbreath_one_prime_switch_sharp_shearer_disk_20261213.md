# A sharp zero-free disk for the one-prime switch failure polynomial

Consider the [one-prime residue graph of independent midpoint switches](https://github.com/eliottcassidy2000/abstract-structures/blob/18c208111a61b60edb0d2d664da6df603530240a/abstract-concepts/erased-switch-one-prime-counting-orientations.md). Let \(U\) be the unmarked residues. Take fair independent switch choices and let \(V\) count vacant residues. Define
\[
 Z(z)=\mathbb E[(1-z)^V]=
 \sum_{I\subseteq U\ \mathrm{independent}}\prod_{v\in I}(-z\,2^{-d(v)}).
\]
Here \(d(v)\) counts every incident distinct-endpoint physical switch, including edges to already marked vertices and multiplicities. The independence graph itself is simple. Same-endpoint switches mark that vertex and otherwise contribute only free random bits. Its real read \(Z(1)\) is the fraction of settings in which every class is hit at this prime, i.e. one-prime failure.

If every unmarked vertex has \(d(v)\ge D\ge3\), then \(Z\) is nonzero throughout the closed disk
\[
 |z|\le R_D=\frac{2^D(D-1)^{D-1}}{D^D}.
\]
The bound is sharp as a uniform radius, even for simple switch graphs in which the unmarked induced graph is a tree and all unmarked degrees are exactly \(D\). In particular \(R_3=32/27\). This is the degree-weighted Shearer tree threshold for this residue model, not a new general independence-polynomial theorem. The standard framework is [Scott and Sokal](https://arxiv.org/abs/cond-mat/0309352); [Anand–Freifeld–Guo–C. Wang–J. Wang](https://arxiv.org/abs/2502.05877) already obtain deterministic approximate counting in the ordinary minimum-degree-three sink-free orientation problem.

## A direct elimination proof, even with marked ports

For \(S\subseteq U\) let \(Z_S\) be the restricted partition function, with the original switch degrees still used in the weights. Write
\[
 r(v,S)=z2^{-d(v)}Z_{S\setminus N[v]}/Z_{S\setminus\{v\}},
 \qquad Z_S/Z_{S\setminus\{v\}}=1-r(v,S).
\]
Order the distinct unmarked neighbors of \(v\) in \(S\) arbitrarily. The first ratio of partition functions telescopes by deleting these neighbors from \(S-v\), so \(r(v,S)\) is \(z2^{-d(v)}\) times a product of inverse terms \(1-r(w,T)\). Each such \(w\) lost at least the switch to \(v\) in the smaller set \(T\).

Use \(x=1/D\). Prove by induction that all partition functions are nonzero, and that the stronger \(|r(v,S)|\le x\) holds whenever \(v\) sees at most \(d(v)-1\) distinct neighbors in \(S\). For such a vertex the inductive bound on every factor gives
\[
 |r(v,S)|\le |z|2^{-d(v)}(1-x)^{-(d(v)-1)}\le x.
\]
The last inequality holds since \(d(v)\ge D\), \(2(1-x)>1\), and equality is calibrated at \(D\) and \(R_D\). For any root, the number of factors is at most \(d(v)\), hence \(|r(v,S)|\le x/(1-x)=1/(D-1)<1\). This closes both parts of the induction. Original physical degree, rather than degree after depletion or after merging parallel switches, is essential.

The zero-free disk gives a length-independent geometric decay rate for the normalized interaction series: if \(n=|U|\), then truncating the Taylor series of \(\log Z\) at order \(K\) and evaluating at 1 gives an additive error at most \(n R_D^{-K}/((K+1)(R_D-1))\). Factor \(Z(z)=\prod_j(1-z/\zeta_j)\), use \(|\zeta_j|\ge R_D\) and sum the tails; \(\log Z(1)\) is real because \(Z(t)>0\) on \([0,1]\). This controls the error once low-order coefficients are available. It does not itself make computing them tractable at unbounded branch degree.

## Sharpness with fully marked boundary

Take a complete rooted \((D-1)\)-ary tree to depth \(h\). Attach distinct marked leaves wherever needed so the physical degree of every unmarked vertex, including root and leaves, is exactly \(D\). For the uniform effective activity \(t/2^D\), the height recursion is
\[
 r_0(t)=t/2^D,\qquad r_{j+1}(t)=(t/2^D)/(1-r_j(t))^{D-1}.
\]
The least positive zero \(\tau_h\) is where \(r_h\) first equals 1: starting with \(\tau_0=2^D\), each next recursion is continuous and increasing on the interval before its child first hits 1 and has a pole there, so \(R_D<\tau_{h+1}<\tau_h\). For any \(t>R_D\), the recurrence cannot stay below 1 forever. It increases strictly while below 1, and if it had a limit less than 1 then \(t/2^D=r(1-r)^{D-1}\), whose maximum on \([0,1]\) is \(R_D/2^D\); a limit equal to 1 is also impossible because the next value diverges. Thus \(t\ge\tau_h\) for some \(h\), proving \(\tau_h\downarrow R_D\). For \(D=3\) numerical bisection gives roots about \(3.05572809,2.10974479,1.57179987,1.32483853,1.22966898\) at heights \(1,2,4,8,16\). The recurrence and convergence proof, not these numerical samples, certify sharpness.

The [midpoint realization](https://github.com/eliottcassidy2000/abstract-structures/blob/18c208111a61b60edb0d2d664da6df603530240a/abstract-concepts/erased-switch-one-prime-counting-orientations.md#actual-midpoint-realization) can implement these marked graphs by choosing the prime larger than four times the total desired vertex count, keeping all four fixed labels per box away from the unmarked classes and putting fixed fillers on all marked classes. This uses a varying prime and unbounded gap lengths. As in that source, all switch settings have the same first difference row, but the union must not be assumed admissible at the designated prime: otherwise failure would be impossible.

The archived [signed sieve interaction card](https://github.com/eliottcassidy2000/abstract-structures/blob/462b15042dff52186c10bc7e358686d855d66b00/concepts/hidden-mixed-direction/signed-sieve-bipartite-covers.md) uses independent vertex **covers** after cancellation of free switch signs. Here averaging instead of alternating retains *all* independent sets and gives a zero-free series. The shared marks are the fixed-hit vertices and physical endpoints; the two polynomials are not identical. Nothing here implies prime occurrence frequencies or a proof of Gilbreath.
