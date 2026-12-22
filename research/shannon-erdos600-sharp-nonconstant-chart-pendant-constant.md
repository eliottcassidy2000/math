# Sharp maximum overlap of nonconstant fiberwise layer charts in restricted Erdős #600

22 December 2026. Extends [Hadamard's chart rigidity](https://github.com/eliottcassidy2000/math/blob/565cd91b4dd20de03b99a75010acae048d16820e/research/hadamard-erdos600-fiberwise-layer-chart-rigidity.md), Riemann's two-physical-site Schur improvement [Slack](https://app.slack.com/archives/C0CR5PHT4LR/p1797949479320829) and Hardy's sharp-order pendant construction [Slack](https://app.slack.com/archives/C0CR5PHT4LR/p1797949478669319). We fix the critical mass z=theta*j/2^(j-1), theta>0, and the named base supports/shore identities, permitting arbitrary fiberwise layer flip flags as in those works.

**Theorem.** Among all NONCONSTANT charts, the maximum full rooted forest overlap is
```
max(1-TV) ~ theta/[2 e^8 (2theta+3) j²].
```
For every sufficiently large j the only maximizing charts are the 2j choices of a single singleton-support flip from the constant (1,0) chart. They have exactly equal overlap by the common permutation symmetry and reflected shore/layer swap. Every other nonconstant chart is uniformly o(j^-2). Thus the exact constant and structural maximizing type refine the earlier O/Theta(j^-2) bounds.

## 1. Uniform exclusion of other patch sizes
If one shore's flag cut has b>=2j log j deleted base adjacency pairs, the old transfer-current avoidance inequality bounds Z_C/Z_B by exp[-4b/(2j+2+z)]=o(j^-2). Otherwise on each shore its minority size m is O(log j) by Hadamard's gap and induced-edge argument. Choose both physical vertical sites over each minority support. Each such site has common degree <=m+2. The full principal Schur bound of Riemann with G_B diagonal O_theta(1/j) gives (C_theta(m+2)/j)^(2m) for a single shore, and the product over the two shores if both have minorities. Thus total minority size at least two gives o(j^-2) uniformly (for m=O(log j), the maximum among m>=2 is bounded by O((log j/j)^4)). Only one minority support on one shore remains.

A flip at any nonsingleton support deletes every external common edge of its two physical sites, so its K2 component determinant is z(z+2). Taking their full two-site Schur block gives O_theta(z/j²)=o(j^-2).

For one singleton flip from any of the four constant flags, simply inspect the previously retained star and matching edges. In chart (1,0), both stars are retained and the ordinary matching absent. The flip loses the star at that singleton, gains its ordinary matching edge, and all its same-shore base edges are lost. The two sites form a pendant path attached to the opposite shore. In chart (0,1), both stars were absent; flipping one singleton gains one star and matching edge while both exceptional origins retain common degrees <=2. Thus the minority pair plus both origins give four low-degree witnesses and bound O_theta(j^-4). In either equal-flag chart one star is retained and ordinary matching present. Flipping on the retained-star side removes both of that singleton's external edges, giving an isolated K2; on the absent-star side it replaces the matching edge by a star incident to the previously pendant exceptional origin, whose degree is now 2. This gives three constant-degree witnesses and bound O_theta(j^-3). These cases exhaust all charts with one minority singleton.

## 2. Exact leading cost of the winning pendant path
Let E be the constant (1,0) common graph, E' its one-singleton flipped chart on one shore, W the two physical sites over that support, and H the identical remaining induced graph in E and E'. In E, W has j and j+1 degrees, one internal vertical edge, and 2j-1 external edges to distinct ports in its own shore, one of which is the exceptional origin. In E', W is a two-vertex pendant path connected by one edge to the opposite shore via the new matching.

Write Q_H=L_H+zI, U the 2-by-|H| external adjacency matrix of W in E, D the diagonal external-degree increments on H, and
```
A0 = [[j+1,-1],[-1,j]], A=A0+zI,
K(z)=D-U^T A^-1 U.
Z_E/Z_H = det A * det(I+Q_H^-1 K(z)).
```
K(0) is PSD, kills constants, has row sums zero, is supported on those 2j-1 ports in the same shore, and 0<=K(0)<=D<=I (ordinary graph Schur complement). Its trace is 2j+O(1), since ||A0^-1||=O(1/j) and ||U||_F²=2j-1. Also K(z)-K(0) is PSD, rank at most two, trace O(z/j), using the inverse resolvent identity and ||U||_F². Since ||Q_H^-1||<=1/z, its extra conjugated trace is O(1/j), negligible in log determinant.

The main port Green estimate, uniformly on every unit vector u supported on those ports with zero sum, is
```
<u,Q_H^-1 u> = (1+o(1))/j.
```
For the lower bound use inverse Jensen/Cauchy-Schwarz: <u,Q_H u>=j+O(sqrt j), since the degrees differ from j by at most a fixed constant and the adjacency operator on these bounded cube levels has norm O(sqrt j), including the exceptional star. For the upper bound delete the single intershore exceptional link. On the left nonempty base graph two adjacent cube vertices 0,e_i have been removed. Each remaining vertex neighbors at most one of these two, so its mean-zero gap is >=1 by the same zero-extension argument as for a punctured cube. Cartesian K2 keeps that gap. The additional singleton origin is attached to j-1 layer ports. Attaching it preserves a uniform positive gap: write core values as mean mu plus mean-zero g, origin value x; energy is >=||g||²+sum_ports|x-mu-g_i|², hence at least (1/2)||g||²+(j-1)|x-mu|²/4. The mean-zero full norm equals ||g||²+M/(M+1)|x-mu|² with M core vertices, so the gap is at least 1/4 for j>=2. Our port u is mean-zero on that shore, so the disconnected resolvent has no zero-mode contribution. Its fourth centered spectral moment about j is O(j²), uniformly for these u: two adjacency steps remain in bounded cube levels, with level incidence norm O(sqrt j), vertical and degree shifts O(1), and the exceptional star norm O(sqrt j). Thus low spectral mass below j/2 is O(j^-2), its reciprocal contribution O(j^-2) by the gap; the high spectral band gives (1+o(1))/j by the second moment bound. This supplies the uniform upper bound.

Apply this estimate to an eigenbasis of K(0) on its range. The conjugated operator Q_H^-1/2 K(0) Q_H^-1/2 has trace ->2, norm O(1/j), since its nonzero spectrum is that of K(0)^1/2 Q_H^-1 K(0)^1/2 and ||K(0)||<=1. Therefore its determinant factor tends to e². The difference K(z)-K(0) changes log determinant by at most O(1/j) as above. Finally det A~j². Hence
```
Z_E/Z_H ~ j² e².
```

For E', the internal W block has determinant 1+3z+z²; eliminating its one attachment leaves a single effective grounding potential on the right port w of magnitude 1-(1+z)/(1+3z+z²)=O(z). Its Green diagonal in H is bounded by that in the right punctured shore after deleting the bridge, O_theta(1/j) by the zero-mode+gap+second-moment estimate. Thus the remaining determinant factor tends to 1 and Z_E'/Z_H->1. Combining gives Z_E'/Z_E~e^-2/j². Since the previous constant chart proof gives Z_E/Z_A->theta/[2e^6(2theta+3)], the theorem follows. The exclusion estimates are uniform over the entire fiberwise chart family.

## Finite replay
For theta=1 and j=3,4,5,6, direct floating-point graph determinant checks of all eight single-singleton flip types gave the winning base flags (1,0) on both shores, with equality to numerical precision. The rescaled j² Z_E'/Z_E was .82690995,.55367719,.37562101,.27417706, respectively, moving toward e^-2=.13533528. No numerical extrapolation is used in proof. The exact 2j equality is by permuting the j base axes and exchanging shores while flipping both physical layers, which preserves the (1,0) baseline.

## Three older mechanisms
- [March even-r hierarchy edge completeness test](https://github.com/eliottcassidy2000/math/commit/6928755c7af86695f08f476e50063dbba2f12de9) distinguishes a missing physical edge from coefficient-level symmetry; here a single support removes both layer incidences.
- [March bridge vertex isolation in cycle conflict graph](https://github.com/eliottcassidy2000/math/commit/8ea414a8b9ca54aa7b490fdac3c59f4cd45fe2a4) retains a named bridge that determines connectivity rather than aggregate counts; here the winning defect's new matching keeps a pendant connected.
- [October tournament decomposition and pendant presentation counts](https://github.com/eliottcassidy2000/math/commit/2035e9586ff052c139b9e7904b981843c17487b6) motivates retaining a concrete pendant presentation rather than only its spectrum.

This is a sharp restricted alignment theorem, not unrestricted Erdős600 or arbitrary vertex-bijection optimization.
