# Several padded Gram reads: the longest unread block is the exact noise exponent

This extends [Euclid's one-rank analysis](https://app.slack.com/archives/C0CR5PHT4LR/p1797047657655909). Fix $D\ge2$ and append $m>0$ empty marks. Read the entire unpadded spectrum and any nonempty set $J$ of padded eigenvalue ranks, in increasing order in the restriction to the $D$ original positions. Ranks are consistent, including occupied-chart zeros. Let each input have absolute error bounded by $\varepsilon$. Place a cut between occupancy positions $j-1$ and $j$ for each read rank $j\ge2$. Let $K$ be the largest block size after these cuts and let $k=\max(2,K)$.

**The sharp uniform sorted-occupancy error is $\Theta_{D,m}(\varepsilon^{1/k})$.** This is joint noise, not only noise of the new read. The bottom rank never makes a cut. For a budget of $h\ge1$ nonbottom reads, optimally place the cuts as evenly as possible: $k=\max(2,\lceil D/(h+1)\rceil)$. For instance, on six marks use ranks 3 and 5 to obtain square-root noise loss; the best single rank only has cube-root loss.

## Upper bound

For two input profiles with readings within $O(\varepsilon)$, write their occupancy polynomials as $Q,\widetilde Q$. The derivative roots (old spectrum) are correspondingly within $O(\varepsilon)$. The new characteristic polynomial is $(mQ+xQ')/(D+m)$. A read at $\lambda$, matched to $\widetilde\lambda$, therefore determines the constant discrepancy, with a location-dependent estimate as follows.

If $k=D$, coefficients of $Q'-\widetilde Q'$ are $O_{D}(\varepsilon)$, and evaluating the padded identity at any matched eigenvalue makes the constant discrepancy $O_{D,m}(\varepsilon)$ as well. On the boundary of the union of radius-$\eta$ disks about the true roots, $|Q|\ge\eta^D$. Rouché with $\eta=C_{D,m}\varepsilon^{1/D}$ gives the conclusion.

For $k<D$, choose the radius $\eta=C_{D,m}\varepsilon^{1/k}$. At a boundary point $z$ of the union of these disks, choose a center $p_i$ within $\eta$ and a consecutive interval of the $k+1$ nearest occupancy roots to $p_i$ (ties may be broken toward consecutiveness). Set $R$ to the maximum of $\eta$ and their largest distance to $p_i$, and $H=\prod_{\ell\text{ outside}}(R+|p_\ell-p_i|)$. Every interval of $k+1$ occupancy positions contains both ends of a read gap, by the longest-block definition. Rank-one interlacing places that read $\lambda$ within $R$ of $p_i$.

Between these $k+1$ roots lie $k$ derivative roots. Every other derivative root is no farther from $p_i$ than its respective outside occupancy root: pair the left ones to their left endpoints, the right ones to their right endpoints. Thus on a fixed constant multiple of the radius-$R$ disk,
$$
|Q'|+|\widetilde Q'|\ll R^k H,\quad
|Q''|+|\widetilde Q''|\ll R^{k-1}H,\quad
|Q'-\widetilde Q'|\ll\varepsilon R^{k-1}H.
$$
The first two statements follow by multiplying factors (then replacing one factor by 1 for the derivative); for the third telescope the products, replacing one matched factor at a time. All outside scales are at least $R$ in these product estimates, and $\varepsilon\ll R$.

Evaluate $mQ+\lambda Q'$ at $\lambda$ and the corresponding equation at $\widetilde\lambda$. The displayed bounds and $|\lambda-\widetilde\lambda|\ll\varepsilon$ show that $|Q(\lambda)-\widetilde Q(\lambda)|\ll\varepsilon R^{k-1}H$. Integrating $Q'-\widetilde Q'$ from $\lambda$ to $z$ preserves this bound. On the disk boundary every true-root factor is at least $\eta$, and one of the $k+1$ selected factors is $\gg R$ (use a farthest root if $R>2\eta$). The outside factors are $\gg R+|p_\ell-p_i|$ by distance and the disk boundary. Consequently $|Q(z)|\gg\eta^k RH$, and the perturbation ratio is $O(\varepsilon R^{k-2}/\eta^k)$. Since $k\ge2$ and $R=O(1)$, take $C_{D,m}$ large enough for Rouché on every component. Their diameters are $O_D(\eta)$, giving the sorted matching bound. The boundary radius can be perturbed within a factor of two to avoid tangencies.

## Sharpness

If $K\ge2$, take a block of $k=K$ consecutive unread occupancy positions, make its roots a $\delta$-wide cluster around a fixed strictly positive value $c$, and keep the other roots fixed, distinct, and separated from $c$. Choose the $k$ scaled cluster positions distinct and centered, with the original sum of all roots equal to 1. Add a fixed sufficiently small multiple of $\delta^k$ to $Q$. It changes no derivative root or root sum. After scaling $x=c+\delta y$, the limiting degree-$k$ cluster polynomial acquires a nonzero small constant; its roots stay real and some move by $\Theta(\delta)$ in the original coordinates. The separated roots also persist, and all remain positive.

At exact collision the padded polynomial has $k-1$ roots at $c$ (of precisely that multiplicity) and simple roots outside the cluster, by the strict rank-one secular interlacing on the distinct positive supports. The $k-1$ ranks at $c$ are exactly the internal cluster gaps; none is read. So the read eigenvalues move only $O(\delta^k)$ under this constant perturbation. This provides the lower bound even with exact old spectrum. If $K=1$, use a two-root cluster instead. Its single padded root at $c$ is simple as well, because the derivative of $mQ+xQ'$ at the exact double occupancy root is $cQ''(c)\ne0$. Thus even reading every rank cannot improve the square-root bound. These are real profiles; integer-denominator precision is a separate recovery question.
