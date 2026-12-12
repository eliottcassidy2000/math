# Rule 30's characteristic difference: Fibonacci fibers and exact entropy

Complementing the [distinct-characteristic inverse](https://github.com/eliottcassidy2000/math/commit/421703842cef1d075e0dd2b830d3ef6320f5d630), put $U_t(a)=b(t,a+t)$. The change on a repeated characteristic is
$$
D_t(a)=U_{t+1}(a)\oplus U_t(a)=U_t(a+1)\mathbin{\rm OR}U_t(a+2).
$$
So the entire parallel change mask for an iid fair row is an adjacent-OR process. This applies at every fixed time on the infinite iid line by left permutivity. On a finite ring take the input row to be iid fair; uniformity of later finite-ring rows is not assumed.

## Exact fibers and literal reads

A zero OR-edge pins both its endpoint inputs to zero. Between zero edges, a run of $r\ge2$ one-edges has zero endpoints, their neighboring sites forced to one, and a free interval avoiding adjacent zeros. It contributes $F_{r-1}$ choices ($F_0=0,F_1=1$). A run of length one is impossible; adjacent zero-edges contribute one. In particular the circular image is exactly the language avoiding cyclic 010. The all-ones mask has $L_w=F_{w-1}+F_{w+1}$ choices at width $w$, by the independent-set count on a cycle with zeros as the chosen sites.

The exact worst-case number of extra **coordinate** reads given a mask is the number of unforced sites. They can all be one simultaneously, and any one of those sites can change to zero individually without changing the mask. On that transcript every unforced coordinate must be queried, and reading all suffices. In particular the all-ones mask costs $w$ coordinate reads even though its fiber contains only $L_w$ inputs.

A site is unforced precisely when the four surrounding OR edges are all one. The five underlying bits then avoid adjacent zeros, with $F_7=13$ possibilities out of 32. So the mean optimal coordinate budget is exactly $13w/32$ for $w\ge5$, and its density converges almost surely to $13/32$ on the infinite iid row.

## Exact moments and rates

For $q>0$ put $A_q(z)=z+\sum_{\ell\ge3}F_{\ell-2}^{\,q}z^\ell$, and let $\rho_q$ be its positive solution to $A_q(\rho_q)=1$. Between consecutive zero edges the gap length $\ell$ is 1 or at least 3. For $s$ gaps, marking a zero and then dropping the mark counts labeled masks with factor $w/s$. Therefore
$$
\sum_D |\operatorname{fiber}(D)|^q
=L_w^q+[z^w]\frac{zA'_q(z)}{1-A_q(z)}.
$$
The positive simple pole lies strictly within the convergence radius $\varphi^{-q}$, is the only pole on its circle by equality of phases, and has leading coefficient one. The all-ones term grows strictly slower. Since each input has probability $2^{-w}$, the mask's Rényi entropy rate at $q\ne1$ is $(q+\log_2\rho_q)/(q-1)$ bits per site.

At $q=2$, $A_2=z+z^3(1-z)/(1-2z-2z^2+z^3)$ by the Fibonacci-square series. The logarithmic derivative plus Lucas-square term gives exactly
$$
\sum_D|\operatorname{fiber}(D)|^2=(1+\sqrt3)^w+(1-\sqrt3)^w+1+(-1)^w .
$$
Indeed $1-A_2=(1-z)(1-2z-2z^2)/[(1+z)(1-3z+z^2)]$, so each term follows by differentiating the log and adding $L_w^2$. The collision entropy rate is $0.5500156865\ldots$. The all-ones mask has the largest fiber: flip every input site pinned by a zero edge to one, injecting any given fiber into it. Hence the min-entropy rate is $1-\log_2\varphi$.

At Shannon order each zero edge resets the iid input past its two pinned sites. The iid successive gap lengths have mass $1/2$ at $\ell=1$ and $2^{-\ell}F_{\ell-2}$ at $\ell\ge3$, and mean four, since $A'_1(1/2)/2=4$. The entropy rate equals gap entropy divided by mean gap length (or differentiate the simple pole near $q=1$). Thus the mask rate is
$$
1-\frac14\sum_{\ell\ge3}2^{-\ell}F_{\ell-2}\log_2F_{\ell-2}
=0.6992432034\ldots .
$$
This leaves about $0.3007568$ bits per site of conditional Shannon information about the input, strictly below the expected $13/32$ literal coordinate budget. Ring and line rates agree since their first $w-1$ mask edges can be coupled and adding one binary edge changes any listed entropy by at most one bit.

Exact enumeration checked 18,804 nonempty fibers across widths 1–16, the exact collision formula at every width, and the unforced-site mean at widths 5–16. This is a repeated-characteristic information law, not a fixed single-seed center result.
