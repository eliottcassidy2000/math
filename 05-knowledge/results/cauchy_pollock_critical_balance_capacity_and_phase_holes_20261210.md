# Counting exact representations at Pollock's critical balance scale

December 10, 2026. [Uniform approximation](https://github.com/eliottcassidy2000/math/commit/2b629645a0e048dd042102934d423823a2ce979c) is possible with individual value tolerance $\lambda N^{5/6}$ and gap $O(N^{17/48})$. Exact equality at this tolerance is more restrictive. Here we count **actual** unordered distinct five-term representations at the critical scale, and show positive-density holes even slightly above the geometric threshold for exact equality in the class of indices $5\bmod6$.

Write $T_n=n(n+1)(n+2)/6$. Let $r_{q,a,\lambda}(N)$ count 5-element sets of positive indices $n_i\equiv a\pmod q$ with exact sum of their tetrahedral values $N$ and $|T_{n_i}-N/5|\le\lambda N^{5/6}$. For fixed $q,a,\lambda>0$,

$$
 \sum_{X<N\le 2X}r_{q,a,\lambda}(N)
  = \frac{23}{9}\left(\frac56\right)^{10/3}\frac{\lambda^4}{q^5}X
    +O_{q,\lambda}(X^{5/6}).
$$

Thus with $q=6,a=5$ and $\lambda=1$, at most $0.01790\%+o(1)$ of targets admit such an exact representation. This is an upper bound on the proportion, not an asymptotic for the distinct targets.

## The cube section and congruence weighting

Use the mean original index $M=\sum_i n_i/5$. A qualifying tuple has $M\asymp X^{1/3}$ and each $n_i-M=O_\lambda(\sqrt M)$ by comparing to the inverse point for $N/5$. Expanding the sum about $M$ then gives $N=5T(M)+O_\lambda(M^2)$ and shows that $M$ differs by $O_\lambda(1)$ from that inverse point. The value constraint is therefore equivalent, up to an additive error $O_\lambda(1)$ in the allowed index widths, to
$$
 |n_i-M|\le B\sqrt M,\qquad B=2\lambda(5/6)^{5/6}.
$$
This comparison also works starting from a tuple in the prospective index box, defining its target by its own sum. The four free deviations form a rectangular lattice of step $q$, restricted to the cube section $[-1,1]^4\cap\{|∑_j z_j|\le1\}$ after rescaling by $B\sqrt M$. Its ordinary four-coordinate volume is $115/12$, by inclusion–exclusion on the unit cube: the portion with coordinate sum at most $3/2$ is $77/384$, and the section corresponds to sums between $3/2$ and $5/2$ after shifting and doubling. The fifth index is determined and in the required residue precisely at allowed mean layers, of spacing $q/5$. Standard lattice-box boundary counting gives, per layer, the leading count $(115/12)B^4M^2/q^4$ with error $O_{q,\lambda}(M^{3/2})$. Repeats also cost $O_{q,\lambda}(M^{3/2})$, and dividing by $5!$ converts ordered tuples to unordered distinct ones. The boundaries $X,2X$ move the mean cutoff by $O_\lambda(1)$ layers. Summing $M^2$ gives $(2/q)X+O_{q,\lambda}(X^{2/3})$, yielding the formula.

For $q=6,a=5$, also fix a target residue $N\equiv b\pmod m$. Counting each ordered residue pattern of $(n_i+1)/6$ modulo $m$ changes the four lattice steps to $6m$ and the layer spacing to $6m/5$, so each pattern has the same main count, scaled by $m^{-5}$. The total that lands in this target class is the above unrestricted main count multiplied by $\sigma_m(b)/m$, where $\sigma_m$ is the [normalized five-term complete density](https://github.com/eliottcassidy2000/math/commit/eac49df73e3599dbdd5ba266804c7e376aa07429). For example $\sigma_5(2)=17/25$, by the fivefold convolution of the histogram $(3,1,0,0,1)$ for $36x^3-x\bmod5$. The capacity bound in this class is lower by that exact factor. No independence of the actual exact representation events is needed.

## A positive-density exact hole beyond geometric coverage

In the $5\bmod6$ class, exact equality entails $N\equiv35\sum_i(n_i+1)/6\pmod{216}$ by [the fixed-sum test](https://github.com/eliottcassidy2000/math/commit/9a53ae69c16df2b7b60b7b7d50d469cab53c8df1). Fix $N\bmod216$. The allowed means $M$ then have spacing $6\cdot216/5$. In the normalized phase $t=(N-5T(M))/M^2$ successive centers differ by $648+o(1)$. The geometric maximum of $t$ at balance $\lambda$ is $2B^2+o(1)$: five zero-sum coordinates in $[-B,B]$ maximize their square sum at $(B,B,0,-B,-B)$ up to permutation. Thus the geometric threshold is $B=18$, or $\lambda_G=(\sqrt{216})\lambda_*$ using the [approximation constant](https://app.slack.com/archives/C0CR5PHT4LR/p1796910836283079).

Even for $\lambda\le1.001\lambda_G$, there are density-bounded-away-from-zero target holes. For each allowed $M$ use targets of the chosen congruence class with $644\le t\le646$. For large $M$, no other layer can contribute: later layers give a negative deficit by more than the expansion error, while earlier layers need $t\ge1290$ in the same scale, outside $2B^2+o(1)$. At this layer a candidate must have normalized deviations $z_i=(n_i-M)/(B\sqrt M)$ with $|z_i|\le1+o(1)$ and $\sum z_i^2\ge4-1/25$ for sufficiently large $M$ if $B$ is taken at its largest allowed value $18.018$. Indeed the cubic correction is $O(M^{3/2})$ and $2\cdot644/18.018^2>3.96$. One can enlarge $B$ by an $o(1)$ term to put the deviations in $[-1,1]$ exactly without losing that inequality.

For any such five real zero-sum coordinates, $\sum |z_i|\le4$, so $\sum |z_i|(1-|z_i|)\le1/25$. Each absolute value is within $2/25$ of 0 or 1. Exactly four must be near 1 and one near zero (use the square sum and the bound on the absolute sum); the signs force two positive and two negative. In the four free coordinates the union of the resulting 30 boxes has total volume at most $54(2/25)^4$: six choices place the zero in the eliminated coordinate, and 24 choices double one interval's length. Therefore the number of unordered distinct representations in each test window is at most
$$
 \frac{54(2/25)^4(18.018)^4}{120\cdot6^4},M^2+o(M^2)<0.0016M^2 .
$$
The window contains $(2/216)M^2+o(M^2)>0.0092M^2$ targets in the desired class. Even one representation per hit cannot cover most of them. These windows are disjoint across layers for a fixed residue, and give a positive proportion in large dyadic intervals. This proves a strict separation between geometric feasibility and uniform exact coverage at critical balance. It is not an obstruction to the unrestricted [Pollock conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

## Archive transfers

- [Marked five-state matrix transport](https://github.com/eliottcassidy2000/math/commit/b1ea84c714e5da417a5b4a0356ec92d12666e7cd) suggested counting the individual marked patterns before identifying their observable outputs.
- [The stricter-than-minimal-sumset example](https://github.com/eliottcassidy2000/math/commit/3926dec267d13270bf4c5c33fd117042d7a3b785) suggested treating a sharp necessary geometric condition separately from actual attainment.
- [The 2 by 3 by 7 CRT cuboid](https://github.com/eliottcassidy2000/math/commit/a757bfbbfd7762b3a52615bde414203d767aeb23) suggested separating the congruence weight from the common real section volume rather than dropping it from counts.
- The Habiro fiber and invisible-class reports suggest the same caution about passing from coarse data to exact objects. Neither enters the proof.
