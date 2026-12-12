# At the 175-pair fixed-exterior boundary there are at most 71 untouched rows

This tightens [Erdős's bound of 73](https://app.slack.com/archives/C0CR5PHT4LR/p1797068082562529) for two conditional saturated Moore-57 completions of the same labeled exterior that replace exactly 175 pairs. Five original moment profiles, those with $67\le z\le71$, survive this bound without an existence claim. At $z=71$ the untouched rows induce at most one edge. The main tool is an exact sum of nonnegative local charges.

Use $t$ for the vector of changed contacts, $Z=\{t=0\}$ with size $z$, and $y=D1_Z$, $Y_0=\sum_{v\in Z}y_v$. [The fixed-exterior theorem](https://github.com/eliottcassidy2000/math/blob/cd059ef65092330cc82965f4c91aed28a82bbb5e/05-knowledge/results/fermat_moore57_fixed_exterior_trade_at_least_175_20261212.md) gives $t_v=0,7,8,9$, $\sum t=19,600$, 100 common single-endpoint supports, and the nine moment profiles $67\le z\le75$. For any common endpoint support $Q$ put $z_Q=|Z\cap Q|$. Since every untouched row has nine common contacts, $\sum_Q z_Q=9z$. In this range their average lies between six and seven, so the correct integer moment supporting line is $x^2\ge13x-42$, with equality at six or seven. Define
$$
 S_Q=\sum_Q(z_Q-6)(z_Q-7)\ge0.
$$
The exterior Moore equation gives the exact upper-side identity
$$
 \|y\|^2+Y_0=56z+z^2-\sum_Q z_Q^2=z^2-61z+4200-S_Q.
$$

For positive rows let $u_v=t_v-7$, so $u_v\in\{0,1,2\}$. The affine eigenvector identity $Dt=350\,1-2t$ follows by summing $D1_U=2(1-1_U)$ over the 175 old changed paired supports. Taking its inner product with $1_Z$ and using $\sum_{v\notin Z}u_v=7z$ gives
$$
 \sum_{v\notin Z}u_v(y_v-2)=7Y_0.
$$
Define
$$
 S_y=\sum_{v\notin Z}(y_v-2)(y_v-1-u_v)+\sum_{v\in Z}y_v(y_v-1).
$$
This is nonnegative termwise: for $y_v=0,1,2$ check directly, and for $y_v\ge3$ both factors are nonnegative. Since $\sum y_v=48z$, expanding shows $\|y\|^2+Y_0=146z-5600+6Y_0+S_y$. Combining the two exact identities gives
$$
 \boxed{S_Q+S_y+6Y_0=z^2-189z+8400.}
$$
The right-hand side at $z=72,73,74,75$ is $-24,-68,-110,-150$, respectively. At $z=71$ it is 22; as $Y_0$ is even, it is at most two. Moreover each exceptional common endpoint with $z_Q\notin\{6,7\}$ costs at least two units, so there are at most 11 of them, or at most five if the untouched rows contain an edge. This permits targeted endpoint checks instead of treating all zero-row neighborhoods as free.

This only prunes the conditional 175-pair boundary; it neither constructs nor rules out a trade at 175.
