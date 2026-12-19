# A local exclusion forces short directed runs in the middle of the Pascal packet

The [quadratic exact solver](https://github.com/eliottcassidy2000/math/blob/889fafcc12b5cdf86a8708186554e3230bc47e01/research/gilbreath-first-gap-comparison-height-quadratic-dp.md) shows a broad alternating middle in optimal first-comparison orientations. A local exact exchange already proves that no optimal orientation contains **three consecutive arrows pointing the same way** when the advancing weights grow too slowly. This does not yet exclude two consecutive arrows or prove the full second-order correction.

Let $w_i>0$ be the cost of leaving vertex $i$. In any orientation of a path, write $v_i$ for the greatest charge of a directed path into $i$ (or zero if none). Minimize $\sum_i v_i$. Suppose an orientation has
$$
i-1\longrightarrow i\longrightarrow i+1\longrightarrow i+2.
$$
If $w_{i+1}<w_i+2w_{i-1}$, it cannot be optimal.

Reverse only the middle edge. Vertex $i+1$ is now a source, so its height drops by $v_i+w_i$. Vertex $i$ now has height $\max(v_i,w_{i+1})$. Nothing upstream of $i$ can increase, since its other edge points in, and all heights downstream of $i+1$ weakly decrease. Thus the total increase is bounded above by $\max(0,w_{i+1}-v_i)-v_i-w_i$, which is negative under the stated condition because $v_i\ge w_{i-1}$. The mirror statement follows by reflection. This exchange charges the named source whose height drops; just counting how many comparison signs flip would lose that saving.

For binomial weights $w_i=\binom Ni+1$, a simple explicit region works in **every** optimizer. If the ratios of consecutive binomial coefficients in either direction across both steps are at most $3/2$, then in that direction $w_{i+1}\le(3/2)w_i$ and $w_{i-1}\ge(2/3)w_i$, so the strict condition holds. In particular this applies to any three-arrow segment whose four vertices all have indices between $\lceil 2N/5\rceil$ and $\lfloor 3N/5\rfloor$: the consecutive ratio is $(N-j)/(j+1)$ and its mirror. Hence every optimal comparison word on this macroscopic middle band has no 000 or 111 (encoding the arrow directions). A search or proof in the band can use runs of length at most two, with no need to assume they all have length one.

The actual exchange criterion also applies outside this symmetric band whenever the two named neighboring weights satisfy it. The result concerns only the first gap-comparison layer over integers.
