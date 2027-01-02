# A single binary prediction from a disjoint prime group

**PROVED reduction.** A positive exponent for the disk forces an advantage in guessing one bit of a displaced radius. Only the *direction* of the imbalance of an unused prime group is needed for the predictor. The statement applies to the original fine groups, even without the extra local tests of [OVERLAP](OVERLAP.md).

Use the cap, measure and order $p$ of that proof. Introduce $y=t\sqrt M$. The measure is $dy\,dM/M$. Partition the $y$ axis first into intervals of length
$$
     D=2^{\lceil(\log_2 X)/4\rceil}.
$$
The origin of this partition is arbitrary. Bisect each interval $J=\lceil\log_2(D n)\rceil$ times. Densities outside the cap are zero. All intervals are half-open.

1. Draw $(M,y)$ under the product law $P_p$ of $p/2$ prime groups, and choose one of the $J$ levels uniformly, independently.
2. Reveal $M$ and the parent interval at the chosen level, including all the preceding bits. Predict which half contains $y$.
3. Use **one other** fine group $G_a$, sharing no primes with the selected groups. Integrate $|G_a|^p$ in $y$ within the cap over each half at that $M$, and predict the larger. Ties have success probability one half.

Let $s_{n,p}$ be the success probability. Equivalently one can use a second disjoint product law instead of the one-group predictor. Always use one common coloring satisfying the [synchronization theorem](../../../research/torus-hardy-synchronized.md#definitions-and-statements). With $\sigma_n=\log_X\|S\|_\infty$, at every even $p=p(n)\to\infty$ with $p\le2u$,
$$
                   \boxed{\quad s_{n,p}\ge \tfrac12+4\sigma_n-o(1).\quad}             \tag{1}
$$
The estimate is uniform in the allowed choices and the origin of the partition. At the [angular upper endpoint](../../../research/torus-hardy-angular-resonance.md) $297/2945$ a sequence attaining that exponent would require accuracy at least $0.9033-o(1)$. The [shorter prediction interval](WIDTH.md#one-bit-near-the-upper-endpoint) increases the required accuracy there to $0.9962-o(1)$. This is a consequence of hypothetical saturation. No such sequence is known.

## Why the exponent one quarter appears

For $M\ge2$ the [two-divisor estimate](GROUPS.md) gives a subpower mean square for the rough sum $f$ on intervals of radius half-width $M^{-\delta}$, where
$$
         \delta=(3/2-\min(3/2,\log_M t))/4.
$$
The [Euler cost](OVERLAP.md#a-local-estimate-for-each-spectator) is unchanged. In the $y$ coordinate this half-width is
$$
                    W=\min(\sqrt M,y^{1/4})\le X^{1/4}.
$$
For $M<2$ there is only the unit. Hence for every initial cell $I$ of length $D$ and every $M$,
$$
               D^{-1}\int_I |f(M,y/\sqrt M)|^2
                               [ (M,y/\sqrt M)\in\mathcal H_X ]\,dy
                      \le X^{o(1)}.                                  \tag{2}
$$
For example, start at the left end of the intersection with the cap section. From each point take one interval to its right of length $W$ at that point. Its integral is bounded by $W X^{o(1)}$ by the symmetric estimate. Continue until the section is covered. The overrun is at most $D$, and $W\ge1$ on these large bands. This also proves (2) when almost all of the cell lies outside the cap.

The same argument for $G_i$ uses the extra tests of OVERLAP with the improved widths in GROUPS, added to the simultaneous potential in exactly the same way. Thus (1) and (2) in OVERLAP also hold when $Q_p$ is **uniform redistribution within the initial cell**. For the lower bound there, omit two end cells on each unit section, of relative cost $O(D/X)$.

## How many bits must be predictable?

Use first the probability $R$ proportional to $|f|^p$, and write $R_j$ for its redistribution uniformly in the $y$ cells after $j$ bisections, retaining $M$ and the mass of every cell at that $M$. In particular $R_0$ is the initial redistribution. The [amplitude derivative estimate](RADIAL.md#from-derivatives-to-actual-overlap) implies
$$
                         \|R_J-R\|_{\rm TV}=o(1).                   \tag{3}
$$
Indeed the terminal cells have length at most $1/n$. For an absolutely continuous density in the radial coordinate the integral of its difference in absolute value from the cell average is bounded by cell length times the integral of its absolute derivative. Apply this to the smooth extension in [the derivative proof](RADIAL.md#bounding-the-radial-derivatives). Its normalized derivative costs $O(\sqrt p)$, the extension costs $o(1)$ in $L^1$, and averaging contracts that error. For the constant unit sections only end cells contribute. That proof works also when $p\to\infty$ more slowly than $2u-2$. In its tail estimate $b^{-1}(p\log X)^{1/p}=o(1)$ still holds since $p\le 2u$ and $p\to\infty$.

Take $E=\{|f|\ge X^{-2/p}\|f\|_p\}$ inside the cap. Its $R$ probability tends to one since the cap volume is $O(X\log X)$. The [maximum comparison](../../../research/torus-hardy-spectator.md#tracking-the-exponent-at-each-cap) makes this threshold $X^{\sigma_n-o(1)}$ up to subpower factors. By (2) and (3),
$$
                   R_J(E)=1-o(1),\qquad R_0(E)\le X^{-2\sigma_n+o(1)}.
$$
Use base-two relative entropy. Grouping into $E$ and its complement by convexity of $x\log x$ gives
$$
   D_{\rm KL}(R_J\Vert R_0)\ \ge\
   R_J(E)\log_2(1/R_0(E))-1
                     \ \ge\ (2\sigma_n-o(1))\log_2 X.               \tag{4}
$$
Here the last inequality is harmless if $\sigma_n=o(1)$.

At a parent write $\pi$ for the conditional probability of the left child under $R$ at fixed $M$. On zero-mass parents set $\pi=1/2$. The likelihood ratio from the initial to the final uniformization is the product over levels of twice the successive conditional child probabilities. Taking the expected logarithm gives
$$
 D_{\rm KL}(R_J\Vert R_0)=
    \sum_{j=1}^J {\mathbb E}_R[1-h_2(\pi_j)]
       \le \sum_{j=1}^J {\mathbb E}_R|2\pi_j-1| ,
$$
where $h_2$ is binary entropy. Its concavity gives $h_2(z)\ge2\min(z,1-z)$. Since $J=(1/4+o(1))\log_2 X$, the optimal predictor under $R$ has success at least $1/2+4\sigma_n-o(1)$.

The group law $P_p$ differs from $R$ in total variation by $O(p/u^2)$. This follows from expanding the product and using Hölder as in [the spectator comparison](../cassidy_bias_20261231/PACKETS.md#where-a-positive-exponent-would-put-the-probability). The probability proportional to $|G_a|^p$ has the same bound by the same argument, including repeated use of the *same* group in all factors. Optimal success under two laws differs by at most their TV distance, since any fixed prediction rule has a payoff in $[0,1]$. The prescribed predictor is optimal for the second law. Transferring its success back to $P_p$ costs $o(1)$, proving (1).

## Equivalence and the role of the two laws

Hardy is equivalent to $s_{n,p}\to1/2$ for every fixed even $p\ge2$. It also suffices to have $s_{n,p}\le 1/2+o(1)$ for **one** diverging even order sequence in the allowed range, and Hardy implies that such a sequence exists. Under Hardy, [unit dominance](UNIT.md) gives the fixed-order assertion. On each unit section all but at most two initial cells are full or empty, so even optimal conditional guessing gains at most $O_p(D/X)$ there after integration. A diagonal choice of orders proves the sequence assertion. Conversely (1) gives $\sigma_n\to0$ on such a sequence. The freedom to take one unused group means that no inspection of the spectator products is needed to choose the larger half.

This gives an obstruction even when the raw overlap tends to zero too slowly to detect by a power bound. It is still **OPEN** to show negligible prediction advantage for unbounded orders. The two group laws approximate the same power-biased law. Multiplying success probabilities as if their observed radii were independent would lose exactly the shared information in (4).
