# Choosing the Poisson axis by curvature

**PROVED with the analytic inputs of [TURN](../cassidy_bias_20261231/TURN.md).** For the smooth and sharp disk bands there, with $F=t\sqrt M$, $1/2\le M\ll t$ and $t\ge1$,
$$
         |S_M(t)|+|U_M(t)|\ll_\epsilon
                    (2F)^{207/2050+\epsilon}.
$$
This improves the joint exponent $1188/11765$ of TURN. The concurrent [angular resonance argument](../../../research/torus-hardy-angular-resonance.md) gives the stronger $297/2945$ and is used for the endpoint calculations in [WIDTH](WIDTH.md). This improvement uses the same radius input $27/208$ throughout. In particular it does not depend on the preprint discussed in [UNIT](UNIT.md#the-tenth-order-implication).

At the earlier off-balance bottleneck, applying Poisson summation on the shorter divisor lost the factor $B/A$ in a specific term of the stationary-phase bound. The longer direction can have small curvature. We show that the directions where this matters occupy few angles, then move the determinant cutoff on just those directions.

## The remaining wedge

Retain the [dyadic factorization](../cassidy_bias_20261231/TURN.md#the-range-and-the-two-boxes), with $\alpha=207/2050$, $M=F^m$, $d=m/4-\alpha$, $D=F^d$, divisor lengths $A\asymp F^a$, $B\asymp F^b$, $a=m/2-u$, $b=m/2+u$, $u\ge0$. Put
$$
 m_0=1366/3075,\qquad d_0=31/3075,\qquad l=56/31 .
$$
We have $3m_0-1=33d_0$, $(27/208)(1-m_0/2)=\alpha$. Outside $4\alpha\le m\le m_0$ use the absolute or disk bound. For $u\ge ld$ use the same fifth derivative estimate as in TURN. On the remaining range use exactly the two schedules of TURN, including the [exceptional second shifts](../cassidy_bias_20261231/TURN.md#treating-the-exceptional-second-shifts-immediately) on $u\le d/2$. The [rational margins](axischeck.out) suffice there and everywhere else except
$$
             11/25\le m\le m_0,\qquad 7d/4\le u\le ld .             \tag{1}
$$
Indeed the five previous margins are affine in $(m,u)$ on each triangle. At the new vertex $(m_0,ld_0)$ the second previous margin equals $-1/6150$. On (1) the first two shifts are both purely on the long axis.

We use the notation of [the original stationary-frequency calculation](../../../research/torus-hardy-divisor-shifts.md#the-four-steps), in shorter-then-longer coordinates $(x,y)$ scaled by $A,B$. Put $h=8d-u$, $U=F^h$, and
$$
     w=1-2m+18d-2u,\qquad W_0=F^w,\qquad W\asymp W_0\prod_{i=1}^4\tau_i
$$
on dyadic relative length shells of the four nonzero shifts, $0<\tau_i\le1$. After centering the differences the phase is $WH$, with
$$
 H=y^{-3}f(v),\quad v=x/y,\quad
 f(v)=v^{-3/2}\big(ac'+3(ae+bc')v-15be v^2\big)
$$
where **only in the angular formulas** $(a,b)$ and $(c',e)$ denote unit directions of shifts three and four. The centered error and its scaled derivatives are bounded by $O(W_0D^{16}/M)=O(1)$ and go in the amplitude. The target for the average normalized terminal sum is $F^\epsilon D^{-16}$. All logarithmic factors below are absorbed into $F^\epsilon$.

## Angular exclusion

Let $\lambda=F^{-1/800}$. For fixed third direction exclude the fourth directions for which, somewhere on a fixed compact enlargement of the support,
$$
                    |H_{yy}|\le 2\lambda,\qquad
                    |\det H''|\le 2\lambda .
$$
These directions are covered by boundedly many arcs of total length $O(\sqrt\lambda)$. Indeed $|H_{xy}|\ll\sqrt\lambda$ there by the determinant formula. Put $g=-3f-vf'$. We have $H_y=y^{-4}g$, $H_{xy}=y^{-5}g'$, $H_{yy}=y^{-5}(-4g-vg')$. Thus $g,g'$ are $O(\sqrt\lambda)$, where
$$
               g=-\tfrac32 v^{-3/2}
                  (ac'+5(ae+bc')v-35be v^2).
$$
At a common zero $g''\ne0$ because the quadratic is nonzero and the root is double. The derivative of $g$ in the fourth angle is also nonzero there. The two coefficients $a+5bv$ and $5av-35bv^2$ of the last direction never vanish together. Thus the map $(v,\theta_4)\mapsto(g,g')$ has invertible derivative on its zero set. Compactness gives finitely many uniform inverse patches, including variation of the third direction as parameter. Outside them the norm is bounded away from zero. Projecting the small-value neighborhoods in the patches gives the arc assertion.

Recall [the shell count](../../../research/torus-hardy-divisor-shifts.md#averaging-over-actual-integer-directions). With normalization by the **full** fourth box, the mass of these exceptional angles at shell $\tau_4$ is $O(\tau_4^2\sqrt\lambda+\tau_4/U)\ll\tau_4\sqrt\lambda$, since $h\ge1/1600$ on (1). Each of the first three relative shells costs $O(\tau_i)$.

## Exceptional angles

Use the [old stationary calculation](../../../research/torus-hardy-divisor-shifts.md#counting-stationary-frequencies) with the smaller determinant cutoff $\eta=W^{-1/3}\lambda^{1/4}$, common up to constants on each dyadic shell. For $W\ge2$ the part above cutoff costs per direction
$$
              W/M+1/A+\eta^{-1/2}(1/A+1/W).
$$
This is (8) there before substituting the cutoff. Multiply this part by the exceptional mass. Below cutoff we may count **all** directions. For nonzero first frequency use (9) with average sublevel length bounded by $O(\tau_4^2\eta+\tau_4\sqrt\eta/U)$. For zero first frequency the bad arcs cost $O(\tau_4^2\eta+\tau_4/U)$ in mass times $W^{-1/2}$. Therefore after shell summation the exceptional part costs at most
$$
 \frac{W_0}M+
 \frac{\lambda^{1/4}W_0^{1/6}}A+
 \lambda^{-1/8}\left(W_0^{-5/6}
             +\frac{W_0^{1/3}}{AU}+\frac{W_0^{-1/2}}U\right).         \tag{2}
$$
For instance the above-cutoff term with $1/A$ gets $\lambda^{1/2-1/8}$, and the below-cutoff term with the full angular mean gets $\lambda^{1/4}$. Shells with $W<2$ fit the negative power $W^{-5/6}$ by trivial estimation. In this and the next summation all negative powers of $W$ are strictly greater than $-1$, so the shell masses suffice.

## Remaining angles

Here the averaged estimate is
$$
 \lambda^{-8}\left(
       \frac{W_0}M+\frac1A+\frac{W_0^{1/6}}B+W_0^{-5/6}
          +\frac{W_0^{1/3}}{BU}+\frac{W_0^{-1/2}}U\right).           \tag{3}
$$
We provide the dependence on the curvature threshold. Cover the scaled support by $O(\lambda^{-2})$ smooth square patches of side $c\lambda$ for a small fixed $c$. Use a partition with derivatives of each order $j$ bounded by $O_j(\lambda^{-j})$. On an enlarged patch either $|\det H''|\gg\lambda$ or $|H_{yy}|\gg\lambda$ by the angular exclusion and bounded derivatives.

On a determinant patch use two-dimensional Poisson summation on the translated progression lattice. For dual frequencies within $O(W)$ on both scaled axes each integral costs $O(\lambda^{-4}W^{-1})$. In detail, after subtracting the normalized linear phase, the gradient has a lower Lipschitz bound $c_1\lambda$ by comparison with the central Hessian, taking $c$ sufficiently small. Its sublevel area at radius $r'$ is $O((r'/\lambda)^2)$. Use this directly through $W^{-1/2}$. On each larger dyadic gradient shell of size $r'\ll1$ two integrations by parts in the gradient direction cost at most
$$
       O\left((r'/\lambda)^2 W^{-2}\lambda^{-2}(r')^{-4}\right).
$$
This includes derivatives of the smooth gradient cutoff. Summing gives the stated estimate. Beyond the frequency box, integration by parts three times in the larger component costs $O(\lambda^{-3}R^{-3})$ for dual frequency size $R\gg W$. Summing dyadically with the lattice count $O((1+R/A)(1+R/B))$ gives the same overall allowance. The normalized cost per patch is thus at most $O(\lambda^{-4}(W/M+1/A+1/W))$.

On the other patches use Poisson summation **first in $y$**, of lattice length comparable to $B$. The stationary point $y_k(x)$ satisfies $H_y=k B'/W$, where $B'$ includes the constant progression factor. For $|k|\ll W/B$ the normalized stationary contribution has amplitude $W^{-1/2}$ times a function of supremum and total variation $O(\lambda^{-3})$, with normalized error $O(\lambda^{-2}/W)$ per frequency. To see the uniformity, rescale the $y$ patch to unit length. With $L=|H_{yy}|$ at the center, the new parameter is comparable to $W\lambda^2 L$, $L\gg\lambda$. The normalized phase has second derivative of constant size and all higher derivatives bounded. One-dimensional stationary phase with error of order the inverse parameter gives the stated error after multiplying by the patch length. The estimate continues to hold for parameter below one by bounding both the integral and its proposed leading term. The usual enlargement of the patch permits the stationary coefficient to be set to zero when the stationary point leaves, since the amplitude is supported inside. The leading weight includes $|H_{yy}|^{-1/2}$ and $|y'_k(x)|\ll1/\lambda$, so its derivative before the $W^{-1/2}$ factor is $O(\lambda^{-5/2})$. The number of intervals is bounded by the algebraic stationary equation, as in the original proof. Outside the frequency range two integrations by parts give a total $O(\lambda^{-2}(W^{-1}+1/B))$ per patch.

Take $\eta=W^{-1/3}$. On a dyadic determinant size $z\gg\eta$ the remaining scaled phase has second derivative of magnitude comparable to $W z/L$. As in [the original proof of (8)](../../../research/torus-hardy-divisor-shifts.md#counting-stationary-frequencies), split the ratio into boundedly many intervals on each level and use the second derivative bound. Including the number of $k$ and the amplitudes, this costs per patch
$$
 O\left(\lambda^{-4}
       \left[W/M+1/A+\eta^{-1/2}(1/B+1/W)\right]\right)
$$
up to logarithms. The additional loss from $L^{-1/2}$ is covered. On smaller determinants with nonzero $k$, the ratio length argument in (9) there gives
$$
 O\left(\lambda^{-3}
       [\sqrt W\,Z_\eta/B+\sqrt W/M]\log(2W)\right)
$$
where $Z_\eta$ is the full angular sublevel length for the determinant polynomial at a constant multiple of $\eta$. Indeed the angular coordinate may be inverted on the compact interval, and its profile derivative has bounded Lipschitz constant. For $k=0$ the stationary equation sets that derivative to zero, and the corresponding profile second derivative has magnitude $\gg\lambda$. Hence the profile value is $O(\eta/\lambda)$ by the determinant formula. The old zero-frequency arc bound applies at height $O(\eta/\lambda)$, using the entire circle if this exceeds a fixed constant. Its mass on the last shell is $O(\tau_4^2\eta/\lambda+\tau_4/U)$.

Use the old angular averages for $Z_\eta$ over all directions, multiply by the patch count and sum the shells. This gives (3), allowing two spare powers in $\lambda^{-8}$. In particular no uniform curvature lower bound of constant size was imposed in the long direction.

## Margins and consequences

For (2) the second old margin increases by $1/3200$, while the last three may lose $1/6400$. For (3) the second and fourth gain $2u$ before every margin pays $8/800$, and the extra term pays from $a-16d$. At the four vertices of (1) the minima among the adjusted margins are $59/393600$ in (2) and $187/12300$ in (3). Thus both average estimates fit $F^\epsilon D^{-16}$. Undoing the four differences and using the [sharp transfer and sign cutoff](../cassidy_bias_20261231/TURN.md#the-new-bottleneck-and-the-signed-consequences) proves the claim. The original binary sign exponent becomes $\alpha/(1-d_0)=621/6088$, the displaced exponent is $\alpha$, and the upper excess on the tenth cap moment becomes $92/3075$. These do not settle the tenth moment unconditionally.

**FINITE-EXACT.** Run `python3 -B axischeck.py | diff -u axischeck.out -` here for the affine domains and the negative control at the new endpoint. These calculations verify powers, not analytical estimates or the existence of a peak.
