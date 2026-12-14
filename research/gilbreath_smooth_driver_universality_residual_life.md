# Smoothly biased fold drivers keep the uniform limiting law after one mean rescaling

The [fresh uniform-driver calculation](https://github.com/eliottcassidy2000/math/commit/3838ea34c8100dce16b55ad9d897e116a48f9ebf) gives a nondegenerate absorption law \(W\) after dividing time by the cap. Uniformity is not necessary. Let the fresh independent driver \(e\in\{0,\ldots,C\}\) have probability proportional to \(f(e/C)\), where \(f\) is a Lipschitz probability density on \([0,1]\), bounded below by a positive constant. Write \(\mu=\int_0^1 x f(x)\,dx\). From any parity interval in the cap whose number of adjacent pairs tends to infinity,
\[
                     T_C/C\ \Longrightarrow\ 2\mu W .
\]
The initial location and the shape of \(f\) disappear from the limit; only the mean changes the scale. The argument concerns fresh random drivers, not the prime difference array.

## Exact stationary measure for the unrestricted midpoint fold

For any finitely supported nonnegative integer driver \(E\) with positive mean \(\mu_C\), put \(p_x=\Pr(E=x)\), \(q_x=\Pr(E\ge x)\). A stationary distribution for \(x\mapsto|x-E|\) is proportional to
\[
       w_0=q_1,\qquad w_x=q_x+q_{x+1}\quad(x\ge1),
\]
with normalizing constant \(2\mu_C\). This is a discrete residual-life distribution with the boundary weight halved. To check invariance at \(y>0\), sum incoming weights as \(\sum_{x\ge0}(w_x p_{x+y}+w_{x+y}p_x)\). For \(x\ge1\), the summand equals \(2(q_xq_{x+y}-q_{x+1}q_{x+y+1})\); the \(x=0\) term gives the remaining part of \(w_y\). At zero the incoming sum is \(\sum_x w_xp_x=q_1\), by the same difference-of-squares telescope for \(x\ge1\). In particular the stationary match probability is exactly
\[
                 \sum_x \pi_C(x) p_x=q_1/(2\mu_C).
\]
For the smooth family above, \(q_1\to1\) and \(\mu_C/C\to\mu\): the rare-match intensity is \(1/(2\mu)\) on the \(C\)-attempt time scale.

## Fixed widths: fast center, rare shrink

Write a parity interval as center \(x\), radius \(k\), so there are \(k\) adjacent pairs. Between strict shrinks the center evolves by the unrestricted midpoint fold: all drivers outside the open interval produce the same-radius image with center \(|x-e|\). A strict shrink to radius \(j<k\) corresponds to one of \(r_{k,j}\) fixed relative driver positions, independent of \(x\). The multiplicities are those of the uniform chain: four for \(\lfloor k/2\rfloor<j<k\), and three (even \(k\)) or one (odd \(k\)) at \(j=\lfloor k/2\rfloor\). Their sum is \(2k-1\).

For each fixed \(k\), the probability of a jump to \(j\) from a legal old center is \(r_{k,j}p_x+O_k(C^{-2})\), since moving \(e\) a bounded number of grid steps changes its probability by \(O_k(C^{-2})\). Independently of \(C\), the unrestricted midpoint kernel mixes geometrically: for every \(x\) and every \(y\le\lfloor C/2\rfloor\), one of \(e=x-y\) (if \(x\ge y\)) or \(e=x+y\) is valid, with probability bounded below by a constant times \(1/C\). This is a uniform minorization on the lower half (compare the [iterated random functions framework](https://www.stat.berkeley.edu/~aldous/205B/511.pdf)). It yields total variation contraction by coupling a shared draw from the minorizing measure.

Here is an explicit separation-of-scales justification. Couple with the unrestricted center until the first shrink. In a block of \(b=\lfloor\sqrt C\rfloor\) attempts, the chance of a first shrink to \(j\), uniformly over legal initial centers, is
\[
       \frac bC\left(\frac{r_{k,j}}{2\mu}+o(1)\right).
\]
Indeed sum the unrestricted one-step hazards over the block. The geometric mixing error contributes \(O_k(1/C)\) to this sum. The stationary hazard differs from \(r_{k,j}\sum_x\pi_C(x)p_x\) by \(O_k(C^{-2})\): the virtual midpoint's illegal band outside \([k,C-k]\) has stationary mass \(O_k(1/C)\) from the displayed weights. The chance of two marked hazards in the virtual block is \(O_k(b^2/C^2)\), since the conditional chance of any hazard is uniformly \(O_k(1/C)\); thus passing from the sum to first shrink costs at most that much. A virtual hit label can be set to zero at illegal centers, which cannot be visited before the first actual shrink. This proves the block formula.

Iterating it makes the first holding time, divided by \(C\), exponential of rate \((2k-1)/(2\mu)\), with independent jump type proportional to \(r_{k,j}\). Uniformity in the initial center permits induction on \(k\) after every strict shrink. Hence from fixed width \(k\) the limit is \(2\mu V_k\), where \(V_k\) is the continuous uniform-driver absorption time.

## From growing widths down to the fixed-width clock

Time spent above a large fixed width \(K\ge4\) is \(O(C/K)\) in expectation, uniformly in the entrance. At radius \(k\) a driver within \(k/2\) of its center reduces the radius to at most \(3k/4\); there are order \(k\) such drivers, all legal, each with probability at least a constant times \(1/C\). In each band \([2^rK,2^{r+1}K)\), three such successes suffice to leave the band. Dominate the waiting times by geometric trials with success probability a constant times \(2^rK/C\) and sum over bands. On first crossing below \(K\) the radius is still at least \(\lfloor K/2\rfloor\), since one fold is at most two-to-one on the height rail. Thus for fixed \(K\) the remainder converges to a mixture of \(2\mu V_k\) with \(\lfloor K/2\rfloor\le k<K\), uniformly in the entry location. Sending \(K\) to infinity makes this mixture converge to \(2\mu W\) by the uniform-driver limit, while the discarded time vanishes on scale \(C\).

**Example.** The densities \(1+\delta(2x-1)\), \(|\delta|<1\), give factor \(2\mu=1+\delta/3\). A large preference for small drivers within this smooth family does not produce the quadratic time seen for a two-letter alphabet: the lower density bound is essential to the fast-mixing, rare-shrink argument.
