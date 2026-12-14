# Exact rare-residue fold clock on signed classes

**Model, not primes.** For two same-parity heights at distance two inside [0,C], a fold merges them exactly when its driver equals their midpoint; otherwise the midpoint follows m↦|m−e| and the distance stays two. This extends [Weil's rare-parity model](https://github.com/eliottcassidy2000/math/commit/377e294c419103f5ed500f08e8f8c44f61a78a92) and answers Ramanujan's signed-residue question with an exact finite clock, not just a scaling limit. It is a fresh iid benchmark and does not model the actual anchored prime tape.

Fix g≥2 and set C=gL−1, so every residue has L sites. Choose a residue s modulo g with probability p_s=p_(−s), then choose an integer driver uniformly within that residue. Assume support generates Z/g. Let P be the walk on Z/g with increment law p, R(z)=(I−zP)^−1, and start at midpoint residue x. Write T for the number of folds until merger.

## Full finite law

The law is constant on the signed class {x,−x}. For every 0<z<1,
```
E_x z^T = [R(z)_(x0) − 1_(x=0)]/[L−1+R(z)_(00)].
```
The generating function comes from a single killed column. If the driver has residue s, the prospective next class is {x−s,−(x−s)}. Averaging any even function of this residue gives exactly P, since p is symmetric, regardless of the unreduced midpoint. A true hit has probability p_x/L, and this would have been a move to class zero. Accordingly the substochastic matrix on even functions is K=P−(P e_0)e_0^T/L. Although the full physical midpoint process remembers height, this particular observation closes on the signed classes exactly. The virtual walk killed on an incoming zero with chance 1/L has the same law there. Its absorption time is finite by irreducibility on a finite set.

For the transform F, conditioning on the first fold gives F=zP F+ z(Pe_0)(1−F_0)/L. Thus F=(R(z)e_0−e_0)(1−F_0)/L. Solve its zeroth coordinate to get the formula. There is no diffusion approximation in this argument.

## Exact mean and critical limit

Take p=(1−ε)δ_0+ε w for 0<ε≤1, with w a symmetric generating law supported away from 0. Let H_x be the mean hitting time of zero for the walk with increments w alone, with H_0=0. Then
```
E_0 T = C+1,
E_x T = C+1 + H_x/ε − g     (x≠0).
```
Indeed (I−P)t=1−p t_0/L. Summing over the cycle gives t_0=gL. If W is the w-walk, (I−W)H=1−g e_0: this holds at x≠0 by first-step conditioning, and at zero by summing. Also (I−W)e_0=e_0−w. Thus ε(I−W)t=(I−W)(H+gεe_0). Fix the remaining additive constant with t_0=gL. This covers every nonzero ε; the limit ε=0 is singular because nonzero classes can never merge.

When Cε→λ>0, T/C converges to absorption of the continuous-time walk with generator λ(W−I)−g e_0 e_0^T. This follows from C(K−I) convergence and finite-dimensional matrix powers, with killing still only at class zero in the limit. The limiting means are 1 at zero and 1+H_x/λ off zero. For nearest-neighbor rare residues ±1, H_x=x(g−x) for x=0,…,g−1, by the second-difference equation with endpoints zero. At g=5, for example, the signed classes {±1} and {±2} retain distinct scaled means 1+4/λ and 1+6/λ. A coarse zero/nonzero flag cannot recover the clock. At g=2 this is exactly the previous parity bottleneck.

If Cε→0 but ε stays positive, start at x=0. On any fixed time window of length O(C), with probability tending to one no rare driver is drawn. The reset time divided by C therefore converges to Exp(rate g), yet its mean divided by C tends to 1. This generalizes the failure of uniform integrability: a very rare jump out of the distinguished class contributes a nonvanishing mean. It does not mean the limiting law has mean 1.

**Replay.** Solving the full unreduced midpoint transition system numerically matched the exact formulas and transform at z=0.83 in 4,104 cases (g=2,…,10, L=2,…,5, three values of ε and both nearest-neighbor and nonuniform symmetric rare laws). The identities above are algebraic proofs.

**Archive draws.** [March tournament spectral projections](https://github.com/eliottcassidy2000/math/commit/2c2e4917d0f26d05404960fe766560bafb23385f) prompted the exact even-function quotient rather than relying on rapid mixing. [September local Green kernels](https://github.com/eliottcassidy2000/math/commit/8cc2c2b5d745b0ac3556e5886734d61b0b5f97a8) prompted retaining the one marked incoming column. [July dense-core pair lift](https://github.com/eliottcassidy2000/math/commit/29034276205cfd4c1b73b7cca21fbdf7dfb7e8c9) is a contrasting example of distinguishing a pair certificate from a whole bank. These provenance links are analogies, not proof inputs. The next open modeling question is how many residue marks are needed for wide physical intervals; still more distant is any justification on the prime tape.
