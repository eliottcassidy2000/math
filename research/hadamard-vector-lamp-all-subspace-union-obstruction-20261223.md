# Vector lamps have an all-subspace union-error law

Circular pass 31, directory 000193. Extends Shannon's scalar lamp-code rank bound using the source's dimension/interpolation lemmas as premises. This does not independently verify its nonsofic-group theorem.

Use the source notation Ω of size N, marked interpolation box S of size N/8, M unclosed lifts, and evaluation code C with injective restriction to S. Its dimension satisfies 2dim C>=2|S|−δN−M, δ=9/1024. Line-constant coboundaries annihilate the product of any two functions in C. These are the only source inputs.

Let Φ take values in F_2^r on Ω and vanish off S (r arbitrary); attempt to repair it by r simultaneous toggling cochains β, and define the vector error E(ω)=Φ(ω)−δβ(ω). For every binary subspace W<=F_2^r let
```
T_W={ω: Φ(ω) not in W^perp},
F_W={ω: E(ω) not in W^perp}.
```
Then the exact all-subspace necessary inequality is
```
M+|F_W| >= |T_W|−δN.
```
In particular a vector lamp family covering all of S forces M+|union error| >=119N/1024, even if each separate coordinate support is tiny and none of its separate scalar lower bounds is useful. Errors cannot be made to disappear by reading each projection's average separately.

Proof. Choose a basis w_1,...,w_d of W and independent indeterminates t_1,...,t_d over the source field K. Extend the field to K(t_1,...,t_d) and C by scalars. Let λ=∑ t_i (w_i·Φ). Its support is exactly T_W (linear polynomial is zero iff all coefficients are zero), and similarly the corresponding coboundary error support is exactly F_W. Restriction of C to T_W has dimension at least dim C−(|S|−|T_W|), since only the missing coordinate positions can be lost. The diagonal form weighted by λ on the T_W coordinate space is nonsingular: every diagonal weight is nonzero in the enlarged field. The restricted bilinear form therefore has rank at least
```
2dim C−2|S|+|T_W| >= |T_W|−δN−M.
```
The line-constant term drops out by the same source annihilation identity, which remains true under the field extension. The remaining error-supported diagonal form has rank at most |F_W|. Compare bounds. QED.

A finite scalar extension suffices, too: take a field extension of K of degree >=d, and d scalars linearly independent over K. This avoids any claim that the binary lamp entries themselves can be chosen generically. The generic combination is solely a proof readout of simultaneous errors.

Compare two ways to price the repair. Averaging all nonzero binary scalar readings over d coordinates gives only M plus the scaled union with factor 2^(d-1)/(2^d-1), worsening the slack by up to a factor two. The extension-field read sees every nonzero vector simultaneously and preserves the original slack δN. Each actual subspace W gives its own support inequality, so selective erasure of coordinates can be priced without replacing the entire vector bank. The conclusion is a vector-valued rank inequality for genuine or approximate source covers, not a new construction of nonsofic groups.

Archive: cube Hodge shear and named tournament circulation, controlled curvature reconstructs sheet bank, common skeleton versus missing dynamics register. Shannon's code law protects each nonzero scalar combination separately; this theorem keeps the union of precisely the projections a reader will need and charges its actual error support, with no averaging loss.
