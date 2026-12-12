# The near-complete inverse-damage endpoint has its own avoided crossing

Complement to the [low-noise interior crossover](https://github.com/eliottcassidy2000/math/commit/2aac4258d13221d70e524afd2ceb25d14078872f). Use true-switch units in the [seven-state generator](https://github.com/eliottcassidy2000/math/commit/0f2e920b15f77c7920f72018401b602aa383a924). Let r be the noise ratio, Lambda(theta) the Perron root of Q+theta diag(reward), and I its occupation rate function.

For fixed r>0,
```
I_r(1−delta)=1−2 sqrt(delta)+(2r−1/r)delta+O_r(delta^(3/2)).
```
The first noise-dependent coefficient changes sign at r=1/sqrt(2). In the joint endpoint regime delta->0 and r/sqrt(delta)->eta finite, the uniform formula instead is
```
I_r(1−delta)=1−sqrt(delta)*J(eta)+o(sqrt(delta)),
J(eta)=min_(t>0) [t+1/t−eta/2+sqrt(1/t²+eta²/4)].
```
The coefficient decreases continuously from 2 sqrt(2) at eta=0 to 2 as eta increases without bound.

Proof. Keep both reward-one states H=(Z03,Z30) and write Lambda=theta+xi, D=diag(1−reward_L) on the complementary states L. Schur elimination makes xi the top eigenvalue of
```
Q_HH+Q_HL(theta D+xi I−Q_LL)^(-1)Q_LH.
```
Here Q_HH=diag(−1,−1−r), and Q_HL D^(-1) Q_LH is the all-ones 2 by 2 matrix: each high state goes to its one-run phase at rate one and returns from either phase to each high state with rate 1/3, across reward gap 1/3. In the top state's second-order diagonal coefficient, the O1 diagonal gives −3r and the O1-to-O2 transition +r; off-diagonal first-order mixing gives 1/r. Hence Lambda=theta−1+theta^(-1)+(1/r−2r)theta^(-2)+O_r(theta^(-3)). Optimize at theta=delta^(-1/2)+O_r(1).

If r is O(sqrt(delta)), keep the full leading 2 by 2 matrix. Its eigenvalue is −1−r/2+1/theta+sqrt(theta^(-2)+r²/4)+O(theta^(-2)), uniformly in bounded r. The error follows by sandwiching the two Schur matrices entrywise by O(theta^(-2)) perturbations; both off-diagonal entries are comparable to 1/theta. In the Legendre optimization take theta=t/sqrt(delta). Bounded theta stays away from the limiting optimum one, while for large theta the Z03/O1 principal block gives Lambda>=theta−1+c/theta uniformly near r=0. Together with Lambda>=theta−1 this confines t to a compact positive interval. This proves the crossover. For fixed t the bracket decreases with eta and lies between t+1/t and t+2/t, giving the endpoints.

## Exact zero occupies a different block

The killed block on (Z00,Z33,O0) has top eigenvalue −a(r), the least positive root of
```
(1+r−a)^2 (1−a) − (1−a)/3 − 2(1+r−a)/3 = 0.
```
It is the long-window macroscopic-zero exponent. It is strictly increasing and strictly below both r and one: increasing r adds killing to two states of the irreducible block, while killing is bounded by r and not constant, and the Z33 diagonal −1 has positive return excursions. In particular macroscopic zero decays more slowly than literal exact zero, whose exponent is r. The weak-noise expansion is a(r)=2r/3+O(r²) from the equality-sector invariant law; the cubic gives 1−a(r)~2/(3r) at large r. These are ideal-chain endpoint rates, not a microscopic uniform scaling claim.
