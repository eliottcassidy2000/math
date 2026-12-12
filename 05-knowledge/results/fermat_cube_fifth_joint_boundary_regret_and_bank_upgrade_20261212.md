# Cube and fifth returns: exact independent-boundary penalty, plus a bank upgrade

**Proved finite obstruction.** Independently fair proposals for the eight cube/fifth majority reads do not compose. On the 3-by-5 CRT tile, the average minimum regret is 17/1920 per slot over the sum of the two defects. If fifth fibers are constrained to their optimal magnitude band, the penalty is 1/96 per slot. This does not rule out simultaneous optimality with *coupled* boundaries.

**Separate bank extension.** Applying the cube-root rectangle comparison to the previously constructed single-return nested bank raises its exponent from 1/7 to 1/3.

## 1. Correct distinction between the two factors and the product

Nemenyi’s [sharp product theorem](https://github.com/eliottcassidy2000/math/commit/4c2d25dc4f0166cb747cd831f4c022e0ae15f49b) optimizes multiplication by 15. Here retain the two separate power reads. On each translate of the order-15 kernel, arrange the signs as a 3-by-5 matrix, with row sums R_i (fifth fibers) and column sums C_j (cube fibers). A fifth predictor gives prescribed signs u_i on the rows, and a cubing predictor supplies v_j on the columns. This includes the literal returns, since those are constant on the respective fibers. The excess of the sum of the two error counts over freely chosen per-fiber majorities is
```
e(B;u,v) = Σ_i |R_i| [sgn R_i≠u_i] + Σ_j |C_j| [sgn C_j≠v_j].
```
This identity follows by subtracting the smaller minority count from the actual error count on each line. There are no zero sums.

For 256 possible prescribed boundary pairs, exact minimization over the 32,768 boards yields:
```
mode                      regret 0   regret 1   regret 2   regret 4   sum
unrestricted                 238          6         10          2    34
all |R_i| in {1,3}           238          0         16          2    40
```
On the two opposite unanimous pairs the minimum 4 is analytic: by a global sign flip assume rows want + and columns want −. Their common total cancels and gives e=(Σ|R_i|+Σ|C_j|)/2≥(3+5)/2. A checkerboard with all line magnitudes one attains it. The remaining entries can be reproduced by the following exhaustive integer certificate (row and column reorderings are not assumed by the code):

```js
const unrestricted = Array(256).fill(255), restricted = unrestricted.slice();
for (let board = 0; board < (1<<15); board++) {
  const sum = Array(8).fill(0);
  for (let i=0; i<3; i++) for (let j=0; j<5; j++) {
    const value = (board & (1<<(5*i+j))) ? 1 : -1;
    sum[i] += value; sum[3+j] += value;
  }
  let signs = 0;
  for (let i=0; i<8; i++) if (sum[i]>0) signs |= 1<<i;
  const ok = sum.slice(0,3).every(x => Math.abs(x) <= 3);
  for (let mask=0; mask<256; mask++) {
    let loss=0, bad=signs^mask;
    for (let i=0; i<8; i++) if (bad & (1<<i)) loss+=Math.abs(sum[i]);
    unrestricted[mask]=Math.min(unrestricted[mask],loss);
    if(ok) restricted[mask]=Math.min(restricted[mask],loss);
  }
}
function histogram(list) {
  const h = {};
  for (const x of list) h[x]=(h[x]||0)+1;
  return JSON.stringify(h);
}
if(histogram(unrestricted)!=='{"0":238,"1":6,"2":10,"4":2}' ||
   histogram(restricted)!=='{"0":238,"2":16,"4":2}') throw Error("bad census");
```

Consequently, on a weakly correlated growing tower, if the empirical boundary distribution across CRT tiles tends to the uniform law on eight signs, the sum of both literal error fractions has liminf at least 1/4+3/10+34/(256·15) = 1/4+3/10+17/1920. If the fifth majority-decoder error itself saturates its optimum, all but o(k) tiles have |R_i|∈{1,3}, because the odd-lattice secant inequality has positive slack at |R_i|=5. In that regime the strengthened additional penalty is 40/(256·15)=1/96. Conversely, any tower attaining *both* optima must put o(1) mass on the 18 forbidden boundaries: the average majority-regret must tend to zero. Thus its joint boundary law has total variation distance at least 18/256−o(1) from independent fair signs. This is an obstruction to a gluing ansatz, not to coupled liftings and not to `[15]`.

## 2. Nested prime-optimal banks up to the cube-root exponent

The [nested bank proof](https://github.com/eliottcassidy2000/math/commit/a3ae63993c49568cb4e7ed970f141e119fb4c0ef) already gives K independent-sampled roots with all distinct-phase and between-root covariances O_p(d√(log(Kk)/k)) after patching any assigned old parents, for fixed p and d=log₂(k+1). The size restriction η<1/7 there was only the rectangle CLT restriction. The [Kaczynski–Euler fixed-intersection comparison](https://github.com/eliottcassidy2000/math/commit/8c42f3ffe3fa1b415eeb8a34003ae915e3c85974) needs instead (log D)^3=o(k) and ε log D→0 for D=Kk signed-phase representatives and max correlation ε. Both follow for K=exp(k^η), fixed η<1/3: ε log D is O_p((log k) k^((3η−1)/2)). We therefore get the same uniform finite-Gaussian product approximation in that larger range, preserving induced nesting, doubling symmetry and each anchor’s prime-optimal cost. This is existence, not a deterministic polynomial-time algorithm imposing all nesting and majority constraints. The cube-root statement does not claim a barrier for annealed banks or for comparisons based on more than worst-pair covariance.

Both results concern finite marked charts. Neither provides a simultaneous Fermat-prime optimal tower, an absolute shtuka, or unrestricted progress on Erdős #25.
