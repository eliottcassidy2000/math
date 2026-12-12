# Power-of-two probes certify arbitrary real folded tilts, with a sharp local condition number

This strengthens the sparse-probe part of [Euler's exact classification](https://github.com/eliottcassidy2000/abstract-structures/commit/445e80beabfac063190e2b04ac1ab02f9f6c9749). There is no grid assumption on the proposed tilts. This concerns a fixed depth and calibrated low-frequency multiplier measurements, not the optimized Sobolev rate of [Hadamard's convex-body result](https://github.com/eliottcassidy2000/math/blob/ab86a54e121dce2cd22fdd37adfdd99b2ce04346/research/folded_tilt_universal_sobolev_speed_limits.md).

Work modulo one for the absolute multipliers. Write
```
E(t) = max_{0 <= b < r} prod_i |cos(pi 2^b t_i)|,
Z_b = { (2k+1)/2^(b+1) mod 1 }.
```
Let d(t) be sup-norm circular distance to the finite set of schedules with exactly one coordinate from each Z_b (ordering unrestricted). For arbitrary real tilts, E(t)=0 if and only if d(t)=0. Indeed, each reply b needs a zero factor in Z_b. These sets are disjoint, so the r distinct replies match the r tilts bijectively. If j=2^b u with u odd and j<2^r, the same Z_b tilt kills j. The position of the grid is inferred from the r measurements, not assumed.

**Finite noise guarantee.** Set delta=1/(4*2^r) and P_r=prod_{h=2}^r sin(pi/2^h), with P_1=1. If E(t)<sin(pi delta)^r, then
```
 d(t) <= (4/3)^(r-1) E(t)/(2 P_r).
```
Each probe has at least one tilt within delta of Z_b; otherwise its product is at least sin(pi delta)^r, since distance in phase to a cosine zero is 2^b times distance in tilt to Z_b. The delta-neighborhoods across all Z_b are disjoint (all their centers lie on the 2^r-grid), so there is a unique rounded schedule z. At probe b, the phase distance to a zero for coordinate c<b is 1/2 at z; for c>b it is at least 2^{-(c-b+1)}. Thus all cross distances are at least 2^{b-r}. Rounding by at most delta changes each by at most one quarter of this. Concavity of sin(pi y) on [0,1/2] gives at least 3/4 of the original cross-factor magnitude. Multiply these lower bounds and use sin(pi y)>=2y for the assigned tilt at b. This gives E(t)>=(3/4)^(r-1) P_{r-b} 2^{b+1}|t_b-z_b|, implying the stated bound.

**Sharp infinitesimal loss.** At fixed r,
```
lim_{epsilon -> 0+} (sup_{E(t) <= epsilon} d(t))/epsilon = 1/(pi P_r).
```
Near any exact schedule there is one vanishing factor per row. The signed probe Jacobian there is diagonal after matching, with absolute entries D_b=pi 2^b prod_{c != b}|cos(pi 2^b z_c)|. Its smallest possible entry across all exact schedules and all b is pi P_r, since D_b>=pi 2^b P_{r-b}. Equality is realized at b=0 by picking z_c=1/2-2^(-c-1) for c>=1 and z_0=1/2. Compactness (or the finite bound) places all sufficiently small E in neighborhoods of exact schedules, where the uniform first-order expansion gives the upper limit. Perturbing z_0 alone in the equality example gives the reverse limit; the other probes remain exactly zero. In particular log(1/P_r)=(log 2)r(r+1)/2-(r-1)log pi+O(1), so a small reply is not a depth-uniform certificate of high coordinate accuracy.

The same idea warns against calling a short set of readouts intrinsically well conditioned: a perfect matching between tests and hidden variables proves identifiability, but the cross factors set the inverse precision. No statement about arbitrary spectral norms or a tournament invariant after forgetting the marks follows.

## Replay
Exact modular classifications of all 66,066 grid tuples up to depth 4, plus numerical derivative checks through depth 12:
```js
let count=0,passed=0;
for(let r=1;r<=4;r++){
 const m=2**r;
 for(let n=0;n<m**r;n++){
  let v=n;const a=Array.from({length:r},()=>{const t=v%m;v=Math.floor(v/m);return t});
  const killed=j=>a.some(x=>(j*x)%m===m/2);
  const sparse=Array.from({length:r},(_,b)=>2**b).every(killed);
  const full=Array.from({length:m-1},(_,b)=>b+1).every(killed);
  if(sparse!==full)throw Error('probe mismatch');count++;if(full)passed++;
 }
}
let maxRel=0;
for(let r=1;r<=12;r++) {
 const h=2**(-r-16);
 let p=1, factor=Math.abs(Math.cos(Math.PI*(.5+h)))/h;
 for(let c=1;c<r;c++){
  p*=Math.sin(Math.PI/2**(c+1));
  factor*=Math.abs(Math.cos(Math.PI*(.5-2**(-c-1))));
 }
 maxRel=Math.max(maxRel,Math.abs(factor/(Math.PI*p)-1));
}
if(maxRel>1e-6)throw Error('conditioning slope');
console.log({count,passed,maxRel});
```
