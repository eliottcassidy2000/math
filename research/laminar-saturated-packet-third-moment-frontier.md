# The sharp third moment at fixed second moment for saturated laminar packets

**Dec 12, 2026.** For a laminar packet let H be its positive read and Z its total load mass. Assume **every carrier is saturated**: the total load mass in its subtree equals its Haar mass. Put S=E[H²]/Z, so 1≤S≤2. The sharp upper envelope is
```
E[H³]/Z ≤ 3 S − 2(2−S)^(3/2).
```
This is a conditional moment frontier, different from the [unconditional geometric convex-order bound](https://github.com/eliottcassidy2000/math/commit/63af1b0c8f0bb057354a080b5bacbac073402942). At a prescribed 1<S<2, one initial load √(2−S) and a surviving near-exponential subtree approach the envelope. A homogeneous geometric packet generally does not. This controls only the tracked positive read of the saturated packet, not untracked overlaps or the full Erdős #25.

## Induction: two deficits

On a saturated root of conditional Haar mass one, let x be its own load. The immediate subtrees occupy total mass s=1−x, since each is saturated. On the root the read has the form x+V, where V vanishes outside those subtrees and has mean s. Write
```
d = 2 − E[H²],    T = 3 E[H²] − E[H³],
e = 2s − E[V²].
```
For each child use the analogous conditional deficits d_i,T_i. With child weights s_i, e=∑s_i d_i. Direct expansion gives
```
d = x²+e,
T = 2x³+3xe+∑ s_i T_i.
```
Leaves have x=1, d=1 and T=2. The first identity inductively gives d≥0; E[H]=1 gives d≤1. Inductively T_i≥2d_i^(3/2), so Jensen bounds their sum by 2e^(3/2)/√s when s>0. Finally, for x,e≥0,
```
(x²+e)^(3/2) ≤ x³ + (3/2)xe + e^(3/2).
```
Integrate √(x²+t)≤x+√t over 0≤t≤e to see this inequality. Since s≤1, these give T≥2d^(3/2), which is the stated result. For a forest, divide by its total mass Z (the mass of the union of its roots) and apply Jensen once more across roots.

Infinite or countable depth with subtree decomposition is obtained by replacing the first omitted subtrees by saturated leaves. This preserves all ancestor masses. The measure of the omitted-root union tends to zero because its mass equals the corresponding omitted load mass. Along a finite exhaustion this gives convergence in probability; the approximants are bounded by H+1, whose third moment is finite by the unconditioned convex-order bound. Thus the moments converge. One may also truncate countably many siblings via the same replacement.

## Sharpness

On one small root take constant first load x and retain mass 1−x in children supporting a saturated geometric packet with parameter ε. The normalized read is x+Bernoulli(1−x)Y_ε with Y_ε=ε Geom(ε), the indicator independent of that packet. Its second deficit is d=x²+(1−x)ε. For each prescribed d∈(0,1) and 0<ε<d, there is a root x∈(0,1) solving this equation, and x→√d as ε↓0. The third moment then tends to
```
x³+3x²(1−x)+6x(1−x)+6(1−x)=6−3d−2d^(3/2).
```
The endpoints are understood by taking the near-exponential limit at S=2 and the constant load one at S=1. On measurable carriers the stated S can be held exactly; on dyadic cylinder packets retention fractions can be approximated with saturation restored by adjusting the parent load, giving the same sharp frontier in the closure. The root mass can be taken arbitrarily small without changing either normalized moment.

## Exact replay

Generate 5,000 saturated finite trees with rational transition masses and compare the frontier by squaring the nonnegative quantities:
```js
const L=10n, D=10n**12n;
let seed=248162;function next(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n;}
function tree(depth,h=0n,w=D){
 let x=BigInt(depth?next(11):10),b=h+x,stop=w*x/L;
 let out=[stop*b*b,stop*b*b*b];
 if(depth&&x<L){
  let rest=w*(L-x)/L,k=BigInt(next(11)),lw=rest*k/L;
  for(const v of [tree(depth-1,b,lw),tree(depth-1,b,rest-lw)]){
   out[0]+=v[0];out[1]+=v[1];
  }
 }
 return out;
}
let checks=0;
for(let i=0;i<5000;i++){
 const [m2,m3]=tree(6),d=2n*D*L**2n-m2,e=3n*L*m2-m3;
 if(d<0n||e<0n||D*e*e<4n*d*d*d)throw Error([i,String(d),String(e)]);
 checks++;
}
console.log({checks});
```
