# Same-mark square-sum lifts repel in height and angle

Fix D=2C nonsquare. For full marks (x,y,z) mod N, write A=max(x,y) for the positive physical root height, R=sqrt(x²+y²), θ=atan2(y,x). Two **distinct** positive ordered conflicts P,Q at the same full mark satisfy
```
A(P) A(Q) ≥ N²/(2 gcd(N,2)) − D/2.
```
If their radii have ratio in [1/2,2], and N²>3D, they also satisfy
```
|θ(P)−θ(Q)| ≥ N / sqrt(R(P)R(Q)).
```
Consequently **each** full mark has O_C(1+M/N) positive lifts through root height M. This is a uniform multiplicity cap, separate from the [linear combined height capacity and superquadratic first-lift obstruction](https://github.com/eliottcassidy2000/math/blob/38be4193fd817d3f9f9ed61674e800bdf6865c56/research/ramanujan_square_sum_marked_lift_liouville_height_obstruction_20261214.md). It makes no claim about closing the first-lift gap.

## The missing Lorentz null direction

Set F(v)=x²+y²−z² and B(P,Q)=xx′+yy′−zz′. Put J=D−B(P,Q). Since Q−P=Nw, polarization gives 2J=N²F(w). When N is odd the integer F(w) must be even, so any nonzero J has |J|≥N²/gcd(N,2).

There is no zero case. If J=0 then w is a nonzero integral null vector orthogonal to P. Writing w=(a,b,c), we get a²+b²=c² and xa+yb=zc, so (xb−ya)²=Dc². Here c≠0 because w is nonzero, contradicting nonsquareness of D.

For positive conflicts, both xx′+yy′ and zz′ lie between 0 and 2A(P)A(Q). Thus |B(P,Q)|≤2A(P)A(Q). Combining with |J|≤D+|B(P,Q)| gives the product bound.

For comparable radii R,S, write
```
J = RS(1−cos(θ−θ′)) + D − (RS−zz′),
D ≤ RS−zz′ ≤ D(R/S+S/R) ≤ 5D/2.
```
The lower bound follows by squaring RS−D≥zz′ (difference of the squares D(R−S)²). The upper follows by rationalizing RS−zz′. In particular J≥−3D/2. Once N²>3D, the gap in the allowed nonzero J values forces J>0. It also gives RS(1−cos(θ−θ′))≥J≥N²/2, proving the angular separation. Pack angles in each radial dyadic annulus to get O(1+R/N) per annulus. The height-product result gives at most one point altogether at radii below a sufficiently small constant multiple of N, and summing the annuli above that radius gives O(1+M/N). The finitely many smaller N (bounded in terms of C) are covered by the [global linear count](https://github.com/eliottcassidy2000/math/blob/f816b761b24f883ce7f22115459dfe0af245911a/research/square_sum_actual_conflict_radial_density_all_tangents_20261214.md).

## Quadratic order is attained for a second lift

Pick a fixed sufficiently large odd y and x=(y²−D−1)/2, z=x+1. For every N the upper shear preserves the full mark and sends this seed to
```
(x+2Ny+2N², y+2N, z+2Ny+2N²).
```
Direct substitution verifies the formula. The product barrier says the first **different** positive lift of the seed's mark has height Ω_C(N²) with this seed fixed. This formula gives a second positive lift at O_C(N²), so the order for that mark is exact. It already has a first lift at a fixed height: this does not contradict the much higher first-lift cost of other marks.

Archive comparisons: the [cyclic conjugacy lift](https://github.com/eliottcassidy2000/abstract-structures/blob/0a74db7f59b01ae1c257dc97a60df31fb2fcffc5/abstract-concepts/square-sum-periodic-palette-conjugacy-lift.md) distinguishes marked reachability from a height estimate; the [tangent Pell orbits](https://github.com/eliottcassidy2000/abstract-structures/blob/9c5b312d58564489d1d2069f174167f9571f1b65/abstract-concepts/square-sum-pythagorean-tangent-pell-orbits.md) vary tangents with an edge fixed, whereas here both edges vary at fixed mark; the [primitive Moore and Chan–Pak triples](https://github.com/eliottcassidy2000/math/blob/6b74749cde714f07dbb691743d15f9f31a4706dc/05-knowledge/results/moore_chanpak_primitive_pell_20261207/README.md) show why retaining the actual arithmetic coordinate matters when two views share a quadratic form.

### Replay

The test checks 1179 same-mark pairs, including the exact height product and quantization of J. Only the angle check uses floating-point arithmetic.

```js
let checked=0;
for(const D of [6,10,46])for(const N of [7,11,23,37]){
 const q=x=>(x%N+N)%N, bank=new Map();
 for(let x=1;x<=360;x++)for(let y=1;y<=360;y++){
  if(x===y||x*x+y*y<=D)continue;
  const z=Math.floor(Math.sqrt(x*x+y*y-D));
  if(z*z!==x*x+y*y-D)continue;
  const mark=[q(x),q(y),q(z)].join(), A=Math.max(x,y),R=Math.hypot(x,y);
  for(const [u,v,w,B,S] of bank.get(mark)??[]){
   const J=D-(x*u+y*v-z*w);
   if(!J|| (2*J)%(N*N) || A*B<(N*N-D)/2)throw Error([D,N,mark,J]);
   if(N*N>3*D&&Math.max(R,S)<=2*Math.min(R,S)){
    const angle=Math.abs(Math.atan2(y,x)-Math.atan2(v,u));
    if(angle+1e-14<N/Math.sqrt(R*S))throw Error([D,N,angle]);
   }
   checked++;
  }
  if(!bank.has(mark))bank.set(mark,[]);
  bank.get(mark).push([x,y,z,A,R]);
 }
}
if(checked!==1179)throw Error(checked);
```
