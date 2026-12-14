# All primitive Pythagorean tangents have the same growing layer spectrum

Fix D=2C≡2 mod 4 and a positive primitive triple (a,b,h). For ordered conflicts x²+y²−z²=D, take S=ax+by, V=bx−ay, L=hz−S, and m=max(a,b). Let r_D(L) count 4u²≡D (mod L) for odd L and be zero for even L.

**Exact dictionary and uniform count.** Every positive layer has exactly this common arithmetic filter, independent of the primitive triple. The number of conflicts at height 1≤x,y≤M, with x≠y and z>0, is
```
N_L(M)= r_D(L) sqrt(2M/(mL)) + O_D(r_D(L)),
```
uniform in a,b,h,M,L. At center 23, write κ=2 L(1,χ_184)/(3ζ(2)). The count in 1≤L≤Y is
```
2κ sqrt(2MY/m) + O(sqrt(M/m) log²(2Y) + Y).
```
In particular the asymptotic is uniform over moving tangents with mY=o(M), as Y→∞. The single-tangent band is not a matching, and this makes no claim about overlap across different tangents.

## Every layer in one change of coordinates

Choose an odd integer c≡−b/a mod h² (the denominator is a unit), and write j=(c²+1)/h², an even integer. The inverse integer conditions are S≡cV mod h² and S+L≡0 mod h. Together they force V≡cL mod h. Conversely put
```
V=cL+ht,       S=cV+h²k,
k=(t²−D−jL²)/(2L).
```
The equation V²=h²D+2SL+L² reduces to this expression for k. If k is integral the inverse gives integer x,y,z: the first congruence is immediate and S+L≡(c²+1)L≡0 mod h. If L is even, divisibility by 4 in the numerator would require t²≡D≡2 mod 4, impossible. If L is odd, k is integral exactly when t=2u and 4u²≡D mod L. This proves both directions, with positivity and the physical window imposed afterward. At D=46 the condition becomes exactly 2u²≡23 mod L for every tangent, even when h and L share primes.

## Why changing the tangent costs only the larger leg

Put v=V/h and T=v²/(2L)−L/(2h²)−D/(2L). Then
```
x=aT+(b/h)v,   y=bT−(a/h)v,   z=h(v²+L²/h²−D)/(2L).
```
Within each admissible u residue, v runs on a translated lattice of step 2L. Put R=sqrt(2ML/m). The upper height condition clips |v| at R+O_D(L), uniformly: the coordinate with coefficient m is at least mT−|v|, so a permissible |v| satisfies v²−(2L/m)|v|≤R²+L²/h²+D. Completing this square yields the outer radius R+O_D(L), since L≥1. In the other direction, when T≥0, both coordinates are ≤ m v²/(2L)+|v|. Hence |v|≤R−2L implies both upper bounds (if this interval is nonempty). For |v| above a sufficiently large D-dependent multiple of L both roots and z are positive. The equation x=y is a nonconstant quadratic in v (a≠b), so deleting it costs at most two points. These outer and inner intervals prove the uniform error, even when R is smaller than a constant times L. The logarithmic term and κ then follow from the [center-23 layer Dirichlet series](https://github.com/eliottcassidy2000/math/blob/9dab423a0e32afc849d55aa9427b06fc18480a46/research/square_sum_center23_growing_parabolic_band_count_20261214.md). The case Y=1 specializes to the [nearest layer for every primitive triple](https://github.com/eliottcassidy2000/math/blob/1ff83ec204397c68edbc6ea9332cb647bbf1aade/research/square_sum_every_primitive_pythagorean_tangent_20261214.md).

## Archive draws

- [Simplicial carry fibers](https://github.com/eliottcassidy2000/math/blob/bc93ed6d8204a2a305c9dc163c0c6fd040748a60/05-knowledge/results/simplicial_carry_fiber_prescription_20261210.md): separate the affine lattice coset from its geometric window before summing.
- [Chan–Pak and Moore primitive triples](https://github.com/eliottcassidy2000/math/blob/6b74749cde714f07dbb691743d15f9f31a4706dc/05-knowledge/results/moore_chanpak_primitive_pell_20261207/README.md): keep the actual directional marker when transferring among triples.
- [Gilbreath switch packing](https://github.com/eliottcassidy2000/math/blob/4e46f13bd419d885fe0b33abef3b2a40340c6453/05-knowledge/results/kaczynski_gilbreath_uniform_growing_delay_switch_packing_20261212.md): charge geometric boundary errors one layer at a time; here their number is O(1) per residue, not O(h).

## Exact replay

Compare all ordered root pairs at height 240 across seven tangents and three centers; **569** marked conflicts agree with the inverse.

```js
const M=240,Y=55;
let comparisons=0;
for(const D of [6,14,46]) for(const [a,b,h] of [[3,4,5],[4,3,5],[5,12,13],[7,24,25],[20,21,29],[33,56,65],[119,120,169]]){
 let c=1;while((a*c+b)%(h*h)!==0)c+=2;
 const j=(c*c+1)/(h*h), A=new Set(),B=new Set();
 for(let x=1;x<=M;x++)for(let y=1;y<=M;y++){
  if(x===y||x*x+y*y<=D)continue;
  const z=Math.floor(Math.sqrt(x*x+y*y-D)),L=h*z-a*x-b*y;
  if(z*z===x*x+y*y-D&&L>=1&&L<=Y)A.add([x,y,L].join());
 }
 for(let L=1;L<=Y;L+=2){
  const lo=Math.ceil((-a*M-c*L)/(2*h)),hi=Math.floor((b*M-c*L)/(2*h));
  for(let u=lo;u<=hi;u++){
   const raw=4*u*u-D-j*L*L;if(raw%(2*L))continue;
   const V=c*L+2*h*u,S=c*V+h*h*(raw/(2*L));
   const x=(a*S+b*V)/(h*h),y=(b*S-a*V)/(h*h),z=(S+L)/h;
   if(x===y||x<1||y<1||x>M||y>M||z<=0)continue;
   if(!Number.isInteger(x)||!Number.isInteger(y)||!Number.isInteger(z)||x*x+y*y-z*z!==D)throw Error([D,a,b,L,u]);
   B.add([x,y,L].join());
  }
 }
 if(A.size!==B.size||[...A].some(x=>!B.has(x)))throw Error([D,a,b,A.size,B.size]);
 comparisons+=A.size;
}
if(comparisons!==569)throw Error(comparisons);
```
