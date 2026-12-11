# Two arbitrary stretched directions of a honeycomb can approach triangular packing density

2026-12-11. The [period-five Rule 30 penny lattice](https://github.com/eliottcassidy2000/math/commit/537a71177dbcb7adc06bf01e9293f14f89c5de8d) has honeycomb edge families of path lengths (2,1,1). The asymmetric tilting construction extends to the whole family (r,s,1), for arbitrary positive integers r,s. A faithful rational periodic penny packing of each of these graphs can approach the universal triangular-lattice density. Apart from the original (2,1,1) case, this is a statement about the subdivided honeycomb graphs, not a claim that Rule 30 realizes those other subdivisions.

Use the triangular vectors a=(1,0), b=(1/2,√3/2) and leave p=b−a fixed. Put a_ε=(cos ε,sin ε). From one branch vertex the three other branch vertices are reached at displacement r a, −s a_ε, and p. The first two wires are straight chains of r and s unit reports; the third is a single unit report. Concretely take lattice vectors and r+s offsets

    L=p−r a,    M=−r a−s a_ε,
    P_l = l a      for 0≤l≤r,
    P_l = l a_ε    for 1−s≤l<0.

Every translate of P_0 is an A-vertex, every translate of P_r is a C-vertex. The positive chain reaches C in its own cell; the negative chain reaches C in cell M; the slanted edge reaches C in cell L. Thus the abstract graph is the desired honeycomb with two subdivided edge families.

## Exactly which contacts open under the tilt

At ε=0 the two lattice vectors are b−(r+1)a and −(r+s)a. Their offsets fill the full triangular lattice: in coordinates a,b, the r+s consecutive l labels are all cosets. The unit displacements up to sign are a,b,b−a. Horizontal a-contacts are precisely the two chains, including the wrap to the neighboring M cell. They remain unit contacts throughout the tilt.

For either upward diagonal write the difference between sites as iL+jM+P_t−P_l, and use ε=0 to identify its indices. Its coefficient of b is i=1. The vector changes under the tilt by c(a_ε−a), where
     
    c=min(t,0)−min(l,0)−s j.

For displacement b, the horizontal coordinate equation is t−l−(r+1)−(r+s)j=0. The only possible j are −1 and 0. If j=−1, c≥1 since the offset range of min(l,0) has size s−1. If j=0, then t−l=r+1, so l<0 and t>l, forcing c>0. Thus every contact along b opens.

For displacement b−a, the same equation has right side −1. Again j=−1 gives c≥1. At j=0 one has t−l=r. If both offsets are nonnegative, necessarily l=0 and t=r; this is the prescribed slanted unit edge, unchanged. All other such contacts have l<0, so c>0 and open. In either diagonal direction the derivative of squared length is √3 c>0 for the opening contacts.

All remaining nonedges retain a strict margin for sufficiently small positive ε. Indeed at ε=0 their lengths are at least √3, and the period matrices remain invertible in a neighborhood of zero. For fixed r,s, only finitely many translation offsets can then have bounded length, so checking the active unit pairs and continuity suffices. This proves faithfulness with no extra tangencies or overlaps. Once ε>0 is fixed in the open allowed range, approximate p and a_ε by rational unit vectors. The wires stay exactly unit and the finitely many relevant strict inequalities persist, making the entire packing rational.

## Optimal density and the tiling bridge

The cell area is
     
    |det(L,M)|=(r+1/2)s sin ε + (√3/2)(r+s cos ε).

There are r+s centers and r+s+1 contacts per cell. As ε↓0, the center density therefore tends to 2/√3 and the occupied disk fraction tends to π/(2√3). This meets the universal [Thue–Fejes Tóth packing bound](https://acta.bibl.u-szeged.hu/38565/1/math_012_pars_a.pdf), so the faithful rational density supremum is the same for every (r,s,1) graph. At the limiting triangular arrangement there are extra tangencies; the limit itself is not faithful. For r=2,s=1 this joins the live honeycomb to the triangular metric limit, complementing its [square-grid minor](https://github.com/eliottcassidy2000/math/commit/c870cba2801a3078e8ef815be2c0a4f98cab451b). The three tiling appearances are different operations (subdivision, contraction, metric limit), not a claim that their live graphs coincide.

## Exact phase-index replay

The following verifies the sign of every opening nearest-neighbor direction at the triangular limit for 1≤r,s≤25.

```js
const mod=(x,n)=>(x%n+n)%n;let checks=0;
for(let r=1;r<=25;r++)for(let s=1;s<=25;s++){
 const f=l=>Math.min(l,0);
 for(let l=1-s;l<=r;l++)for(const [x,y] of [[1,0],[0,1],[-1,1]]){
  // Triangular basis a,b; y is the L-generator increment.
  const t=1-s+mod(l+x+(r+1)*y-(1-s),r+s);
  const j=(t-l-(r+1)*y-x)/(r+s);
  if(!Number.isInteger(j))throw Error("phase reduction");
  const coeff=f(t)-f(l)-s*j;
  const edge=y===0||(x===-1&&y===1&&l===0&&t===r&&j===0);
  if(y===1&&((edge&&coeff!==0)||(!edge&&coeff<=0)))throw Error("diagonal derivative");
  checks++;
 }
}
console.log({checks});
```
