# A triangular Markoff–Hurwitz chart thins the chorded Gauss cap to a named diagonal

This joins [Abdón–Oliveira–Capaverde–Pérez–Privitelli, §5](https://arxiv.org/html/2612.27711v1#S5) to the [chorded circle and signed multiplication-page geometry](https://github.com/eliottcassidy2000/math/blob/507d414b5c4a61b2f948fbd3a0fe1f536576ee26/research/hardy-chorded-circle-wedge-prime-sevenfold-seam.md). The paper transports marked monomial values on a torus. This elementary specialization asks exactly what a bounded integer count loses under that transport.

Use a shifted product parameter h≥1, unrelated to the chord length, and set
```
F(x,y) = x² + x²y² + h² − N − 2hxy.
v = xy − h.
```
This is in the paper's generalized fully triangular family when its coefficient restrictions hold. The equation becomes x²+v²=N. The monomial stage is u=xy before shifting to v=u−h. On a finite-field torus it is an exact bijection of the two named monomials plus mixed term; the transformed mixed term is 2hu. When y may be zero and x is a unit, it is a bijection onto all v. For every odd p with p∤(N−h²), the equation F=0 itself forces x to be a unit modulo every p^k (reduce at x=0). Its full count modulo p^k therefore equals the circle count with x unit, for every k. In contrast, the image over the integers with x>0 is exactly the marked congruence x | v+h; forgetting this congruence produces the wrong height count. The congruence, not just the transformed radius, must travel with the chart.

## Exact chord-cap count
Let R,h be positive integers with 2h≤R, and impose 0<v<x, x+v>R, x²+v²≤R². The chord forces x>R/2≥h. Since 0<v<x and v≡−h mod x, the only possible lane is v=x−h (equivalently y=1). Thus the marked cap has exactly
```
floor((h + sqrt(2R²−h²))/2) − floor((R+h)/2)
```
points. The first floor solves x²+(x−h)²≤R² and the second removes x≤(R+h)/2. This is ((sqrt(2)−1)/2)R+O_h(1) at fixed h, instead of (π/8−1/4)R²+O(R) for the unmarked cap. The unmarked leading term is the octant area minus the half of the quarter chord triangle, and the O(R) bound follows by counting boundary unit squares. At h=1 the checked counts at R=144 and R=1440 are 30 and 298.

A stronger finite recovery law holds: every cap site (x,v) has the unique least positive mark h=x−v. A bank 1≤h≤D≤R/2 therefore covers exactly D disjoint diagonal lanes. Summing the floors gives
```
((sqrt(2)−1)/2) DR + O(D + D³/R).
```
Indeed the linear h term cancels between the floors and the square-root correction is O(h²/R). For sublinear D this bank retains a vanishing fraction of the cap as R grows. No count asymptotic for a single marked chart can replace measuring the occupancy across the marks. This is the same *type* of missing information as a carried address in the signed Collatz wedge, and it precedes the [separate orientation loss for Chan–Pak Hamilton counts](https://github.com/eliottcassidy2000/abstract-structures/blob/3e47704c84d60703f92b19dfeffee29a00c5c2d6/abstract-concepts/chorded-cap-balanced-fibers-cospectral-hamilton-gap.md). It does not supply a first orbit crossing, a Hamilton spectrum theorem, or a smaller Gauss error term.

## Replay
```js
for (let R=2; R<=140; ++R) {
  const count=Array(R+1).fill(0);
  for (let x=1;x<=R;++x) for (let v=1;v<x;++v)
    if (x+v>R && x*x+v*v<=R*R) ++count[x-v];
  for (let h=1;2*h<=R;++h) {
    const a=Math.floor((h+Math.sqrt(2*R*R-h*h))/2)-Math.floor((R+h)/2);
    if (count[h]!==a) throw [R,h,count[h],a];
  }
}
for (const p of [3,5,7,11,13]) for(let k=1;k<=(p<6?3:2);++k) {
  const q=p**k;
  for(let h=1;h<=4;++h) {
    const a=new Uint32Array(q), b=new Uint32Array(q);
    for(let x=0;x<q;++x) for(let y=0;y<q;++y) {
      ++a[(x*x+(x*y-h)**2)%q];
      if(x%p) ++b[(x*x+y*y)%q];
    }
    for(let N=0;N<q;++N)
      if((N-h*h)%p && a[N]!==b[N]) throw [p,k,h,N];
  }
}
```
The checks cover 4,900 cap counts and 1,944 modular counts.
