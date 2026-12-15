# The pair design forces extra single-star charges: the 51-move cap is 774

Combine the [716–777 pentagon-occupancy screen](https://github.com/eliottcassidy2000/math/blob/87166b479c96505316047a2dd455b1ae567df10f/research/moore-ferrers-pentagon-occupancy-integer-degree-screen.md) with [integer residuals after the mover projection](https://github.com/eliottcassidy2000/abstract-structures/blob/5da11ad4c0b659cdee1e4625d69414f719b18617/abstract-concepts/moore57-integer-residual-after-mover-projection.md) and the [overlap adjacency calculation](https://github.com/eliottcassidy2000/math/blob/6e91ca72b75c966e4bb864d888b434ebb7f57348/research/moore57-overlap-adjacency-and-integer-projected-screen_20261215.md). A conditional repair with 51 pins still must be all moved, but now must leave **716–774 sites**. In particular, 775 is impossible. The overall conditional interval 51–56 does not change.

## Pair incidence strengthens the count of single-star sites

Let q=r−292 be the overlap credit for r survivors, t the largest moved-star overlap, and h the number of repeat sites. At a repeat site write a=t_v−1 in [1,t−1]. The two pair-design moments give sum a=q and sum a²=2550−q, since every pair of the 51 independent moves has exactly one common neighbor. The secant inequality (a−1)(a−(t−1))≤0 yields
```
h ≤ floor(((t+1)q−2550)/(t−1)).
```
Thus of the 3199−r deleted nonmovers, at least 3199−r−min(q,h_max) lie on the single-star grid. This extra charge uses the second pair-design moment instead of assigning every duplicate to its own repeat site.

## Charge integer moments on the named sites

Take x=1_R, z=1_M, H=A+8I, y=Hx, w=Hz and s=sum_R y, an even integer. Put λ=r/349. With H²=15H+J, xᵗHz=0 and zᵗHz=408, direct expansion gives
```
||y+λw−8λ·1||² = 15(s−8λr).
```
On survivors this residual is y−8λ. At specified s, its minimum squared mass comes from integer y entries within one of each other. On single-star deleted sites it is y−7λ, and each site pays at least dist(7λ,Z)². On all other sites we charge only zero. This is a relaxation, so failing the test certifies that no such remainder exists.

The exact replay uses s≥14r+6q from overlap credit, s≥8λr from the two-set spectrum, and the pentagon-occupancy inequality from the linked proof with j=floor((s−8r)/r). All arithmetic relevant to the residual and comparison is integral after multiplying by 349². No girth-seven bound is used.

```js
const feasible=[];
for(let r=716;r<=775;r++){
 const q=r-292, rem=(7*r)%349, dist=Math.min(rem,349-rem);
 const s0=Math.max(14*r+6*q,Math.ceil(8*r*r/349));
 for(let t=6;t<=12;t++){
  if(t*q<2550 || q<(t-1)+t*(51-t)) continue;
  const n1=3199-r-Math.min(q,Math.floor(((t+1)*q-2550)/(t-1)));
  for(let s=s0+(s0%2);s<=65*r;s+=2){
   const d=s-8*r,j=Math.floor(d/r);
   if((3*j*j-j+1)*d+(1-2*j**3-j*j+j)*r>r*r) break;
   const R=BigInt(r), S=BigInt(s), C=8n*R, L=349n;
   const a=Math.floor(s/r), e=s-r*a;
   const inside=BigInt(r*a*a+(2*a+1)*e)*L*L-2n*C*S*L+R*C*C;
   const exact=15n*(S*L-C*R)*L;
   if(exact>=inside+BigInt(n1*dist*dist)){feasible.push([r,t,s]);break;}
  }
 }
}
if(Math.min(...feasible.map(x=>x[0]))!==716 ||
   Math.max(...feasible.map(x=>x[0]))!==774)throw feasible;
```

The Ferrers link is the difference between summing a placement count and keeping the exact multiplicity marks that determine which integer grid an entry occupies. Passing the replay does not certify a graph or repair.
