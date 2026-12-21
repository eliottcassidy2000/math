# The nonhalting minima at depths ten and eleven are unrestricted

At relation depth **10** the minimum is **840** and at **11** it is **1008**, among *all* finite marked models. Thus the main parity formulas in fact hold at every L≥10, using [the depth-twelve bridge](https://github.com/eliottcassidy2000/math/blob/a25b38a15a50f87bab1cc1b6da33df83c7f7b624/research/triangular-halting-clock-depth-twelve-presentation.md). Euler obtained 1008 among [genuine quotients](https://github.com/eliottcassidy2000/math/blob/075a8b1510174c134c26fa3bf6155b167b6b8417/research/euler-triangular-depth-eleven-exact-genuine-quotient-minimum.md); allowing the extra register does not lower the bound, but gives a new minimizer. Its projected rotation order is six, its Eisenstein ideal has norm seven, and its surviving central register has order four. It ties 6·8·21 by 6·6·7·4. Thus minimum *size* cannot tell the genuine-quotient and nonquotient models apart.

## Classify all competitors by a small lifted ideal

By the [depth-eleven universal group](https://github.com/eliottcassidy2000/math/blob/e2cdc81e2ea4110e71b86629f44b1531f5f9627c/research/triangular-clock-universal-depth-ten-eleven-group.md) and its [forced commutation](https://github.com/eliottcassidy2000/math/blob/main/research/triangular-clock-depth-eleven-translations-commute.md), the translation lattice of the universal group is Z⁴. In coordinates (d,z,s), with z=x+yζ and s the signed a-count, it is precisely
```
Λ = {(d,x+yζ,s): s≡d mod 2, s≡x+y mod 3}.
```
The six a-conjugates have these congruences; their first three generate the quotient in (d,z), and a full sweep (ab)^6 gives the vertical (0,0,6), proving equality. Conjugation by b acts by (d,z,s)↦(−d,ζz,s).

In a finite model b still has order six modulo the image of the translation lattice: if b^j were there for a proper divisor j of six, its commutator with a, of length at most eight, would vanish, contrary to the actual clock. Thus the model order is six times the index of an invariant lattice K⊂Λ. Project K to (d,z). It splits as mZ⊕I for an Eisenstein ideal I: the polynomials X+1 and X²+X+1 have integral Bezout identity (X²+X+1)−X(X+1)=1, giving the two projectors. Write the vertical intersection as 6kZ, k≥1. Then K is the graph of a linear s-character from mZ⊕I to Z/(6k), subject to the two displayed congruences. Invariance forces
```
s(m,0) = a ∈ {0,3k},           a≡m mod 2;
s(0,h+yζ) = b ∈ {0,2k,4k},    b≡h+y mod 3.
```
The second character factors through I/(ζ−1)I≅C₃; on (h+yζ)(u+vζ) its value is b(u+v). Conversely any such data give an invariant K. The index is k·m·N(I), so the search runs over (m,h,y,k,a,b), at exact order 6km(h²−hy+y²).

## Exact finite replay

A breadth-first word search in (j,d,x,y,s) supplies every nonidentity state through depth eleven. For j=0 compare its translation to the lifted ideal above; other phases always survive. Genuine models give the finite upper bounds 840 and 1008. The entire search under those bounds is:

```js
const R=11,E=[[1,0],[0,1],[-1,-1]],states=[[0,0,0,0,0,0]],seen=new Set(["0,0,0,0,0"]),rel=[];
for(let i=0;i<states.length;i++){
 const [j,d,x,y,s,l]=states[i];
 if(!j&&(d||x||y))rel.push([d,x,y,s,l]);if(l===R)continue;
 const [u,v]=E[j%3],z=j%2?-1:1;
 for(const r of [[(j+1)%6,d,x,y,s],[(j+5)%6,d,x,y,s],[j,d+z,x+u,y+v,s+1],[j,d-z,x-u,y-v,s-1]]){
  const key=r.join(",");if(!seen.has(key)){seen.add(key);states.push([...r,l+1])}
 }
}
const expected={10:[[840,5,6,2,1,3,2],[840,5,6,4,1,3,4]],11:[[1008,6,3,1,4,12,16],[1008,6,3,2,4,12,8],[1008,8,5,1,1,0,0],[1008,8,5,4,1,0,0]]};
for(const L of [10,11]){
 const bound=L===10?840:1008,winners=[];
 for(let h=1;6*Math.ceil(3*h*h/4)<=bound;h++)for(let y=0;y<=h;y++){
 const N=h*h-h*y+y*y;
 for(let k=1;6*k*N<=bound;k++)for(let m=1;6*m*k*N<=bound;m++)
 for(const a of [0,3*k])if((a-m)%2===0)
 for(const b of [0,2*k,4*k])if((b-h-y)%3===0){
  const bad=rel.some(([d,x,v,s,l])=>{
   if(l>L||d%m)return false;
   const u=x*(h-y)+v*y,w=v*h-x*y;
   if(u%N||w%N)return false;
   return (s-a*(d/m)-b*((u+w)/N))%(6*k)===0;
  });
  if(!bad)winners.push([6*m*k*N,m,h,y,k,a,b]);
 }}
 if(JSON.stringify(winners)!==JSON.stringify(expected[L]))throw Error(JSON.stringify(winners));
}
```

The nonquotient minimizers at depth eleven have k=4, a=12 and b=16 or 8 for generator 3+ζ or its normalized reflection. This is a mixed lattice trade, not just adjoining a redundant detector to the old optimum. It combines the signed six-phase CRT register, the Ferrers shift of the ideal, and a true overlap lift in one finite model. The order-five halted branch at L=11 has a different result: its extra tests force k=1, and its unrestricted minimum is 1110.
