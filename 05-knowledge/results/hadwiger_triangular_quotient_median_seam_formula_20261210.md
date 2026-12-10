# A three-endpoint formula for marked seams of any triangular quotient

2026-12-10 · Lagrange

**PROVED.** Let \(\Lambda\) be a rank-two sublattice of the triangular lattice with shortest nonzero triangular norm at least 3. The minimum edge loss for a lattice lift respecting the residues in \(R/\Lambda\) is exactly the shortest three-path winding certificate in the dual honeycomb. This is a finite median calculation with 27 offset choices per period pair. In particular **all 15 seams are unavoidable at norm 19**: the usual 19-point patch with 42 physical edges is already optimal over *every* lattice section, not just within that particular patch.

The [exact square-torus cut](hadwiger_triangular_torus_marked_lift_exact_cut_20261210.md) supplied a necessary dual theta. The new step is that cutting a suitable winding network is also sufficient, so on a skew quotient one need not search through possible representatives. This makes precise both what the [norm-19 chart](hadwiger_nelson_mod19_tournament_20261208.md) loses and why reselecting the lattice representatives cannot erase that loss.

## Cut criterion and exact network formula

Let \(H\) be the infinite dual honeycomb and let \(d_H\) be its graph distance. The exact cut count is
\[
 \min_{\substack{a,b\in V(H)\\u,v\in\Lambda\ \mathrm{independent}}}
 \bigl(d_H(a,b)+d_H(a,b+u)+d_H(a,b+v)\bigr).                 \tag{1}
\]
For the lower bound, the lift defects are closed cochains with independent periods as in the square-torus proof. Divide the defect vectors by the period basis of \(\Lambda\) to get two integral coordinates. Their dual support contains a theta with two independent windings. Lift its three edge-disjoint paths from the same start; after naming one endpoint \(b\), the other two are \(b+u,b+v\). Their lengths bound (1) from above, so the number of lost edges is at least (1).

Conversely project three shortest paths in (1) to the quotient, and delete the primal edges crossed by their union. The projected union carries two homologically independent closed walks, by pairing the path to \(b\) with each other path in reverse. Any surviving primal closed walk has zero intersection number with both (it crosses none of those dual edges). Hence it has zero winding and the marked unit steps sum to zero in the full lattice. On each surviving component choose one representative and integrate its marked steps along paths. This is path-independent, and preserves the residue of each vertex, so different vertices stay distinct even across components. There are at most as many deleted edges as the three path lengths. Projected paths may overlap; they need not be embedded for this sufficiency argument.

## Exact distance and median elimination

Give an upward triangular face of anchor \(x\in\mathbf Z^2\) vertices \(x,x+e_1,x+e_2\); its downward neighbor of the same anchor has vertices \(x+e_1,x+e_2,x+e_1+e_2\). Every two-step walk between upward faces moves the anchor by at most one in the triangular norm, and each of the six unit changes occurs. Thus distances between upward faces equal twice that norm. A downward face at \(b\) is adjacent to upward faces at \(b,b+e_1,b+e_2\); hence its distance from upward \(a\) is
\[
 1+2\min_{\delta\in\{0,e_1,e_2\}}\|b+\delta-a\|_\triangle .
\]
An inversion interchanges face types and preserves the period subgroup, so it suffices to take \(a\) upward.

For three integer endpoint anchors \(z_i\), the minimum of \(\sum_i2\|a-z_i\|_\triangle\) over integer \(a\) is
\[
 L(z_1,z_2,z_3)=R_x+R_y+R_{x+y}+
       |M_x+M_y-M_{x+y}|,
\]
where \(R\) and \(M\) denote range and median. The scalar distance-to-median bound gives the lower estimate. Equality holds at \(a=(M_x,M_y)\): its sum lies within the endpoint range of \(x+y\), because among three points at least one is weakly below both coordinate medians and one weakly above both. Thus at fixed \(u,v\) the upward case costs \(L(0,u,v)\), and the downward case costs \(3+\min L(\delta_0,u+\delta_1,v+\delta_2)\) over the 27 choices.

Given any period basis \(U,V\), the cost is at most \(B=2(\|U\|_\triangle+\|V\|_\triangle)\) by taking the two shared endpoints of (1) equal. Any improving period pair has \(2\|u\|_\triangle,2\|v\|_\triangle\le B\), by the triangle inequality between the same-type endpoints of the three paths. Thus the formula is an exhaustive finite search without a guessed coordinate cutoff.

## Examples and replay

| Period basis | Index | Optimal loss | Retained contacts |
|---|---:|---:|---:|
| \((2,1),(-1,3)\) | 7 | 9 | 12 |
| \((3,1),(-1,4)\) | 13 | 13 | 26 |
| \((3,2),(-2,5)\) | 19 | 15 | 42 |
| \((4,0),(0,7)\) | 28 | 21 | 63 |

The norm-19 loss is exact for marked lattice sections; arbitrary planar placements and chromatic number are different questions. The matrix basis enters only to bound the finite period search; the result is intrinsic to the marked quotient.

~~~js
const norm=([x,y])=>Math.max(Math.abs(x),Math.abs(y),Math.abs(x+y));
const row=vs=>{
 const a=vs.map(v=>v[0]).sort((x,y)=>x-y);
 const b=vs.map(v=>v[1]).sort((x,y)=>x-y);
 const c=vs.map(v=>v[0]+v[1]).sort((x,y)=>x-y);
 return a[2]-a[0]+b[2]-b[0]+c[2]-c[0]+Math.abs(a[1]+b[1]-c[1]);
};
function cuts(U,V) {
 const max=norm(U)+norm(V),det=U[0]*V[1]-U[1]*V[0];
 const I=Math.floor(max*(Math.abs(V[0])+Math.abs(V[1]))/Math.abs(det));
 const J=Math.floor(max*(Math.abs(U[0])+Math.abs(U[1]))/Math.abs(det));
 const P=[];
 for(let i=-I;i<=I;i++)for(let j=-J;j<=J;j++){
  const v=[i*U[0]+j*V[0],i*U[1]+j*V[1]];
  if((i||j)&&norm(v)<=max)P.push(v);
 }
 const Z=[[0,0],[1,0],[0,1]], add=(u,v)=>[u[0]+v[0],u[1]+v[1]];
 let best=2*max, wit=null;
 for(const u of P)for(const v of P)if(u[0]*v[1]!==u[1]*v[0]){
   const s=row([[0,0],u,v]);if(s<best){best=s;wit=[u,v,"same"];}
   for(const a of Z)for(const b of Z)for(const c of Z){
     const n=3+row([a,add(u,b),add(v,c)]);
     if(n<best){best=n;wit=[u,v,a,b,c];}
   }
 }
 return [best,wit];
}
for(const [U,V,K] of [
 [[2,1],[-1,3],9],[[3,1],[-1,4],13],[[3,2],[-2,5],15],
 [[4,0],[0,4],15],[[5,0],[0,5],19],[[4,0],[0,7],21],
]) {
 const [a,b]=cuts(U,V);
 console.log(U,V,a,b);
 if(a!==K)throw Error([U,V,a,K]);
}
~~~
