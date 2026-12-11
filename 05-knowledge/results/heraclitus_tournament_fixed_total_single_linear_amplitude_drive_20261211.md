# One linear-amplitude integer drive recovers every fixed-total tournament seam

Extends the [constant-total two-drive reader](https://github.com/eliottcassidy2000/math/commit/760bb1a3e5084f3bc664a331b216c8a6fe21728a). Its first and second prescribed polynomial drives can be replaced by one child-size-dependent integer drive, even on the exceptional four-child sizes. The [Walsh bank](https://github.com/eliottcassidy2000/math/commit/c787e8437ca53b5e0a756990064a6aa246205fe6) motivates decoding a local coefficient rather than enumerating full seam assignments.

**Theorem.** Let (m\ge4), let (2\le k\le m-2), and let all child sizes (n_i) be known positive integers. Use (u_i=1) and a single receiving drive (v_i\in\{0,\ldots,2000m\}). At most (4m(m-2)) physical readings of the loaded cubic skew coefficient, all loading exactly (k) children, recover every seam arrow. The guarantee holds with arbitrary affine load nuisance and per-reading additive error strictly below (1/4). This is a sufficient error bound in this normalization, not a minimax claim.

## Use a scalar to encode a four-variable linear form

Write (x_{ij}=n_i n_j(B_{ij}-B_{ji})), so that (x) is skew. After the standard four swaps with disjoint ordered pairs ((a,b),(c,d)) and (k-2) fixed background loads, the read is the evaluation at (v) of
```
L(v) = x_ac(v_c-v_a) − x_ad(v_d-v_a)
     − x_bc(v_c-v_b) + x_bd(v_d-v_b).
```
There are at most 16 candidate forms from the four known edge magnitudes. They need not be distinct as forms. But if the scalar identifies the form, then its coefficient at (v_a) identifies −(x_{ac}+x_{ad}), even in the locally ambiguous all-flipped rectangle.

Fix four anchors. For every row (a), choose an anchor (d\ne a) as reference. For each (c\notin\{a,d\}), take a spare anchor (b\notin\{a,c,d\}). Read this one rectangle. This is (m(m-2)) rectangles, each using at least two anchors, and it recovers (g_{ac}=x_{ac}-x_{ad}). Put (g_{ad}=0). If (t_a=x_{ad}) then (t_a+t_c=-g_{ac}-g_{ca}). Three vertices determine the first three (t)'s by adding two equations and subtracting the third, and every other (t) comes from one more equation. This recovers (x) without a global search.

## Choose a drive that never confuses distinct forms

For every selected rectangle require every *nonzero* difference of two forms to stay nonzero at (v). Up to a factor of 2 each difference uses, at each of its four edges, a coefficient from {0, plus weight, minus weight}. There are therefore at most 80 nonzero constraint forms per ordered rectangle. Permuting within a pair only changes the overall sign of a constraint, and exchanging the two pairs also preserves its vanishing test. So a given tetrahedron supplies at most (3\cdot80) tests. The coefficients in each test sum to zero.

Assign the four anchors first, then the other vertices. A constraint is enforced at the last variable where its coefficient is nonzero; at that step it forbids at most one integer. Also select distinct coordinates. For anchor steps, all constraints supported on at most two anchors are handled by distinctness, since they have coefficient sum zero. The remaining anchor-only constraints can come from tetrahedra with at least three anchors, of which there are at most (1+4(m-4)). Thus fewer than (2000m) integers can be forbidden. At each nonanchor step, tetrahedra containing the current vertex number at most (4+6(m-5)) (choose three anchors, or two anchors and another nonanchor), and distinctness adds at most (m-1) forbidden integers. This is again below (2000m), independently of the magnitudes of the child sizes. The greedy integral construction works even when many of the candidate difference forms coincide or vanish identically.

Finally, all noiseless scalar readings for a given rectangle lie in one known parity class: changing any arrow sign alters the integer scalar by an even number. The four-read error is strictly less than one and rounding to that parity class gives the correct exact scalar. Read the coefficient from its finite form table. The four-child exception for the two prescribed drives is absent because this design never equates two distinct local forms.

## Replay

The abstract rectangle replay checks 19,722 rectangles on 114 seams with integer sizes between 1 and 121, orders 4–22. The largest chosen coordinate is 23 in this sample; the proof gives the uniform bound. The physical four-swap identity is the one already verified in the two-drive report.
```js
function sample(n, seed){
 const m=n.length,A=[0,1,2,3],I=Array.from({length:m},(_,i)=>i),R=[];
 for(const a of I){const d=A.find(x=>x!==a);for(const c of I)if(c!==a&&c!==d){const b=A.find(x=>x!==a&&x!==c&&x!==d);R.push([a,b,c,d]);}}
 const groups=I.map(()=>[]);
 function coeff([a,b,c,d],[x,y,z,t]){
  return [[a,-x+y],[b,z-t],[c,x-z],[d,-y+t]].filter(e=>e[1]).sort((p,q)=>p[0]-q[0]);
 }
 function visit(q,S,cb){
    const [a,b,c,d]=q, W=[n[a]*n[c],n[a]*n[d],n[b]*n[c],n[b]*n[d]];
    for(let j=0;j<S.length**4;j++){
      let t=j;const X=W.map(w=>{let i=t%S.length;t=Math.floor(t/S.length);return S[i]*w;});cb(coeff(q,X));
    }
 }
 for(const q of R)visit(q,[-1,0,1],C=>{if(C.length)groups[C.at(-1)[0]].push(C);});
 const v=[];
 for(const G of groups){
  const ban=new Set(v);
  for(const C of G){
   const s=C.slice(0,-1).reduce((t,[i,w])=>t+v[i]*w,0),w=C.at(-1)[1];if(s%w===0)ban.add(-s/w);
  }
  let j=0;while(ban.has(j))j++;v.push(j);
 }
 const enc=C=>C.reduce((s,[i,w])=>s+v[i]*w,0),h=n.map((x,i)=>n.map((y,j)=>i===j?0:(i<j?1:-1)*x*y*((Math.imul(seed+Math.min(i,j)+Math.max(i,j)**2,2654435761)>>>13)&1?1:-1)));
 const G=n.map(()=>[]);for(const [a,b,c,d] of R){
  const f=enc(coeff([a,b,c,d],[h[a][c],h[a][d],h[b][c],h[b][d]])),g=new Set();
  visit([a,b,c,d],[-1,1],C=>{if(enc(C)===f)g.add(-(C.find(([i])=>i===a)?.[1]||0));});
  if(g.size!==1)throw Error("lookup");G[a][c]=[...g][0];G[a][d]=0;
 }
 const K=(i,j)=>-G[i][j]-G[j][i],h0=(K(0,1)+K(0,2)-K(1,2))/2,u=I.map(i=>i===0?h0:K(0,i)-h0);
 for(const i of I)for(const j of I)if(i!==j&&h[i][j]!==u[i]+G[i][j])throw Error("decode");
 return [R.length,Math.max(...v)];
}
let rect=0,max=0;for(let m=4;m<=22;m++)for(let s=0;s<6;s++){const N=Array.from({length:m},(_,i)=>1+((Math.imul(s*m+i+1,2246822519)>>>8)%121));const [r,v]=sample(N,s);rect+=r;max=Math.max(max,v);}
console.log({rect,max});
```
