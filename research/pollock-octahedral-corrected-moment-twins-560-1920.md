# Corrected moment twins in the common-lattice octahedral chart

The [three-axis twin proposal](https://github.com/eliottcassidy2000/math/blob/89a69d34a3e3f014efb5c7ff2caecac5859146a0/research/cauchy-pollock-moment-preserving-rotation-twin-pell.md) has the right norm/product move but its displayed packets used half the necessary norm coefficient. With the corrected identity, the least roots in its **nonzero-product, seven-distinct, integer shift chart with moving symmetric anchors** are 560, and 1920 if the three shift coordinates are themselves required even. Both now give exact positive twins and infinite continuations.

## Check the normalization

Use O(j)=(2j³+j)/3. Reserve m−s,m,m+s. The other four deviations are x+y+z, x−y−z, −x+y−z, −x−y+z. Thus in the doubled-coordinate convention A=2x,B=2y,C=2z; integer x,y,z already put all three doubled coordinates in the common FCC/BCC lattice. Write Q=x²+y²+z² and P=xyz. Since the sums of squares and cubes of the four deviations are 4Q and 24P, the target condition is

    m³ − (24Q+12s²+7)m − 48P = 0.

The coefficient of Q is **24**, not 12. This also follows directly from the [moving-anchor chart equation](./pollock-octahedral-mobile-symmetric-triple-common-first-128.md) after doubling the coordinates.

| Root and anchor radius | Two coordinate triples |
|---|---|
| m=560, s=55 | (−7,−51,−95), (−17,−19,−105) |
| m=1920, s=426 | (−34,−98,−230), (−46,−70,−238) |

At 560 the two sets of indices are (407,505,523,560,611,615,699) and (419,491,505,560,615,663,667). At 1920 they are (1494,1558,1822,1920,2086,2214,2346) and (1494,1566,1798,1920,2134,2182,2346). The replay verifies all four sums directly in O, not just the reduced equation.

A rational proper half-turn about u+v sends either first vector u to the second v since their norms agree and u+v is nonzero. A single planar move that keeps both Q and nonzero P fixes the absolute values of the moved pair up to swap, hence no chain of such moves can change the unordered magnitude triple. The full half-turn connects the endpoints, not a continuous path of representations.

## Minimality and infinitely many exact packets

The valuation condition from the common doubled chart forces 16|m. Normalize magnitudes to 0<x<y<z, putting the sign of P on all three; equal magnitudes would repeat an index. For P>0, Q<m²/24. For P<0, positivity gives x+y+z<m, and (x+y+z)Q≥9xyz. Then the corrected equation gives Q<3m²/56. The replay exhausts the moment groups below the claimed first roots and tests all legal anchors. The zero-product chart and pairs with different moments are not included in the least-root claims.

Scale m and both triples by the same k. Keeping their exact heights requires 12s²−(12s₀²+7)k²=−7, with seed (s,k)=(s₀,1). In the Pell equation X²−12(12s₀²+7)k²=−84, set X=12s. In either example the discriminant lies strictly between (12s₀)² and (12s₀+1)². A positive Pell unit preserves the equation and X≡0 mod 12; its forward powers increase the scale. The anchor ratio s/k lies in [s₀,sqrt(s₀²+7/12)), hence in [s₀,s₀+1). The only possible collisions with a scaled flexible offset would have an integer magnitude s₀ at the seed, and neither seed has one. Thus all indices stay positive and distinct. Scaling preserves evenness in the second family. The recurrence gives infinitely many roots, not arbitrary-target coverage.

## Finite replay

```js
function twins(M,step=1){
 const cap=Math.floor(Math.sqrt(3*M*M/56)),B=cap**3+1,C=cap+1,banks=new Map(),tw=new Map();
 const enc=(x,y,z)=>(x*C+y)*C+z,dec=v=>[Math.floor(v/(C*C)),Math.floor(v/C)%C,v%C];
 for(let z=3*step;z<=cap;z+=step)for(let y=2*step;y<z;y+=step)for(let x=step;x<y;x+=step){
  const Q=x*x+y*y+z*z;if(56*Q>3*M*M)break;const p=x*y*z, k=Q*B+p,v=enc(x,y,z),prior=banks.get(k);
  if(prior!==undefined){if(tw.has(k))tw.get(k).push(v);else tw.set(k,[prior,v]);}
  else banks.set(k,v);
 }
 let out=[];for(const [k,A] of tw){const Q=Math.floor(k/B),p=k-Q*B, prod=48*p;
  for(let m=16*Math.max(1,Math.ceil(Math.sqrt(56*Q/3)/16));m<=M;m+=16)if(prod%m===0){
   for(const sign of [-1,1]){const r=m*m-7-24*Q-sign*prod/m;
    if(r<=0||r%12)continue;let s=Math.round(Math.sqrt(r/12));if(12*s*s!==r)continue;
    const packets=[];for(const t of A){const [x,y,z]=dec(t).map(v=>sign*v),I=[m-s,m,m+s,m+x+y+z,m+x-y-z,m-x+y-z,m-x-y+z].sort((a,b)=>a-b);
     if(I[0]>0&&new Set(I).size===7)packets.push({T:[x,y,z],I});
    }
    if(packets.length>=2)out.push({m,s,Q,p:sign*p,packets});
   }
  }
 }return {cap,types:tw.size,out:out.sort((a,b)=>a.m-b.m||a.s-b.s)};
}
const O=x=>(2n*x*x*x+x)/3n;
for(const [m,step,s] of [[560,1,55],[1920,2,426]]){
 const z=twins(m,step).out;
 if(z.length!==1||z[0].m!==m||z[0].s!==s||z[0].packets.length!==2)throw Error("least root");
 for(const p of z[0].packets){
  if(p.I.reduce((t,x)=>t+O(BigInt(x)),0n)!==5n*BigInt(m)**3n)throw Error("actual sum");
  if(p.I.some(x=>Math.abs(x-m)===s && x!==m-s && x!==m+s))throw Error("anchor");
  const [x,y,z]=p.T;
  if([x+y+z,x-y-z,-x+y-z,-x-y+z].some(t=>Math.abs(t)===s))throw Error("collision");
 }
}
```
