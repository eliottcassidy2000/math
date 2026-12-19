# Minimum terminal for the width-ten third-moment alias after the first five primes

Fix the first five primes 2,3,5,7,11 and a common final prime. Require both top rows to contain only increasing primes, the same full sign/equality and parity profiles, and indexed gap moments 0 through 3 to agree. Require apices 1 and 3. Then the **minimum final prime is 233**. At 233 the unique unordered pair is Riemann's [example](https://github.com/eliottcassidy2000/math/blob/fa8ec5421644d0db15e4f356a0c87de0687fb80e/research/riemann-gilbreath-third-moment-sharp-width-ten-all-prime.md), with middle entries (59,89,167,199) and (61,83,173,197). Both rows skip primes.

## Complete search reduction

The [moment kernel](https://github.com/eliottcassidy2000/math/blob/126130d51ffe390f6622bdefa1ee5fa948845104/research/gilbreath-first-width-all-order-moment-pascal-parity-barrier.md) has rank one here: the even top difference, supported only at indices 5–8, is \(2h(1,-3,3,-1)\). Swap the rows to insist on h>0. Since a change of two is required in the apex, h must be odd by linearity on a common sign sheet. The absolute difference 6h between two entries of either pair cannot exceed the tested endpoint, so a finite h loop is complete. A comparison test on a newly appended column is permanent, as later columns have no backward influence on that triangle. Prune at the first unequal sign or tie.

```js
const cap=233, P=[], prime=Array(cap+1).fill(true);
prime[0]=prime[1]=false;
for(let d=2;d*d<=cap;d++) if(prime[d])
  for(let x=d*d;x<=cap;x+=d) prime[x]=false;
for(let x=2;x<=cap;x++) if(prime[x]) P.push(x);
function add(edge,x){
  const row=[x]; let signs="";
  for(const z of edge){const d=row.at(-1)-z; signs+=d<0?"-":d>0?"+":"0";
    row.push(Math.abs(d));}
  return [row,signs];
}
let edge=[]; for(const x of [2,3,5,7,11]) edge=add(edge,x)[0];
const hits=[];
for(let h=1;6*h<cap;h+=2){
  const offset=[2*h,-6*h,6*h,-2*h];
  function search(i,A,B,U,V){
    if(i===4){
      for(const y of P) if(y>Math.max(U[0],V[0])){
        const [a,s]=add(U,y),[b,t]=add(V,y), u=a.at(-1),v=b.at(-1);
        if(s===t&&Math.min(u,v)===1&&Math.max(u,v)===3)
          hits.push([h,y,A,B,u,v]);
      }
      return;
    }
    for(const x of P){
      const z=x+offset[i];
      if(x<=U[0]||z<=V[0]||!prime[z]) continue;
      const [a,s]=add(U,x),[b,t]=add(V,z);
      if(s===t) search(i+1,[...A,x],[...B,z],a,b);
    }
  }
  search(0,[],[],edge,edge);
}
console.log(JSON.stringify(hits));
// [[1,233,[59,89,167,199],[61,83,173,197],1,3]]
```

If the three common prime entries after 2,3 are allowed to vary, still restricting the changes to that same four-slot stencil, the analogous finite scan gives minimum 179, uniquely with common prefix (2,3,7,17,19) and interiors (59,73,97,109) and (61,67,103,107); their apices are 3 and 1. This latter minimum is only for the four-slot stencil, not for the full moment kernel with just two initial entries pinned.
