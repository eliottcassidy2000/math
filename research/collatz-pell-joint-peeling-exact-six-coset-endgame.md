# Exact coset checks peel four more rows from the joint width-86 Pell bank

The [Hasse–Weil joint peeling result](https://github.com/eliottcassidy2000/math/blob/fb8a2ba99928a18dbb35088f6b952b55e52c1880/research/collatz-pell-square-clock-global-crt-row-peeling.md) removes 312 nondegenerate rows and leaves 2,930 on the conservative clock bank. At that point only **six** remaining rows have a nontrivial private clock. Exact finite-field checks remove **four more** without a curve bound. The resulting bank has **2,926** retained rows.

| Prime | Residual order | Full-torus cosets tested if passing | Outcome |
|---:|---:|---:|---|
| 8837 | 47 | 188 | Both nonzero square signs in every nondegenerate shifted test |
| 17957 | 67 | 268 | Same |
| 19207 | 7 | — | Counterexample even allowing zero |
| 21317 | 73 | 292 | Both signs |
| 27437 | 19 | — | Counterexample even allowing zero |
| 27847 | 59 | 472 | Both signs |

The four passing rows involve 25,839,740 explicit coset–shift tests. After deleting them, recomputing private clocks gives the same two residual orders 7 and 19 for 19207 and 27437 and order one for every other retained row. No further row can be removed by this **universal all-torus-cosets** criterion. This need not be the minimal bank for particular tapes or a smaller set of actually compatible cosets.

## Exact local test

Work in the quadratic algebra with sqrt(6), split when appropriate, and write t=x+y sqrt(6) for a norm-one torus point on the squared clock. Take norm-minus-five representative 1+sqrt(6). Replacing it by any other norm-minus-five representative only translates t by a norm-one factor, so it is covered by checking all cosets. The function in the quotient rule becomes
```
v²(t) = (7x+12y+5)/12.
```
For each residual-order subgroup coset and each c not equal to 0 or −5/6, check that v²(t)+c assumes both nonzero quadratic signs. This covers αv²+β for either square class of α and c=β/α; degenerate tapes remain outside the rule. The counterexamples at 19207 and 27437 have respectively t representatives (19206,0) and (23417,1), and c=18 and 5966. In both cases every value is a **nonzero nonsquare**. Thus accepting zero does not rescue either universal test. A singleton coset trivially cannot pass a test requiring both signs.

## Replay

First run the [original clock and Hasse–Weil replay](https://github.com/eliottcassidy2000/math/blob/25819da00adc4e80c2513fe79bf9514c25105111/research/replay_collatz_pell_joint_crt_row_peeling.js), removing its 312 certified rows. Recompute residual orders as in its valuation loop, and check that the six orders in the table are the only ones above one. Apply the verifier below to them. After removing the four certified rows, repeat the clock calculation. For the two veto examples the additional check with `both=false` allows zero.

```js
function verify(p,N,h,both=true) {
 const f=n=>((n%p)+p)%p, qr=new Int8Array(p).fill(-1), root=new Int32Array(p).fill(-1);
 for(let x=0;x<p;x++){const y=x*x%p;qr[y]=x?1:0;root[y]=x;}
 const mul=([x,y],[z,t])=>[(x*z+6*y*t)%p,(x*t+y*z)%p];
 const pow=(x,k)=>{let a=[1,0];for(;k;k=Math.floor(k/2),x=mul(x,x))if(k%2)a=mul(a,x);return a;};
 const key=([a,b])=>a*p+b, torus=[];
 for(let y=0;y<p;y++){
  const x=root[(1+6*y*y)%p];if(x>=0){torus.push([x,y]);if(x)torus.push([p-x,y]);}
 }
 if(torus.length!==N)throw Error("torus size");
 const gen=torus.map(t=>pow(t,N/h)).find(g=>key(g)!==p);
 if(!gen||key(pow(gen,h))!==p)throw Error("order");
 const i12=pow([12,0],p-2)[0], i6=12*i12%p===1?2*i12%p:NaN;
 const cBad=f(-5*i6),seen=new Set();let nc=0,minDistinct=p;
 for(const t of torus){
  if(seen.has(key(t)))continue;let z=t;const V=new Set();
  for(let j=0;j<h;j++){seen.add(key(z));V.add((7*z[0]+12*z[1]+5)*i12%p);z=mul(z,gen);}
  nc++;minDistinct=Math.min(minDistinct,V.size);
  for(let c=1;c<p;c++)if(c!==cBad){
   let a=0,b=0;
   for(const v of V){const q=qr[(v+c)%p];if(q===1)a=1;else if(q===-1)b=1;else if(!both)a=b=1;if(a&&b)break;}
   if(!a||!b)return {p,N,h,ok:false,witness:{t,c,missing:!a?1:-1},nc,minDistinct};
  }
 }
 return {p,N,h,ok:true,nc,minDistinct};
}
const bank=[[8837,8836,47,true],[17957,17956,67,true],[19207,19208,7,false],
 [21317,21316,73,true],[27437,27436,19,false],[27847,27848,59,true]];
for(const [p,N,h,good] of bank){
 const z=verify(p,N,h);
 if(z.ok!==good||(!good&&verify(p,N,h,false).ok))throw Error(JSON.stringify(z));
}
```

Restoring the four exact-tested rows first in reverse peeling order, then the original 312, preserves the already retained modular assignments. This is a finite, nondegenerate joint-feasibility simplification, not a new tape exclusion, an integer square, or a proof of Collatz.