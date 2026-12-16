# Ten is the first equal slab length with an odd quartic payment

The [eight-slot parity obstruction](https://github.com/eliottcassidy2000/math/blob/1c34e51b183add35523fa949cf9839678867909d/research/gilbreath-two-eight-slot-quartic-spectrum-parity-and-chart.md) persists when both slabs grow to nine slots. It breaks at ten: for disjoint equal length-ten slabs starting at 0 and D≥10, odd fourth binomial moment changes exist **exactly when D is odd**. The only odd values are ±15D, and they need at least 16 flips. Thus the first one is 165 at D=11; no ten-slot pair supplies a primitive unit. This is a designed signed-swap result, not an unreserved realization on the octic chart.

Each slab has its own preserved quota. The combined moments through grade 3 are preserved. For a construction take on the first slab adds {0,4,6,8} and drops {1,3,5,9}; take the opposite mask at D. Each local mask has zero mass, first and second moments. On the first slab the third binomial moment is −15 (80−95), so translation of its negative gives +15D. All 16 sites are distinct. This is an odd companion to the large even payments and is separate from the [primitive single-bank switches](https://github.com/eliottcassidy2000/math/blob/bf4b32403db426c9482d53b374d8669641b52fa6/research/newton-unit-switches-overlapping-consecutive-products.md), which can pay one.

## Finite-to-infinite exclusion

Write a_j,b_j for local binomial moments. Mass is zero separately by the two quotas. Grade 2 gives a_2+b_2+D b_1=0, so once D>2 max|b_2| we have b_1=a_1=0. Grade 3 then gives a_3+b_3+D b_2=0, so once D>2 max|b_3| we also have b_2=a_2=0. Beyond that cutoff, only the local tuple pairing (a_3+b_3=0) remains, and the payment is a_4+b_4+D b_3. Its parity depends only on the parity of D. The finite replay enumerates all distinct signed masks with zero mass in each slab. It keys the left masks by their exact moments through grade 3, and within a key retains the minimum cost for each fourth moment. No physical slot is reused. Lengths below nine embed in the nine-slot test for D≥9; for smaller D the same finite check runs on their actual length.

```js
function bank(L){
 const t=[],v=[]; function b(x,k){let a=1;for(let i=0;i<k;i++)a=a*(x-i)/(i+1);return a;}
 const tab=Array.from({length:L},(_,i)=>Array.from({length:5},(_,k)=>b(i,k)));
 function f(i,a,c,d,e,h,n){ if(i===L){if(!a)t.push({v:v.slice(),c,d,e,h,n});return;}
  if(Math.abs(a)>L-i)return;
  const q=tab[i];for(const s of [-1,0,1]){v[i]=s;f(i+1,a+s,c+s*q[1],d+s*q[2],e+s*q[3],h+s*q[4],n+(s!==0));}
 } f(0,0,0,0,0,0,0);return t;
}
function solve(L,U){
 const t=bank(L),m=new Map();
 for(const a of t){const k=[a.c,a.d,a.e].join();let z=m.get(k);if(!z)m.set(k,z=[[],[]]);const p=z[a.h&1];let j=p.findIndex(x=>x.h===a.h);if(j<0)p.push(a);else if(p[j].n>a.n)p[j]=a;}
 const h=[];
 for(let D=L;D<=U;D++){
  let best=null,unit=null,N=0; const spec=new Set();
  const C2=D*(D-1)/2,C3=C2*(D-2)/3;
  for(const a of t){const B=a.d+D*a.c,C=a.e+D*a.d+C2*a.c,P=a.h+D*a.e+C2*a.d+C3*a.c;
   const b=m.get([-a.c,-B,-C].join())?.[1-(P&1)];
   if(!b)continue;for(const e of b){const val=e.h+P,n=a.n+e.n;if(!best||n<best.n||(n===best.n&&Math.abs(val)<Math.abs(best.val)))best={D,n,val,left:e.v,right:a.v};
    if(Math.abs(val)===1&&(!unit||n<unit.n))unit={D,n,val,left:e.v,right:a.v};spec.add(Math.abs(val));N++;
   }
  }if(best)h.push({D,best,unit,N,spec:[...spec].sort((a,b)=>a-b)});
 }return h;
}
for(let l=1;l<=10;l++){
 const t=bank(l), lim=2*Math.max(...t.flatMap(a=>[Math.abs(a.d),Math.abs(a.e)]))+1;
 const hit=solve(l,lim), evenOdd=[0,1].map(k=>{
 const u=t.filter(a=>!a.c&&!a.d), z=new Map();
 for(const a of u){const key=-a.e;const prev=z.get(key)??[];prev.push(a);z.set(key,prev);}
 const r=new Set();
 for(const b of u)for(const a of z.get(b.e)??[])if((a.h+b.h+k*b.e)&1)
 r.add([a.h+b.h,b.e,a.n+b.n].join());
 return [...r].sort();
 });
 if(l<10 && (hit.length||evenOdd.some(x=>x.length)))throw Error("short slab "+l);
 if(l===10){
 if(!hit.length||hit[0].D!==11||hit.length!==Math.floor((lim-9)/2)
 ||hit.some(x=>x.D%2!==1||x.best.n!==16||x.spec.join()!==String(15*x.D))
 ||evenOdd[0].length||evenOdd[1].join("|")!=="0,-15,16|0,15,16")throw Error("ten slots");
 }
}
```
