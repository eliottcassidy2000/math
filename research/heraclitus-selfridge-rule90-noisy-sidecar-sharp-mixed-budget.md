# A noisy sidecar for the 78,557 Rule 90 observation

Use the [exact arithmetic fiber of the marked Selfridge bank](https://github.com/eliottcassidy2000/math/blob/ee601c9f503fcb066c8493fa3b0a25152cb930f9/research/sierpinski-78557-exact-arithmetic-rule90-shadow-fiber.md). The evolved two-channel trace is taken as exact. A sidecar read means one original scalar cell bit at a named site of the 36-cycle. The task is to decide whether the original multiplier covers every phase using these seven particular primes, promised that its evolved trace agrees with 78,557 at the specified time. It is not a test for a Sierpiński number against all possible primes.

Write d=2e+s+1 for e wrong sidecar reports and s flagged erasures. For 1≤d≤9 the exact fixed budgets are **3d** after one Rule 90 step and **2d+ceil(3d/2)** after two or more steps. At d>9 the late classifier is impossible even with every original bit. At e=s=1 the fixed budgets are 12 and 14, but feedback reduces them to **8 and 9**. Without the erasure, the adaptive one-lie budgets are 7 and 8.

## The residue fiber is an eight-type read problem

The kernel differences on this trace fiber repeat every four sites, so testing two original channels gives eight bit positions with nine distinct physical copies of each test type. Use bit index 2i+j for site i and channel j=0,1 and subtract the corresponding bit of 78,557 by XOR. Thus the covering seed is zero after subtraction. The prior arithmetic census gives the following minimal nonempty difference masks against it; larger masks all contain an entry in this list:
```
one step:    17, 68, 170
two steps:    4, 17, 65, 80, 170 .
```
These are derived from the explicit CRT fibers, not from all 256 Boolean masks. The only covering multiplier in the fiber is the original residue class; some false multiplier classes share an original word, which is harmless for classification but prevents identifying the multiplier from these reads.

A fixed bank separates the target from every false seed under the faults exactly when every minimal mask is hit with multiplicity at least d. At one step the three masks are disjoint. At two steps the single bit in 4 and the bits in 170 are disjoint from the triangle of two-bit masks 17,65,80 on bits 0,4,6. The first two quotas cost 2d; summing the triangle quotas forces ceil(3d/2) more. Assign the triangle multiplicities as evenly as possible (for odd d, use floor(d/2),ceil(d/2),ceil(d/2)). All prescriptions fit the physical multiplicities through the stated d. Beyond nine the false mask 4 alone cannot separate from the target.

The adaptive check uses candidate banks with no lie or one lie spent. A flagged erasure spends the physical bit and leaves both banks unchanged. Only zero versus nonzero is the decision; two different false seeds need not be distinguished. Verify each constructed tree on all schedules with at most one lie and at most one erasure. The memoized search is complete because it tries every remaining bit type, including all fresh copies. It doubles as an exact lower check at the preceding depth.

## Replay

The arithmetic masks below are reconstructed from the two explicit CRT tails and the allowed residues at 3 and 5. The final read cost and tree replay test those exact masks.
```js
const P=[3,5,7,13,19,37,73], C=[1,1,2,1,2,2,2];
const color=(r,i)=>P.reduce((s,p,j)=>(r[j]*2**i+1)%p===0?s^C[j]:s,0);
const mask=r=>[0,1,2,3].reduce((x,i)=>x|(color(r,i)<<(2*i)),0);
const target=mask(P.map(p=>78557%p));
const tails=[[5,11,8,6,72],[3,11,11,6,9]];
for(let t=1;t<=2;t++){
 const R=[];for(let a=0;a<3;a++)for(let b=0;b<5;b++)
  if(t===2||b===2||b===3)for(const z of tails)R.push(mask([a,b,...z])^target);
 const W=[...new Set(R)].sort((a,b)=>a-b), E=W.filter(x=>x&&!W.some(y=>y&&y!==x&&(x&y)===y));
 if(W.length!==(t===1?8:22)||E.join()!==(t===1?"17,68,170":"4,17,65,80,170"))throw Error("fiber");
 const all=(1<<W.length)-1,M=Array.from({length:8},(_,i)=>W.reduce((p,x,j)=>p|((x>>i&1)<<j),0));
 const shift=Array.from({length:8},(_,i)=>BigInt(i*4));
 function search(q,er){
  const bad=new Set();
  function go(a,b,k,c,e){
   const u=a|b;if(!(u&1))return 0;if(u===1)return 1;if(!k)return null;
   const key=[a,b,k,c,e].join(":");if(bad.has(key))return null;
   for(let i=0;i<8;i++)if((c>>shift[i]&15n)<9n){
    const p=M[i],z=all^p,d=c+(1n<<shift[i]);
    const l=go(a&z,(b&z)|(a&p),k-1,d,e);if(l===null)continue;
    const r=go(a&p,(b&p)|(a&z),k-1,d,e);if(r===null)continue;
    const x=e?go(a,b,k-1,d,0):null;if(e&&x===null)continue;
    return [i,l,r,x];
   }bad.add(key);return null;
  }
  return go(all,0,q,0n,er);
 }
 for(let er=0;er<=1;er++){
  const q=t+6+er, T=search(q,er);if(T===null||search(q-1,er)!==null)throw Error("query budget");
  for(let j=0;j<W.length;j++)for(let lie=-1;lie<q;lie++)for(let lost=-1;lost<(er?q:0);lost++){
   if(lost>=0&&lie===lost)continue;
   const used=new Uint8Array(8);let a=T,k=0;
   while(Array.isArray(a)){
    if(++used[a[0]]>9||k>=q)throw Error("read budget");
    a=a[k===lost?3:1+((W[j]>>a[0]&1)^+(k===lie))];k++;
   }
   if(a!==+(j===0))throw Error("wrong class");
  }
 }
}
```
