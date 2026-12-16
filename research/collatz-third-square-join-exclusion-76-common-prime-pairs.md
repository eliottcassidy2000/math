# Third fresh square joins for the fixed Collatz pair: exclusion through 76

**A third fresh raw-square join from a smaller positive source is excluded through 76 inverses on the entire initial repeated-110 ascent, uniformly for every rung k≥7. The genuine (32,32) pair survives.** This adds one step to the [whole-ascent 75 exclusion](https://github.com/eliottcassidy2000/math/blob/e46ac398dd758ac111d1d4447259359d557f269b/research/heraclitus_collatz_third_join_exclusion_75_shared_branch_bank.md). It is not a statement about other pairs, later parts of the orbit, or the general Collatz conjecture.

The [76-away-from-landing-4 proof](https://github.com/eliottcassidy2000/math/blob/2e9cad8c0ac5059a2fbfddba97b88f714284c7a3/research/collatz-third-join-exclusion-76-away-from-landing-four.md) closes every other landing. The only new layer below is landing 4 at exact reverse length 76. No part of the check assumes any of the signed table seams.

## Landing 4 census

Run the [56-state scanner](https://github.com/eliottcassidy2000/math/blob/750df17c0e51605c179e3a1833191d54df71d439/research/collatz-third-square-join-early-landings-shared-56-state-bank.md) with `./scan 76 76`. At landing 4 it reports:
```
height and marked ternary    7,766,436,016
binary suffix prescreen       477,055,441
dyadic test                    477,055,379
56-state common mask                10,578
```

Of the 10,578 staged tapes, the previously published `check(t)` rejects **3,646**. The exact linked phase test rejects another **5,667** with one prime; the remaining **1,265** are rejected by a pair of primes. The largest prime used in this final bank is 1,279. No consistency propagation or product of all prime periods is needed to close this layer. This ceiling does not limit the old prescreens.

The last test uses the same kind of retained mark as the Gilbreath shared-middle cone method: each prime returns its list of Pell-exponent residues that (i) give a square and (ii) are compatible with some complete base tuple consisting of the full ternary class and the two previously marked integrality and dyadic classes. If the projection of two lists to the gcd of their periods is disjoint, no exponent can satisfy both. The two lists are still allowed to use different base tuples, which only enlarges the test's acceptance. A rejection is therefore valid on all rungs, including unmarked seeds.

## Replay of the final gate

Use the arithmetic kernels from the [61-step engine](https://github.com/eliottcassidy2000/abstract-structures/blob/78783b0492138447b9696b81106d292f45a2fc85/concepts/guarded-computation/collatz-third-square-join-61-common-pell-phases.md), starting at its global `const J=…` and ending before its final driver, then append the `v_*` functions through `v_classes` from the [65-step phase engine](https://github.com/eliottcassidy2000/math/blob/b5dfbe1e93754fa23791bde9b5051b7cd79b505b/research/collatz-third-square-join-exclusion-65-marked-prefix.md). Append the following driver, which reads the scanner's TSV. The assertions give the ledger above. The scanner itself and the earlier tests are not replaced by this driver.

```js
const fs=require('fs');
const reads=fs.readFileSync(process.argv[2],'utf8').trim().split('\n').filter(Boolean).map(row=>{const [j,l,h,c,ca,co,w]=row.split(" ");return [+j,+l,+h,c,BigInt(w).toString(2).padStart(+l,"0"),7,ca,co];});
const left=[],stats={},memo=new Map, head={};
const tally=(T,k)=>T[k]=(T[k]??0)+1;
function rg(a,b){return (a[0]-b[0])%v_gcd(a[1],b[1])===0n;}
function clock(p){if(memo.has(p))return memo.get(p);let x=1,y=1,ys=[];do{ys.push(y*y%p);[x,y]=[(5*x+12*y)%p,(2*x+5*y)%p];}while(x!==1||y!==1);let sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;const z={p,d:ys.length,ys,sq};memo.set(p,z);return z;}
for(const t of reads){
 let L=t[1],st=stats[L]??={count:0,basic:0,short3:0,phase:0,single:0,pair:0,prop:0,open:0};st.count++;
 if(check(t)!=="open"){st.basic++;continue;}
 
 let [F,A,B,phase]=v_classes(t);if(!phase.length){st.phase++;continue;}
 let all=[];const base=[];for(const s of phase)for(const e of v_E)for(const k of v_ES){let a=[e,P-1n],b=[k,131072n];if(rg(s,a)&&rg(s,b)&&rg(a,b))base.push([s,a,b]);}
 if(!base.length){st.phase++;continue;}
 let died=false;
 for(const p of primes){if(p===3)continue; const p0=BigInt(p),{d,ys,sq}=clock(p),D=BigInt(d),a=Number(v_mod(F*A,p0)),b=Number(v_mod(F*B,p0));
 let list=[];const pm=base.map(S=>S.map(([a,m])=>[Number(v_mod(a,v_gcd(D,m))),Number(v_gcd(D,m))]));
 for(let i=0;i<d;i++)if(sq[(a*ys[i]+b)%p]&&pm.some(ms=>ms.every(([z,n])=>i%n===z)))list.push(i);
 if(!list.length){st.single++;tally(head,p);died=true;break;}
 // For a nonzero common gcd, retain the projection of both allowed phase lists.
 for(const [r,l, old] of all){let g=gd(d,r);if(g===1)continue;const h=new Set(l.map(e=>e%g));if(!list.some(e=>h.has(e%g))){st.pair++;tally(head,old+'/'+p);died=true;break;}}
 if(died)break;
 if(list.length<d)all.push([d,list,p]);
 }
 if(died)continue;
 // Enforce consistency of every shared set, retaining all positions and a proof
 // by deletion on empty domain. Uses no size cap or filtering on seam.
 let changed=true;
 while(changed&&!died){
  changed=false;
  for(let i=0;i<all.length&&!died;i++)for(let j=i+1;j<all.length&&!died;j++){
   const u=all[i],v=all[j],g=gd(u[0],v[0]);if(g<=1)continue;
   let H=new Set(v[1].map(e=>e%g));let a=u[1].filter(e=>H.has(e%g));
   if(!a.length){died=true;break;}
   H=new Set(a.map(e=>e%g));let b=v[1].filter(e=>H.has(e%g));
   if(a.length<u[1].length||b.length<v[1].length){changed=true;u[1]=a;v[1]=b;}
  }
 }
 if(died){st.prop++;continue;}
 st.open++;left.push(t);
}
const s76=stats[76];
if(s76.count!==10578||s76.basic!==3646||s76.single!==5667||
   s76.pair!==1265||s76.prop||left.length)throw Error(JSON.stringify({stats,head,left}));
console.log(JSON.stringify({stats,head,left}));

```
