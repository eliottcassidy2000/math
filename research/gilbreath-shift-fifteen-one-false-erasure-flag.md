# Shift-15 recourse when one erasure flag may be wrong

**Exact.** In the established four-class common-reserve model, suppose up to r odd-prime labels are actually lost. Each physical label may be queried once for an erasure flag, with up to one wrong answer overall. The decoder must output a class that actually survives, not recover the erased set. Even with adaptive reads, the minimum number of extra primes for r=1,2,3,4,5,6 is **103, 247, 402, 560, 720, 881**, respectively. The corresponding exact caps are **743, 1783, 3001, 4289, 5689, 7103**. For every r≥5 the price is **161r−85**, five above the noiseless price. These compare to the [noiseless four-class theorem](https://github.com/eliottcassidy2000/math/blob/ac3a47f23a4947e87d44cfc9c188089b871b1ae6/research/gilbreath-shift-fifteen-post-erasure-class-choice.md) and the [subfamily comparison](https://github.com/eliottcassidy2000/math/blob/97696b2e789fa167f370b121b84ceb7ee5549203/research/gilbreath-shift-fifteen-recourse-subfamily-exact-cost.md). The storage optimum does not assert the fewest reads in every case. This remains a CRT cover certificate, not a ten-prime witness.

## The full read is decisive for feasible storage

Let Y be the set of labels reporting lost in the full bank. Even an adaptive once-only reader cannot distinguish two worlds consistent with the same full report. Conversely if every possible full report has a class that survives every consistent world, reading the whole bank suffices. Write S_i(x) for all base and reserve labels of site x in class i. A class can be killed in a world precisely when that world contains at least one S_i(x).

There are three ranges of report size:

* **At most r−1.** A class is possible to kill under a report Y iff a support misses Y in at most one label: complete Y with that missing label. Thus a bad report is made from one support per class, leaving out at most one label per support. The smallest size of such a report is the size of their union minus the maximum number of labels that can all be left out.
* **Exactly r.** Any legal true erased set is contained in Y; Y itself is allowed. This is the noiseless union test.
* **Exactly r+1.** A legal true erased set must be Y minus one label. A support can be destroyed iff it is a strict subset of Y. Thus a bad report in this range exists exactly when some tuple of supports, each of size at most r, has union of size at most r+1 (pad up to r+1 if needed).

At the 151 sites common to all classes, the original floor (combined degree at least r+1) remains necessary and sufficient to exclude any such site from a bad tuple. Indeed the first range misses at least two labels at each common site, the second range cannot erase it, and it is too large to be a strict subset in the third. It is therefore enough to use the previous four-tuples on the ten variable sites. On the variable sites the added labels are pairwise disjoint between sites and disjoint from the base labels.

For the low-report test put a four-bit signature on each label, listing the chosen supports it belongs to. A label can be removed from the union only if every chosen support in its signature uses its one allowed omission on that label. The maximum number of removals is therefore the maximum packing of pairwise disjoint **nonempty signatures**. Multiplicities of a single signature do not matter for that packing. The reserve labels at a variable site all have the signature of the classes that chose that site. This turns the noisy read problem into a 16-state auxiliary calculation without requiring recovery of any erased label.

## Price and eventual law

The repeated-site tuples have omission gains **1,1,1,1,1,1,2,3,3,1** in variable-site order 13,31,37,46,64,70,72,120,153,161. Relative to their noiseless singleton floors, the low-report bound forces one extra incidence at 72 and two each at 120 and 153 when r≥5. Thus total demand is at least 161r−75, and at most ten prime labels can pay for two incidences. This gives 161r−85. At r=5 the exact construction attains equality. Adding a single new reserve label per site extends it from r to r+1. Each failure union increases by the number of distinct sites in the tuple, and, at the r=5 optimum, only site 31 initially has zero reserve demand. A tuple containing 31 and another site has at least two fresh incidences and its omission gain increases by at most one. A tuple consisting solely of 31 already has omission gain one, and adding a label of full signature cannot increase it. In later steps every site is already active, so no new signature appears. Thus the low-report inequality gains at least one each time. The high-report eligibility of a support also stays unchanged since both its size and r increase by one. Hence the inequalities propagate. Alternatively, the decoder can read the new singleton layer and the previous bank; the tuple proof gives the stated feasible extension directly.

The finite optimization keeps the same small labelled edge search and all three report checks. Truncate unnecessary demand at max(0,r+1−minimum degree at the site), since at that point no class can have a failed support there in any admissible world. A bank can be lower-bounded by retaining only these used incidences, even if a physical residue incidentally covers extra sites. The following optimal prices use every available prime label below their reported cap.

| Erasures | Correct reports | One false flag | Minimum noisy cap |
|---:|---:|---:|---:|
|1|101|103|743|
|2|243|247|1783|
|3|397|402|3001|
|4|555|560|4289|
|5|715|720|5689|
|6|876|881|7103|

At r=1 the all-zero report is consistent with any singleton erasure, so some fixed class must handle all of them. At r=2 the exhibited 247-prime bank needs just three once-only flags, the status of 3, 5 and 17. In bit-mask order (bit 0 is the flag at 3), choose class 1 for masks 0,1,3,5, and class 2 for masks 2,4,6,7. The replay projects each feasible true erasure set and verifies every report at Hamming distance at most one. This is a sufficient read budget for the exhibited bank.

Three archive connections: [guarded Fibonacci tape](https://github.com/eliottcassidy2000/math/commit/fff9930459e1c9ab223e63611e0635954f6c2209) separates shared guard from local update; [CRT quartic trace](https://github.com/eliottcassidy2000/math/commit/b4eabcb81636b4a3ef35f1556ec076a2a61be1b1) puts the noisy observation at the exact labelled residue layer; [quadratic support for tournament reads](https://github.com/eliottcassidy2000/math/commit/9654fd82e2cd7ccfd5dd7f7b355672e414e33a9e) suggests comparing indistinguishable full reports before optimizing an adaptive reader. Unlike trace recovery, the present decoder only needs one common surviving class.

## Replay

Copy the setup through the definition of legal from the [all-four common bank](https://github.com/eliottcassidy2000/math/blob/8bc4948a51d0ad4e5e0db4d40a54d14bd31aa8ab/research/gilbreath-shift-fifteen-four-class-universal-reserve-price.md) (before function bank) and append:
```js

const B=starts.map(y=>X.map(x=>P.reduce((b,p,i)=>b|((BigInt(y)+2n*BigInt(x))%BigInt(p)===0n?1<<i:0),0)));
const W=X.map((x,i)=>[x,B.map(row=>row[i])]).filter(([x,a])=>a.some(b=>b!==a[0]));
const N=W.length,pop=n=>{let c=0;for(;n;n&=n-1)c++;return c;};
const T=new Map();
for(let i=0;i<N;i++)for(let j=0;j<N;j++)for(let k=0;k<N;k++)for(let l=0;l<N;l++){
 const I=(1<<i)|(1<<j)|(1<<k)|(1<<l), b=pop(W[i][1][0]|W[j][1][1]|W[k][1][2]|W[l][1][3]);
 T.set(I,Math.min(T.get(I)??29,b));
}
const T0=[...T].filter(([I,b])=>![...T].some(([J,c])=>J!==I&&(J&I)===J&&c<=b));


const tuples=[];for(let i=0;i<N;i++)for(let j=0;j<N;j++)for(let k=0;k<N;k++)for(let l=0;l<N;l++){
 const js=[i,j,k,l],I=(1<<i)|(1<<j)|(1<<k)|(1<<l),bs=js.map((j,k)=>W[j][1][k]),u=bs.reduce((a,b)=>a|b,0),b=pop(u);
 const idx=[...new Set(js)],parts=idx.map(j=>js.reduce((m,v,k)=>m|((v===j)?1<<k:0),0)); 
 let avail=0;for(let h=0;h<P.length;h++)if(u>>h&1){let p=0;for(let q=0;q<4;q++)if(bs[q]>>h&1)p|=1<<q;avail|=1<<p;}
 const single=bs.map(pop); tuples.push({idx,parts,b,avail,js,single});
}
const lmem=new Map();
function spared(B){if(lmem.has(B))return lmem.get(B);const a=Array(16).fill(-99);a[0]=0;
 for(let p=1;p<16;p++)if(B>>p&1)for(let q=0;q<16;q++)if(!(q&p))a[q|p]=Math.max(a[q|p],a[q]+1);
 const v=Math.max(...a);lmem.set(B,v);return v;}
function noise(a,r){
 for(const {idx,parts,b,avail,js,single} of tuples){
   let h=b,m=avail;for(let i=0;i<idx.length;i++)if(a[idx[i]]){h+=a[idx[i]];m|=1<<parts[i];}
   if(h<r+1||h-spared(m)<r)return false;
   if(h<=r+1&&js.every((j,k)=>a[j]+single[k]<=r))return false;
 }
 return true;
}
function optimize(r){
 const L= W.map(([x,a],i)=>[x,Math.max(0,r+1-T.get(1<<i)),Math.max(0,r+1-Math.min(...a.map(pop)))]);
 const sites=new Map(L.map(([x],i)=>[x,i]));
 const needs=X.map((x,i)=>sites.has(x)?0:Math.max(0,r+1-d[i])),base=needs.reduce((a,b)=>a+b,0),a=[];
 const Pairs=Q.map(p=>[p,X.flatMap((x,i)=>X.includes(x+p)&&legal(p,x)?[[i,X.indexOf(x+p)]]:[])]).sort((a,b)=>a[1].length-b[1].length);
 let best=Infinity,result=null,baseFloor=Infinity,states=0;
 function save(need){
  const A=Pairs.map(([p,L])=>[p,L.filter(([i,j])=>need[i]&&need[j])]).sort((a,b)=>a[1].length-b[1].length);
  let b=[];
  function go(j,L){
   if(L.length+A.length-j<=b.length)return;
   if(j===A.length){b=L.slice();return;}
   const [p,L0]=A[j];for(const [i,k] of L0)if(need[i]&&need[k]){need[i]--;need[k]--;L.push([p,i,k]);go(j+1,L);L.pop();need[i]++;need[k]++;if(b.length===A.length)return;}go(j+1,L);
  }
  go(0,[]);return b;
 }
 function visit(j,n){
  if(n+base-Q.length>=best)return;
  if(j<N){for(let v=L[j][1];v<=L[j][2];v++){a.push(v);visit(j+1,n+v);a.pop();}return;}
  if(!noise(a,r))return;
  if(T0.some(([I,b])=>b+a.reduce((s,v,k)=>s+((I>>k&1)?v:0),0)<r+1))return;
  states++;
  const need=needs.slice(); for(const [k,i] of sites)need[X.indexOf(k)]=a[i];
  const pairs=save(need),cost=base+n-pairs.length;
  if(cost<best){best=cost;result={a:a.slice(),base,total:base+n,pairs:pairs.map(([p,i,j])=>[p,X[i],X[j]])};}
 }
 visit(0,0);
 const left=needs.slice();for(const [x,i] of sites)left[X.indexOf(x)]=result.a[i];
 const bank=result.pairs.map(([p,x,y])=>{left[X.indexOf(x)]--;left[X.indexOf(y)]--;return [p,x];});
 for(const p of Q.filter(p=>!bank.some(([q])=>q===p))){
   const i=X.findIndex((x,i)=>left[i]&&legal(p,x));if(i<0)throw Error('missing singleton');
   left[i]--;bank.push([p,X[i]]);
 }
 let p=170;
 for(const [i,x] of X.entries())for(let j=0;j<left[i];j++){while(!prime(++p)){} bank.push([p,x]);}

 const AA=X.map(x=>bank.filter(([p,y])=>(x-y)%p===0).length);
 if(new Set(bank.map(([p])=>p)).size!==bank.length || bank.some(([p,y])=>p<=109||!prime(p)||!legal(p,y)))throw Error('illegal bank');
 if(bank.some(([p,y])=>W.filter(([x])=>(x-y)%p===0).length>1))throw Error('variable double');
 if(X.some((x,i)=>!sites.has(x)&&AA[i]+d[i]<=r))throw Error('fixed site failed');
 for(const [I,b] of T)if(b+W.reduce((s,[x],k)=>s+((I>>k&1)?AA[X.indexOf(x)]:0),0)<=r)throw Error('family can be killed');
 if(!noise(W.map(([x])=>AA[X.indexOf(x)]),r))throw Error('false-report collision');
 if(bank.length!==best)throw Error('budget');
 return {r,best,result,cap:p,states,bank};
}


const expect=[[103,743],[247,1783],[402,3001],[560,4289],[720,5689],[881,7103]];
for(const [i,[n,p]] of expect.entries()){
 const q=optimize(i+1);if(q.best!==n||q.cap!==p)throw Error('noisy optimum '+JSON.stringify(q));
}
const singleton=tuples.filter(t=>t.idx.length===1).map(t=>spared(t.avail));
if(singleton.join()!=='1,1,1,1,1,1,2,3,3,1')throw Error('singleton signatures');

function model(V,bank,r){
const E=[0,1,2,3].map(i=>V.map(([x,bs])=>[...bs[i],...bank.filter(([p,y])=>(x-y)%p===0).map(([p])=>p)]).filter(e=>e.length<=r));
const Q=[...new Set(E.flat(2))].sort((a,b)=>a-b);
const M=E.map(es=>es.map(e=>e.reduce((m,p)=>m|(1n<<BigInt(Q.indexOf(p))),0n)));
const P=[];
function en(i,j,m){P.push(m);if(!j)return;for(let k=i;k<Q.length;k++)en(k+1,j-1,m|(1n<<BigInt(k)));}
en(0,r,0n);
const pc=n=>{let a=0;for(;n;n&=n-1n)a++;return a;};
const A=P.map(m=>M.map(es=>es.some(e=>(m&e)===e)).reduce((n,f,i)=>n+(f?1<<i:0),0));
return {Q,M,P,A,pc};
}

const q2=optimize(2), V=W.map(([x,b])=>[x,b.map(m=>P.filter((_,i)=>(m>>i)&1))]);
const md=model(V,q2.bank,2), q=[3,5,17], out=[0,0,1,0,1,0,1,1];
for(let i=0;i<md.P.length;i++){
 const m=q.reduce((b,p,j)=> b|((md.P[i]>>BigInt(md.Q.indexOf(p))&1n)?1<<j:0),0);
 for(let y=0;y<8;y++)if(md.pc(BigInt(m^y))<=1 && (md.A[i]>>out[y]&1))throw Error('decoder');
}

```
