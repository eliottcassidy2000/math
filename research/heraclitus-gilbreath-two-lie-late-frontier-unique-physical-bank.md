# The minimum-incidence late branch has a unique nine-pool inventory

Sharpen the [19-incidence late-branch result](https://github.com/eliottcassidy2000/math/blob/7191f7849157d9c85c80cd41b4532c58ce4a69e6/research/erdos-gilbreath-nine-read-late-pivot-incidence-nineteen.md) on the original lower-triangular Pascal clock. Six agreeing reports precede a first disagreement at report seven. This is a *local* branch classification, not a nine-read policy; [the independent penultimate-gate proof](https://github.com/eliottcassidy2000/math/blob/9a4f65bc8785e48e831f0d7323fc1353362f7b/research/shannon-gilbreath-pascal-two-lies-full-eight-outsiders-penultimate-gate.md) now rules out nine fresh pools for the full two-lie problem.

**Exact census.** Every incidence-19 solution of this late branch uses the same nine physical masks:
```
first six (in any order): 3, 5, 10, 12, 2055, 2056
terminal star:             2048, 2049, 2064
```
One of the three terminal-star reads is the seventh (disputed) read and both others are repairs. These are the only three unordered roles for the masks, or 4320 orderings if the first six and the last two are ordered. The physical costs are therefore forced: longest span 12, total span 52, maximum fan-in four, and four crossings between left raw sites 1–5 and the singleton right site 12. On the original windows 1–4 and 9–12, three pools cross between them and the fourth meets site 5 outside the original windows. This distinguishes coordinate incidences, geometric reach, and which shore a repair touches.

**How the census is made exhaustive.** The first seven queries, viewed on the four named toggles, have to be a binary linear Hamming bank. Use the same 120 Hamming bases modulo output permutations as the original note. Comparing their ordered message-weight signatures is sufficient: weights of every linear message determine the multiset of row masks by the binary Fourier inversion of the signed response sums. For the eight outsider columns, the necessary one-outsider constraints enumerate five or six types per basis; we then check honest distance on all 299 bad words. Each candidate of opening incidence ≤17 is tested against all pairs of fresh repair masks with combined cost 19 minus opening cost. Both masks must hit every bad word whose opening mismatch has weight three and contains the disputed pivot. The latter characterization and both repair necessities are exactly those of the pinned late-branch proof. Discarding order inside the six opening reads and two repairs does not change those tests. This exhausts all raw sites, not just the six used in the optimal inventory.

Runnable replay in Node (the last expression returns the census object):
```js
function audit(){
const pop=new Uint8Array(128);for(let i=1;i<128;i++)pop[i]=pop[i>>1]+(i&1);
const C=Array.from({length:128},(_,x)=>x).filter(x=>{let s=0;for(let j=1;j<=7;j++)if(x>>(j-1)&1)s^=j;return !s});
const indices=[1,2,3,11], unions=Array.from({length:12},(_,i)=>Array.from({length:12},(_,j)=>j).filter(j=>j>i&&(j&i)===i));
const raw=(x)=>{let y=0;for(let i=0;i<12;i++)for(let j=i;;j=(j-1)&i){y^=(x>>j&1)<<i;if(!j)break;}return y;};
const wt=x=>pop[x&127]+pop[x>>7], allBad=Array.from({length:4096},(_,i)=>i).filter(x=>wt(x)<4), rawBad=allBad.map(x=>raw(x^2062));
const qm=Array.from({length:4095},(_,i)=>i+1).sort((a,b)=>wt(a)-wt(b));

let seen=new Set(),main={},ports=new Map(),nodes=0,leaves=0,valid=0;
const V=new Uint8Array(12),H=new Uint8Array(12),mask=new Uint16Array(7), deg=new Uint8Array(7);
const width=q=>32-Math.clz32(q)-(31-Math.clz32(q&(-q)));
const crosses=q=>Number(!!(q&15)&&!!(q&3840)), pair=(a,b)=>[a,b].sort((a,b)=>a-b);
const cap=3;
for(const a of C.slice(1))for(const b of C.slice(1))if(b!=a)for(const c of C.slice(1))if(![a,b,a^b].includes(c))for(const d of C.slice(1)){
 let z=[0,a,b,a^b,c,a^c,b^c,a^b^c];if(z.includes(d))continue;
 let W=z.concat(z.map(x=>x^d)),sig=W.map(x=>pop[x]).join('');if(seen.has(sig))continue;seen.add(sig);
 const A=[a,b,c,d],extras=Array.from({length:128},(_,x)=>x).filter(v=>W.every((w,i)=>pop[i]<2||pop[w^v]>=3));
 const good=W[15]; const f=(i,cost)=>{
  nodes++;if(cost>17)return;
  if(i<0){
   leaves++;if(allBad.some(m=>{let u=good;for(let j=0;j<12;j++)if(m>>j&1)u^=V[j];return pop[u]<3;}))return; valid++;
   mask.fill(0);for(let j=0;j<12;j++) for(let k=0;k<7;k++)if(H[j]>>k&1)mask[k]|=1<<j;
   const arr=[...mask],target=19-cost;
   const dis=rawBad.map(x=>{let bits=0;for(let j=0;j<7;j++)if(wt(x&mask[j])&1)bits|=1<<j;return [x,bits];}).filter(a=>pop[a[1]]===3), w0=Math.max(...arr.map(width)), c0=arr.reduce((s,m)=>s+crosses(m),0),a0=Math.max(...arr.map(wt));
   for(let j=0;j<7;j++){
    let H=dis.filter(a=>a[1]>>j&1).map(a=>a[0]);
    let E=qm.filter(q=>wt(q)<target&&!mask.includes(q)&&H.every(x=>wt(x&q)&1));
    for(let l=0;l<E.length;l++)for(let r=l+1;r<E.length;r++){
     let u=E[l],v=E[r];if(wt(u)+wt(v)!==target)continue;
     const key=arr.slice().sort((a,b)=>a-b).join()+':'+mask[j]+':'+pair(u,v).join();
     ports.set(key,[Math.max(w0,width(u),width(v)),c0+crosses(u)+crosses(v),Math.max(a0,wt(u),wt(v)),arr,mask[j],pair(u,v)]);
    }
   }return;
  }
  let t=0;for(let j of unions[i])t^=V[j];let k=indices.indexOf(i);
  for(const v of k<0?extras:[A[k]]){const r=v^t;H[i]=r;V[i]=v;f(i-1,cost+pop[r]);}
 };f(11,0);
}
const z=[...ports.values()]; const o={nodes,leaves,valid,count:z.length,by:{},samples:[...z].sort((a,b)=>a[0]-b[0]||a[1]-b[1]||a[2]-b[2]).slice(0,3)};
for(const [w,c,a] of z){const k=[w,c,a].join();o.by[k]=(o.by[k]??0)+1;}return o;
}
const r=audit();
if(r.count!==3||Object.keys(r.by).join()!=="12,3,4"||r.by["12,3,4"]!==3)throw Error(JSON.stringify(r));
console.log(r);
```
The summary crossing key in this replay counts crossings between the *original* windows; including site 5 in the left shore adds exactly the mask 2064. The input displacement is mapped by the lower-triangular Pascal matrix before dotting with physical masks. Neither the arithmetic prime tape outside this local plateau nor an all-prefix renewal is inferred from this classification.
