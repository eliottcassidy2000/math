# Unmarked Pascal orientation: four adaptive pools versus five fixed

**FINITE-EXACT.** In [Hardy's unmarked-orientation variant](https://github.com/eliottcassidy2000/math/blob/edee49acf8bf1d75434a3b16753dd8faa67d2fa1/research/hardy-gilbreath-pascal-unmarked-orientation-six-seven.md), the two acceptable raw words are 1774 and 3846; the alternatives are the union of the two Pascal encodings of words with at most three toggles. Without noise, arbitrary pooled raw XORs change the exact budgets from seven fixed / six adaptive *singletons* to **five fixed / four adaptive pools**. This is only a certificate for the finite orientation ambiguity.

### Witnesses

Masks use raw site 1 as the low bit. The fixed bank [2,1365,270,3084,255] gives both acceptable words the same signature 11110 and no alternative that signature. For feedback, read mask 8 (raw site 4) first and use

| First reply | Four masks including the first | Accepting signature |
|---|---|---|
| 1 | 8, 2, 5, 2570 | 1111 |
| 0 | 8, 170, 12, 2056 | 0111 |

An exhaustive direct replay over both encodings of every low-weight toggle word checks 598 encoding cases (560 distinct raw alternatives). Both accepting words follow their correct branch.

### Lower bounds and exact normalization

On either reference path, the 15 nonempty deletions of its four marked toggles are alternatives. On that path at least four independent forms are required, even adaptively: when fewer than four are read, one of those deletion differences lies in their common kernel and follows the identical transcript.

For a hypothetically fixed four-pool bank, use lower-triangular Pascal toggle coordinates to represent the linear forms. The named deletion subspace has full rank, so change the four output coordinates to make its columns the unit basis. Each of the eight outside columns must be zero or a unit vector: if an outside column equaled a message x of weight at least two, deleting the named support x and turning on just that outsider would yield a bad tape with reference signature. This narrows the complete search to five symbols per outsider, with no restriction lost.

For each acceptable raw word r and alternative raw word b, express P(r XOR b) as a 4-bit marked vector x and an 8-bit outsider mask u. The bank fails exactly when the XOR of its outside columns selected by u equals x. Group these forbidden outputs by u, and prune an assignment immediately when all columns in u have been assigned. The four-query fixed search is empty (85 attempted column assignments with the ordering below). The search also constructs the displayed fixed five-query upper bound: after the same normalization the fifth coordinate is zero on named marks, and these are simply synthesized witnesses, not an assumption used in the lower bound.

### Replay

```js
function run(){
const pop=x=>x?1+pop(x&(x-1)):0;
function P(x,t){let y=0;for(let i=0;i<12;i++)for(let j=0;j<12;j++)if((i&j)===(t?i:j)&&(x>>j&1))y^=1<<i;return y;}
const M=[1,2,3,11], U=Array.from({length:12},(_,x)=>x).filter(x=>!M.includes(x)), A=2062;
const ref=[P(A,0),P(A,1)];
const bad=[...new Set(Array.from({length:4096},(_,d)=>d).filter(d=>pop(d)<=3).flatMap(d=>[pas(d,0),pas(d,1)]))];function pas(x,t){return P(x,t)}
function solve(t,rs,k){
 const lists=Array.from({length:256},()=>new Set());
 for(let r of rs)for(let b of bad){let w=P(r^b,t),p=M.reduce((s,j,i)=>s|((w>>j&1)<<i),0),q=U.reduce((s,j,i)=>s|((w>>j&1)<<i),0);lists[q].add(p);}
 const base=[0,1,2,4,8],dom=U.map((_,i)=>[...base,...Array.from({length:(1<<k)-16},(_,i)=>i+16)].filter(x=>!lists[1<<i].has(x))),vals=new Uint8Array(256),c=[];
 const idx=[...Array(8).keys()].sort((a,b)=>dom[a].length-dom[b].length);
 const edges=idx.map((j,i)=>{const mask=idx.slice(0,i+1).reduce((s,k)=>s|1<<k,0);return Array.from({length:256},(_,a)=>a).filter(a=>(a&mask)===a&&(a>>j&1));});
 let count=0;function go(i){if(i===8)return c.slice();const j=idx[i];main:for(const x of dom[j]){count++;for(const a of edges[i]){const p=vals[a^(1<<j)]^x;if(lists[a].has(p))continue main;vals[a]=p;}c[j]=x;const r=go(i+1);if(r)return r;}return null;}
 return {t,rs,k,idx,countBefore:count,c:lists[0].has(0)?null:go(0),count};
}
return [solve(0,ref,4),solve(0,[ref[0]],4),solve(1,[ref[1]],4),solve(0,ref,5)];
}
const r=run();
if(r[0].c!==null || r[0].count!==85 || !r[1].c || !r[2].c || !r[3].c)
  throw Error(JSON.stringify(r));
const wt=x=>{let n=0;for(;x;x&=x-1)n++;return n};
function raw(x,t){
 let y=0;
 for(let i=0;i<12;i++)for(let j=0;j<12;j++)
  if((i&j)===(t?i:j)&&(x>>j&1))y^=1<<i;
 return y;
}
const refs=[raw(2062,0),raw(2062,1)];
const fixed=[2,1365,270,3084,255], tree=[[8,2,5,2570],[8,170,12,2056]];
const sig=(x,bank)=>bank.map(q=>wt(x&q)&1).join('');
let count=0;
for(let x=0;x<4096;x++)if(wt(x)<=3)for(let t=0;t<2;t++){
 const y=raw(x,t),i=(y&8)?0:1;
 if(refs.some(z=>sig(y,fixed)===sig(z,fixed))||
    sig(y,tree[i])===sig(refs[i],tree[i]))throw Error('collision');
 count++;
}
if(count!==598 || refs.join()!=='1774,3846' ||
   refs.map(z=>sig(z,fixed)).join()!=='11110,11110' ||
   refs.map((z,i)=>sig(z,tree[i])).join()!=='1111,0111')
 throw Error('witness');
```

The same raw site 4 that separates the two accepting words remains useful when the follow-ups are allowed to pool. A fixed bank need not recover the orientation: the optimal witness identifies the two positives but separates both from the bad set. A noise-tolerant or locality-constrained version would need new bounds.
