# Independent residue and fresh-bit faults in pinned cap-14 cones

Retain true first and last half-gaps, top parity, and every comparison sign including ties. The translated cone has width n≥5, ordinary gaps ≤14, and at most two gaps above 8. Report physical span mod 5 and mod 7 with at most one arbitrarily wrong residue. Fresh second-bit cells are distinct; independently they may suffer t wrong replies and e flagged erasures. The output is the first positive depth whose left boundary exceeds 1 in half-gap units, or “never.” This is not the same model as one error shared across all reads, or a wrong sign.

Use the [pinned necessary-wheel bank](https://github.com/eliottcassidy2000/math/blob/35e0b9b7e3a18639d155312c72372ae18540fb56/research/gilbreath-pinned-noisy-span-exact-residue-budget.md), whose comparison-preserving collision recursion terminates by depth 15. Its distinct-word span differences are 4,8,12, so both residues are separately injective within every pinned parity/sign fiber. The corrected candidate list has at most two words, each matching one reported residue. Every same-transcript pair is feasible on a mixed residue report. For actual primes the upper bound applies directly to all starts greater than 53, so necessary wheel constraints used in the recursion hold even for its short prefixes. Lower witnesses below all exceed 53; no claim is made here for the omitted early starts.

## Exact selected-read budget

Write s=2t+e+1. If a surviving pair has different labels, fixed selection *after the reported residues*, even without fresh-bit feedback, works with s coordinates where its binary planes differ. For necessity, against any fresh feedback strategy return erasures for the first e distinguishing queries and balance the answers between the two candidates on the next 2t distinguishing queries. On all nondistinguishing queries return the common answer. Both worlds remain possible until at least s distinguishing coordinates have been queried. Thus the exact selected worst case per width is s when s does not exceed the minimum full-plane unlike-label distance d, and impossible above d. If every fiber has just one label, no fresh queries are required.

| width | unlike-label pairs | d | minimum size of a fixed bank for s=1,2,…,d |
|---:|---:|---:|---|
|5|7|6|2,3,5,7,9,11|
|6|7|8|2,3,5,6,8,10,12,15|
|7|3|12|1,2,3,4,5,6,7,8,9,11,13,15|
|8|4|14|1,2,3,4,5,6,7,8,9,11,13,15,17,19|
|9|2|15|1,2,3,4,5,6,7,8,9,10,12,14,16,18,20|
|10|1|18|s|
|11|1|20|s|
|≥12|0|none|0|

A fixed bank here may depend on width but not on pins, parity, signs or residue values. Its exact problem is a multi-cover: each unlike-label pair requires s of its differing coordinates. Necessity follows from the mixed report and binary error-erasure balls; sufficiency follows after filtering the two residue candidates. Merge coordinates with identical pair-incidence vectors. Search their bounded multiplicities; a partial sum plus the largest remaining deficit is a lower bound and the remaining group capacity rejects infeasible branches. This accounts for overlaps rather than multiplying the truthful fixed budget by s.

For widths 5 and 6, every unlike-label pair already occurs on consecutive-prime windows by 40 million; all budgets in those two rows are consequently sharp for actual primes (starts >53), not just necessary-wheel words. Width 7 has actual witnesses for two of three pairs, giving the sharp selected threshold d=12 and the fixed row through s=9. Remaining width-7 fixed entries and all width≥8 lower bounds are for the wheel model; none of the unlike-label pairs ≥8 was fully realized in this finite search. Upper bounds for wider actual windows still apply. At width 5, one fresh lie needs 3 selected or 5 fixed bits; two fresh lies need 5 selected or 9 fixed; three fresh lies are impossible even with every cell. The real width-five pair starting at 5,381 and 19,471, words 33343 and 33363, has distance exactly 6.

The closely related [unpinned result](https://github.com/eliottcassidy2000/math/blob/0c63c258e05a1726d93eb742541e1beb65cb885b/research/gilbreath-unpinned-noisy-span-five-cell-bank.md) reaches two fresh lies without pins; the present result gives the exact stronger width-by-width pinned thresholds and offline fixed-bank prices. Neither resolves a prime-2 wall.

## Replay

All integer calculations. The cutoff in the last block is just for locating prime witnesses, not for the upper certificate.

```js
function audit(C,N=37,K=2){
function key(w){let a=w,t=w.map(x=>x%2).join("")+"/";while(a.length>1){a=a.slice(1).map((x,i)=>x-a[i]);t+=a.map(x=>1+Math.sign(x)).join("");a=a.map(Math.abs);}return t;}
function ok(w){if(w.filter(x=>x>4).length>K)return false;const B=[0];for(const x of w)B.push(B.at(-1)+2*x);
return [3,5,7,11,13,17,19,23,29,31,37,41,43,47,53].filter(p=>p<=B.length).every(p=>new Set(B.map(x=>x%p)).size<p);}
let cur=new Map();for(let a=1;a<=C;a++)for(let b=a+2;b<=C;b+=2)cur.set(a+":"+b,[[a],[b]]);
let counts=[],ex={},pinned=[],pairs=[];for(let n=1;n<=N&&cur.size;n++){
 let c=Array(8).fill(0),d=Array(8).fill(0);
 for(const [u,v] of cur.values()){
  const pin=+(u[0]===v[0])+2*+(u.at(-1)===v.at(-1))+4*+(u.reduce((s,x,i)=>s+x-v[i],0)===0);
  function hit(w){while(w.length){if(w[0]>1)return w.length;w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));}return 0;}
  // start at positive depth; distance in depth is encoded by remaining length.
  const hu=hit(u.slice(1).map((x,i)=>Math.abs(x-u[i]))),hv=hit(v.slice(1).map((x,i)=>Math.abs(x-v[i])));
  pairs.push([n,u,v,hu,hv]);c[pin]++;if(hu!==hv)d[pin]++;if(pin&4)pinned.push([n,u,v,hu,hv]);
  for(let mask=0;mask<8;mask++)if((mask&pin)===mask){ex[mask]??=[n,u,v,hu,hv];if(hu!==hv)ex[mask+8]??=[n,u,v,hu,hv];}
 }
 counts.push([n,c,d]);const nxt=new Map,cache=new Map;
 function read(x){const s=x.join(",");if(!cache.has(s))cache.set(s,ok(x)?key(x):null);return cache.get(s);}
 for(const [u,v] of cur.values())for(let a=1;a<=C;a++)for(let b=a%2||2;b<=C;b+=2)for(const left of [false,true]){
 const x=left?[a,...u]:[...u,a],y=left?[b,...v]:[...v,b],s=x.join(","),t=y.join(","),id=s<t?s+":"+t:t+":"+s;
 if(nxt.has(id))continue;const k=read(x);if(k!==null&&k===read(y))nxt.set(id,[x,y]);}
 cur=nxt;
 }return {C,K,counts,ex,pinned,pairs};}



const T=audit(7,17).pairs.filter(([n,u,v,h,g])=>n>=5&&u[0]===v[0]&&u.at(-1)===v.at(-1)&&h!==g);
function bits(w){const z=[];while(w.length){z.push(...w.map(x=>(x>>1)&1));w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));}return z;}
function optimize(E,s){
 let u=E.map(([,a,b])=>[bits(a),bits(b)]);
 let y=new Map;for(let i=0;i<u[0][0].length;i++){let v=u.map(([a,b])=> +(a[i]!==b[i]));if(v.some(Boolean)){const id=v.join("");if(!y.has(id))y.set(id,[v,[]]);y.get(id)[1].push(i);}}
 let G=[...y.values()].sort((a,b)=>b[0].reduce((x,y)=>x+y,0)-a[0].reduce((x,y)=>x+y,0)),q=G.length,cap=Array(q+1);cap[q]=Array(u.length).fill(0);
 for(let i=q-1;i>=0;i--)cap[i]=cap[i+1].map((x,j)=>x+G[i][0][j]*G[i][1].length);
 if(Math.min(...cap[0])<s)return null;
 let best=Infinity,ans=null,I=[];
 function dfs(i,need,cost){if(cost+Math.max(...need)>=best||need.some((v,j)=>v>cap[i][j]))return;if(need.every(x=>x===0)){best=cost;ans=I.slice();return;}const [v,L]=G[i];for(let x=Math.min(L.length,s,best-cost-1);x>=0;x--){I.push(...L.slice(0,x));dfs(i+1,need.map((n,j)=>Math.max(0,n-v[j]*x)),cost+x);I.length-=x;}}
 dfs(0,u.map(()=>s),0);return [best,ans,G.length,Math.min(...cap[0])];
}
for(let n=5;n<=11;n++){const E=T.filter(x=>x[0]===n), A=[];for(let s=1;s<=24;s++){const a=optimize(E,s);if(!a)break;A.push(a[0]);}text([n,E.length,A,optimize(E,1),optimize(E,A.length)]);}

const targets=new Map(T.flatMap(([,u,v])=>[[u.join(""),0],[v.join(""),0]]));
const M=40_000_000,b=new Uint8Array(M+1);
for(let p=3;p*p<=M;p+=2)if(!b[p])for(let x=p*p;x<=M;x+=2*p)b[x]=1;
const G=[];let p0=3;for(let p=5;p<=M;p+=2)if(!b[p]){G.push([(p-p0)/2,p0]);if(G.length>11)G.shift();let s="";for(let n=1;n<=G.length;n++){const [g,P]=G[G.length-n];if(g>7)break;s=g+s;if(n>=5&&targets.get(s)===0)targets.set(s,P);}p0=p;}
const have=[];for(let n=5;n<=11;n++){const E=T.filter(x=>x[0]===n&&targets.get(x[1].join(""))&&targets.get(x[2].join("")));if(E.length){let A=[];const k=optimize(E,1)[3];for(let s=1;s<=k;s++)A.push(optimize(E,s)[0]);have.push([n,E.length,A]);}}text(have);text([...targets]);
```
