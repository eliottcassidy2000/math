# Even exact prime edit totals force at least 19/96 decoding error

For a uniformly chosen minimum repair tree on the [61 span-200 composite fences](https://github.com/eliottcassidy2000/math/blob/3d1cf9dc5681911e5f2c82d95ca2fe9c62d70e21/research/gilbreath-span-200-optimal-fence-census-and-permutation-components.md), the weight-three join edits either 61 or 71 with probabilities 1/3 and 2/3. The observer sees the *exact total* number of edits at every prime, but not the individual edges or weights. **Every decoder errs with probability at least 19/96 (19.79%).** This is a lower bound, not a claim of exact optimal error for that observer.

In fact 19/96 is the exact optimum even for a stronger observer that is told the other tree choices, except the independently chosen spanning trees of the weight-two components with 4 and 10 vertices. Given all that extra information, subtract the known edits and the common weight-three edits at 29 and 67. What remains is one of 256 equiprobable sums of the two small tree inventories, plus either one at 61 or one at 71. The [independent factorization](https://github.com/eliottcassidy2000/math/blob/fefad9ee11bf2bc8f1390f56d278574f3f95af43/research/gilbreath-minimum-fence-spanning-tree-count-and-seam-law.md) makes the conditional counting exact. If a remaining ledger has multiplicities a and b under the two alternatives, its misclassified weight in units of 1/(3×256) is min(a,2b). Sum this over the ledgers.

| Hidden weight-two components | Tree selections | Overlapping integer ledgers | Error numerator | Denominator |
|---|---:|---:|---:|---:|
| 4 only | 4 | 1 | 1 | 12 |
| 10 only | 64 | 8 | 32 | 192 |
| 4 and 10 | 256 | 23 | 152 | 768 |

The first line has a direct explanation. The square uses labels {61,71} twice and {61,67}, {67,71} once each. If the dropped edge is the unique {61,67} edge or the unique {67,71} edge, the shift between the remaining inventories can be cancelled exactly by changing the high join. The loss is greater when neither small tree is revealed. In contrast [full parities](https://github.com/eliottcassidy2000/math/blob/3786d2b9583755b4ae7126f84c6ec839886f25f3/research/nemenyi-gilbreath-optimal-fence-joint-parity-and-invisible-join.md) leave the error exactly 1/3, whereas one *weight-resolved* parity, at 61 in the weight-two factors, gives error zero. This computation is about CRT repair trees, not the existence of consecutive prime blocks.

## Replay

Append the following to the first link's census replay. It exhausts at most the 220 nine-edge subsets of the 10-vertex chart before discarding cycles.
```js
const ps=[37,41,47,53,61,67,71];
function chart(n){
 const q=C.find(q=>q.length===n),E=q.flatMap((a,i)=>q.flatMap((b,j)=>j>i&&D[a][b]===2?[[i,j,ps.map(p=>+(A[a][P.indexOf(p)]!==A[b][P.indexOf(p)]))]]:[]));
 const R=[];function go(k,T){if(T.length===n-1){let roots=q.map((_,i)=>i),v=ps.map(()=>0);
 for(let [i,j,x] of T){let a=roots[i],b=roots[j];if(a===b)return;roots=roots.map(r=>r===b?a:r);x.forEach((s,l)=>v[l]+=s);}
 R.push(v);return;}for(let i=k;i<=E.length-(n-1-T.length);i++)go(i+1,[...T,E[i]]);}
 go(0,[]);return R;
}
let res=[];
for(const sizes of [[4],[10],[4,10]]){
let V=[ps.map(()=>0)];for(const n of sizes)V=V.flatMap(a=>chart(n).map(b=>a.map((c,i)=>c+b[i])));
const mk=p=>{const h=new Map();for(let v of V){const k=v.map((x,i)=>x+(ps[i]===p)).join();h.set(k,(h.get(k)||0)+1);}return h;},F=mk(61),H=mk(71);
const e=[...F].reduce((s,[k,v])=>s+Math.min(v,2*(H.get(k)||0)),0);
res.push([sizes,V.length,e,3*V.length,F.size,[...F.keys()].filter(k=>H.has(k)).length]);}
if(JSON.stringify(res)!==JSON.stringify([[[4],4,1,12,3,1],[[10],64,32,192,20,8],[[4,10],256,152,768,42,23]]))throw Error("error census");
```
