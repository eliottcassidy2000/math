# Re-entry in depth-selected prime banks at 8–14 hub returns

For the [cap-291 five-block hub](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md), fix depth m and test the joint set of primes that each allow some m-return word individually. This joint problem reopens after the [failed depths 6 and 7](https://github.com/eliottcassidy2000/math/blob/90fafb69aac71a98d7c89221f1af970289915692/research/gilbreath-hub-depth7-complete-three-prime-obstruction.md), then closes and opens again.

| Depth | Exact status | Certificate |
|---:|---|---|
| 8 | passes | 40,3,75,72,14,1,3,25 |
| 9 | passes | 36,62,27,60,0,5,15,11,32 |
| 10 | passes | 38,0,3,102,1,39,14,29,12,6 |
| 11 | fails | 331,353 |
| 12 | fails | 283,359 |
| 13 | passes | 73,78,25,0,84,73,30,12,15,72,72,26,6 |
| 14 | fails | 397,587 |

Passing rows list word IDs 0–107 in the published block order. Failing rows give the unique incompatible pair at that depth. All passing rows were checked against every individually permissive prime through 180m+1 (173,198,218,271 primes respectively); beyond that every word passes. These are one-word certificates, not counts of survivors. For each *fixed* bank, survival is prefix-closed. The re-entry is entirely due to changing the set of universally quantified tests, not to a previously failed physical path recovering. The 6/7 blockers 199, 223, 241, 263 have all left the depth-eight bank. No claim of actual prime realization.

## Replay
Regenerate `O` from the pinned five-block basis, deduplicating offset lists without changing word order.
```js
function boxes(m,O){
let P=[];for(let p=2;p<=180*m+1;p++)if(P.every(q=>p%q))P.push(p);
return P.filter(p=>p>13).flatMap(p=>{
const R=Array(p).fill(0n);
for(let w=0;w<108;w++){const bad=new Uint8Array(p);for(const o of O[w])bad[(p-o%p)%p]=1;for(let r=0;r<p;r++)if(!bad[r])R[r]|=1n<<BigInt(w);}
const rows=R.map((_,r)=>Array.from({length:m},(_,j)=>R[(r+60060*j)%p])).filter(row=>row.every(Boolean));
return rows.length?[[p,rows]]:[];
});}
function disjoint(A,B){return !A.some(a=>B.some(b=>a.every((x,i)=>x&b[i])));}

const checks=[
 [8,[40,3,75,72,14,1,3,25],173],
 [9,[36,62,27,60,0,5,15,11,32],198],
 [10,[38,0,3,102,1,39,14,29,12,6],218],
 [13,[73,78,25,0,84,73,30,12,15,72,72,26,6],271]
];
for(const [m,w,n] of checks){
 const B=boxes(m,O),S=w.flatMap((q,j)=>O[q].map(x=>x+60060*j));
 if(B.length!==n||B.some(([p])=>new Set(S.map(x=>x%p)).size===p))throw Error('witness '+m);
}
for(const [m,p,q] of [[11,331,353],[12,283,359],[14,397,587]]){
 const B=boxes(m,O),F=(1n<<108n)-1n,active=B.filter(([p,X])=>!X.some(a=>a.every(x=>x===F))),bad=[];
 for(let i=0;i<active.length;i++)for(let j=0;j<i;j++)
   if(disjoint(active[i][1],active[j][1]))bad.push([active[j][0],active[i][0]]);
 if(JSON.stringify(bad)!==JSON.stringify([[p,q]]))throw Error('pair '+m);
}
```
