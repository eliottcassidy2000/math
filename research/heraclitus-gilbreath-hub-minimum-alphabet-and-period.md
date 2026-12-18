# Cap-291 hub: minimum alphabet is not minimum repeated period

The [full-bank witness search](https://github.com/eliottcassidy2000/math/blob/614e70847ffc6ee40421b4c46546fd664b4c7ec3/research/heraclitus-gilbreath-hub-admissibility-reopens-at-eight.md) and [Littlewood's exact counts](https://github.com/eliottcassidy2000/math/blob/79365894e2253718f3a3bb111c86b8322d35ef20/research/littlewood-gilbreath-hub-exact-reopened-nine-ten-counts.md) do not measure how few return types suffice. Keeping the full individually permissive bank at each depth, the two minima and the sparse-alphabet counts are:

| Depth | Minimum number of distinct return words | Number with at most two distinct words | Minimum finite period in return slots |
|---:|---:|---:|---:|
|8|2|9|3|
|9|2|1|3|
|10|3|0|6|

Here a finite period d means w_j=w_(j+d) whenever both indices exist; d need not divide the depth. The depth-nine binary-alphabet tape is uniquely (80,63,63,63,80,80,63,80,80). The depth-eight counts per unordered pair are (35,49):1, (49,107):1, (49,71):1, (56,100):1, (61,107):2, (68,100):2, (68,88):1. A depth-ten three-word tape is (17,75,17,30,75,75,17,75,17,30). Minimum-period witnesses at depths 8, 9, and 10 are the corresponding finite prefixes of repetitions of (37,29,76), (36,29,35), and (17,3,12,30,75,72).

## Exact enumeration

For a prime, every assigned word in its named slot intersects the same starting-phase mask. To limit alphabet size, only branch outside the set of used words while the size is below the cap. Choose the unassigned slot with the fewest admissible assignments. This is a search order only, not an extra constraint; it is deterministic for each partial assignment and counts a full tape only once. For a period d, coalesce slots modulo d before choosing any word; a word for that register must pass the intersection of all its physical slot masks. Testing every smaller d matters because finite periods are not totally ordered by implication. This retains word and phase identities separately, just as [the named-card window deck](https://github.com/eliottcassidy2000/abstract-structures/blob/007e47c226343137ed3ca4033e1863fe5a3f7aca/abstract-concepts/gilbreath-eight-return-window-deck-interior-survival.md) retains window positions rather than pooling cards.

Let O be the offset sets in the pinned [five-block order](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md). The bank is complete since p>180m+1 is automatic, and p≤13 belongs to the base wheel.

```js
const bank=(O,m)=>{
let P=[];for(let p=2;p<=180*m+1;p++)if(P.every(q=>p%q))P.push(p);
return P.filter(p=>p>13).flatMap(p=>{
const R=Array.from({length:p},()=>[]);for(let i=0;i<108;i++){const bad=new Uint8Array(p);for(const o of O[i])bad[(p-o%p)%p]=1;for(let r=0;r<p;r++)if(!bad[r])R[r].push(i);}
const L=R.map((_,r)=>Array.from({length:m},(_,j)=>R[(r+60060*j)%p])).filter(X=>X.every(q=>q.length));
let n=L.reduce((s,R)=>s+R.reduce((s,L)=>s*L.length,1),0);if(!n)return [];
const bit=Array.from({length:m},(_,j)=>Array(108).fill(0n));
for(let k=0;k<L.length;k++){let v=1n<<BigInt(k);for(let j=0;j<m;j++)for(let i of L[k][j])bit[j][i]|=v;}
return [{p,L,n,bit}];
}).sort((a,b)=>a.n-b.n||a.p-b.p)
};
const ids=Array.from({length:108},(_,i)=>i);
function replay(A,m,d,cap,stop=false){
 const T=A.map(a=>Array.from({length:d},(_,j)=>ids.map(i=>{
  let v=-1n;for(let k=j;k<m;k+=d)v&=a.bit[k][i];return v;
 })));
 const U=new Set(), W=Array(d).fill(-1),H=new Map();let witness=null,n=0;
 function go(ms,k){
  if(k===d){n++;witness??=W.slice();let h=[...U].sort((a,b)=>a-b).join();H.set(h,(H.get(h)??0)+1);return stop;}
  let J=-1,B=null;const candidates=U.size===cap?[...U]:ids;
  for(let j=0;j<d;j++)if(W[j]<0){
   const z=candidates.filter(i=>T.every((t,p)=>(t[j][i]&ms[p])!==0n));
   if(!z.length)return false;if(!B||z.length<B.length){J=j;B=z;}
  }
  for(const i of B){
   const add=!U.has(i);U.add(i);W[J]=i;
   if(go(T.map((t,p)=>t[J][i]&ms[p]),k+1))return true;
   W[J]=-1;if(add)U.delete(i);
  }
  return false;
 }
 go(T.map(()=>-1n),0);return {n,H,witness};
}
const twoCounts=[9,1,0],periods=[3,3,6],word10=[17,75,17,30,75,75,17,75,17,30];
for(let m=8;m<=10;m++){
 const A=bank(O,m);
 const z=replay(A,m,m,2);
 if(z.n!==twoCounts[m-8]||[...z.H].some(([k])=>!k.includes(",")))throw Error("alphabet");
 if(m===9&&z.witness.join()!=="80,63,63,63,80,80,63,80,80")throw Error("unique");
 if(m===10&&!A.every(a=>word10.reduce((x,i,j)=>x&a.bit[j][i],-1n)))throw Error("ternary");
 for(let d=1;d<=periods[m-8];d++)
  if(Boolean(replay(A,m,d,108,true).n)!==(d===periods[m-8]))throw Error("period");
}
```

The period refers only to the finite physical tuple of first returns, not to indefinite repetition in any fixed prime wheel. None of these counts proves an actual run of consecutive primes.
