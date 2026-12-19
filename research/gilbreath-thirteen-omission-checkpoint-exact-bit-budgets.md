# Reading the thirteen omission histories before their integer edges merge

At the shared prime 241781, the [thirteen single-omission right edges](https://github.com/eliottcassidy2000/math/blob/79da3bd8a09cce741c98ee896f6488799837a5c7/research/gilbreath-thirteen-single-omission-edges-merge-exactly.md) are distinct in the integers but their whole parity words agree. The unknown is *which prime was omitted*, promised to be one of the thirteen marked primes. A physical query reads one bit at one zero-based depth of this frozen edge, least significant bit numbered zero. A query may not be repeated, but distinct bits of the same depth may be used. Past or later checkpoints are not accessible.

| Fault model | Fixed bank | Transcript-adaptive |
|---|---:|---:|
| Truthful bits | **6** | **4** |
| At most one flagged erasure | **10** | **6** |
| At most one unflagged wrong bit | impossible | impossible |

A truthful fixed optimum reads the second bit at depths 5, 6, 12, 14, 17 and 19. One ten-bit erasure bank is
```
(depth,bit) = (14,1),(19,1),(17,1),(21,1),(8,1),(11,3),
              (5,1),(12,1),(6,1),(5,2).
```
After the exact merger at 242069, every future common edge is identical regardless of the omission; neither bank can be postponed to that checkpoint.

## Why the search covers every physical bit

All thirteen tapes have a fully binary row at depth 64 by direct integer differencing of this actual prefix. Absolute differences preserve binary rows, and parity already agrees, so no depth at or beyond 64 can distinguish labels. There are exactly 40 nonconstant physical bits in the remaining depths. The replay first checks the binary row in the full edited tape, not just in a trailing input truncation.

A fixed bank separates every pair at least once for truthful reads or twice for one flagged erasure. Branch on a pair still below that target and add the required number of its not-yet-chosen separating queries. Every completion contains one of the branches, and memoizing the set of chosen bits is exact.

For feedback, represent the candidates by a subset S. A truthful splitting read leaves one of its two induced subsets. On a flagged erasure the same S remains, the fault is spent, and that physical query is unavailable. Prior truthful queries are constant on the current S and cannot help in a subsequent split. The minimax recursion therefore stores only S and, after the erasure, the unavailable query. Nonsplitting bits cannot help: a possible truthful response gives no information and consumes a turn.

Finally, the two omissions 241639 and 241643 differ on exactly two physical bits, at (14,1) and (19,1). An adversary can answer one of these as each candidate (if both are asked), so the transcript remains explainable by one lie for either candidate even with adaptive reads. This also shows why distinct physical copies of the same cut must be retained in the erasure audit.

## Exact replay

```js
const BOUND=241781,bad=new Uint8Array(BOUND+1),P=[];
for(let p=3;p<=BOUND;p+=2)if(!bad[p]){
 P.push(p);for(let j=p*p;j<=BOUND;j+=2*p)bad[j]=1;
}
const del=P.filter(p=>p>=241603&&p<=241771);
function descent(d){
 const a=new Uint16Array(P.length-2);let k=0,last=0;
 for(const p of P)if(p!==d){if(last){const g=(p-last)/2;if(g>65535)throw Error('word overflow');a[k++]=g;}last=p;}
 if(k!==a.length)throw Error("length");
 const out=[];
 for(let n=k,t=0;n>0;n--,t++){
  out.push(a[n-1]);
  if(!a.subarray(0,n).some(x=>x>1))return out;
  if(t>150)throw Error("tail not certified");
  for(let i=0;i<n-1;i++)a[i]=Math.abs(a[i+1]-a[i]);
 }
 throw Error("no binary row");
}
const z=del.map(descent),R=Math.max(...z.map(h=>h.length));
const A=z.map(h=>Array.from({length:R},(_,i)=>h[i]??0));
if(del.length!==13||!z.every(q=>q.length===65))throw Error('cooling check');
const L=[];for(let d=0;d<R;d++)for(let b=1;b<16;b++){
 const s=A.reduce((v,a,i)=>v|((a[d]>>b&1)<<i),0);
 if(s&&s!==8191)L.push([d,b,s]);
}
const full=8191,pairs=[];
for(let i=0;i<13;i++)for(let j=i+1;j<13;j++){
 const a=[];for(let k=0;k<L.length;k++)if((L[k][2]>>i^L[k][2]>>j)&1)a.push(k);
 pairs.push(a);
}
const memo1=new Map(),memo2=new Map();
function truth(S,omit=-1){
 if((S&(S-1))===0)return 0;
 const id=(omit+1)*8192+S;if(memo1.has(id))return memo1.get(id);
 let best=Infinity;for(let i=0;i<L.length;i++)if(i!==omit){
  const a=S&L[i][2],b=S^a;if(!a||!b)continue;
  best=Math.min(best,1+Math.max(truth(a,omit),truth(b,omit)));
 }
 memo1.set(id,best);return best;
}
function oneErase(S){
 if((S&(S-1))===0)return 0;
 if(memo2.has(S))return memo2.get(S);
 let best=Infinity;for(let i=0;i<L.length;i++){
  const a=S&L[i][2],b=S^a;if(!a||!b)continue;
  best=Math.min(best,1+Math.max(oneErase(a),oneErase(b),truth(S,i)));
 }
 memo2.set(S,best);return best;
}
function bank(target){
 let best=L.map((_,i)=>i),se=new Set(),hits=new Uint8Array(pairs.length), chosen=[];
 const Q=L.map(()=>[]),m=L.map((_,i)=>1n<<BigInt(i));
 pairs.forEach((arr,j)=>arr.forEach(i=>Q[i].push(j)));
 function dfs(U){
  if(se.has(U)||chosen.length>=best.length)return;
  se.add(U);
  let req=-1, score=Infinity;const budget=best.length-chosen.length-1;
  for(let j=0;j<pairs.length;j++)if(hits[j]<target){
   let a=pairs[j].length-hits[j],d=target-hits[j];
   if(a<d||d>budget)return;
   let s=d===1?a:a*(a-1)/2;
   if(s<score){score=s;req=j}
  }
  if(req===-1){best=chosen.slice();return}
  const a=pairs[req].filter(i=>!(U&m[i])), n=target-hits[req];
  function add(k,d,V){
   if(!d){dfs(V);return;}
   for(let i=k;i+d<=a.length;i++){
    let j=a[i];chosen.push(j);for(const r of Q[j])hits[r]++;
    add(i+1,d-1,V|m[j]);chosen.pop();for(const r of Q[j])hits[r]--;
   }
  }
  add(0,n,U);
 }
 dfs(0n);
 return [best.map(i=>L[i].slice(0,2)),se.size];
}
const F=bank(1)[0],E=bank(2)[0];
if(L.length!==40||truth(full)!==4||oneErase(full)!==6||
 F.length!==6||E.length!==10||Math.min(...pairs.map(q=>q.length))!==2)throw Error("budget");
if(JSON.stringify(L.filter(x=>(x[2]>>1^x[2]>>2)&1).map(x=>x.slice(0,2)))!=="[[14,1],[19,1]]")throw Error("one-lie pair");

```

These are finite identification costs for edited tapes, not a protocol for proving the unedited prime wall.
