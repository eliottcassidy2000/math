# The sharp trusted width for deletion followed by substitution

Read all raw symbols in the 58-label cap-14 mode-2 shape bank. Delete exactly d symbols at unknown positions, compact, then allow at most t substitutions. A single arbitrary checksum bit observes the compacted word, not the trusted Rule 90 window or fault locations. The decoder uses the trusted contiguous window and that bit. A raw symbol is either a bit or a whole gap register, never a mix. This is not a polynomial-degree or minimum-tap claim.

## Full shape: ten trusted cells are globally necessary

No contiguous window shorter than ten cells can recover the full shape after **even one substitution with no deletion**, in either raw alphabet. This is not only a lower bound at depth 45. Among ten-cell windows, the unique robust choice is depth 45, offset 1, and its first failing deletion counts are:

| Allowed substitutions | Bit deletions: first failure | Gap deletions: first failure |
| ---: | ---: | ---: |
| 0 | 3 | 3 |
| 1 | 2 | 1 |
| 2 | 1 | 0 |

So this already known [twelve-tap single-deletion-plus-flip chart](https://github.com/eliottcassidy2000/math/blob/21ce4f53c487282b6cfa5f35c193c245db7e1206/research/gilbreath_cap14_compound_blind_deletion_flip_exact_twelve_20261214.md) can in fact handle **two unflagged flipped bits when no deletion occurs**, with all raw bits and an unrestricted checksum. With a wrong gap, even one compacted gap deletion defeats it. None of the 1,225 nine-cell windows survives one substitution; any narrower window is a projection of a nine-cell window on the same row if it fits, or is determined via Rule 90 by the full nine-cell row at depth 48 otherwise. Hence the global lower bound on width.

## Fixed suffix: the pure-deletion winners also win with substitutions

For the successor flag and earlier-trial set, keeping seven trusted cells, the best tolerable deletion counts with t=0,1,2 are bit (26,24,22) and gap (18,16,14). The bit winner remains depth 50, offset 0; the two gap winners remain depth 45, offsets 2 and 3. This extends [the pure-deletion chart scan](https://github.com/eliottcassidy2000/math/blob/6d7d18fd112e42682fc86c02f6a638fa80de502c/research/gilbreath_cap14_best_contiguous_charts_for_compacted_deletion_20261214.md). It does not claim the same winning charts for more substitutions or if the target must transport through a predecessor.

## Exact test and a general slope bound

Compute L_q(x,y), the longest alignment of two ordered subsequences with at most q mismatched positions. Two noise sets first overlap at d=N−L_(2t): split the mismatches between the two input words to form a common received word. Process these overlap edges in increasing weight, carrying parity 0; use the conflict edges at parity 1 from the start. As in [the fixed-chart frontier](https://github.com/eliottcassidy2000/math/blob/b86a6b0409544678a9ec55ba5b81f1d916d35daf/research/cauchy_gilbreath_compacted_loss_substitution_frontier_20261214.md), the first inconsistent signed component is both necessary and sufficient for failure. Here a three-dimensional prefix DP computes the longest length directly for every mismatch budget through four, then reuses those weights across all windows. Explicit paired-subsequence enumeration agreed on all 713 unordered input pairs, including identical inputs, through length five.

**General slope bound:** One more allowed substitution can reduce the first failing deletion count by at most two, even when the obstruction chains across trusted fibers. From an optimal alignment at q+1, drop one mismatched position if needed; thus L_q ≤ L_(q+1) ≤ L_q+1. Consequently each overlap edge enters at most two steps earlier per extra substitution. Any inconsistent signed cycle at the new threshold then already exists at most two deletion steps later under the old substitution budget. The reverse monotonicity is immediate. This explains why the observed seven-cell slopes cannot beat two per substitution, but not why the optima attain the bound. The same bound applies to the best chart at fixed width by taking maxima.

Archive tests came from [chart selection](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/compacted-deletion-chart-frontier.md), [shared versus independent register budgets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/register-pilots-and-product-budgets.md) and [marked matrix halves](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/marked-binary-matrix-halves). The two targets require different conflict matrices on the same overlap graph. This is the finite wheel-model bank, not occurrence at consecutive primes or a prime-2 wall bound.

## Replay

Copy the [pinned shape enumerator](https://github.com/eliottcassidy2000/math/blob/b5374810e8920e5149e7a96c9464f549cf8cf60b/research/replay_gilbreath_cap14_tap_conflict_graph_20261214.js) up to its first call and the function `haz` from [Euler's diagnostic](https://github.com/eliottcassidy2000/abstract-structures/blob/08c4e44496c11a8bd1d552f4171dfeeb0ab80a8d/cards/marked-ray-escape/gilbreath-cap14-suffix-hazard-noisy-taps.md). Run the following inside a function. An entry in `stats` is [first failure, number of attaining charts, first chart locations]. The array indexed by target 0 is the fixed suffix; target 1 is full shape. A no-conflict window is counted separately.

```js
const A=shapes(), {G,R}=haz(A,58,1,0,0), X=G.map(g=>g.flatMap(x=>[x&1,x>>1&1,x>>2&1]));
function lengths(a,b,H=4){
 const m=b.length+1,n=a.length+1,N=n*m, out=[];let last=new Uint16Array(N), cur=new Uint16Array(N);
 for(let h=0;h<=H;h++){
  for(let i=1;i<n;i++){
   let k=i*m;
   for(let j=1;j<m;j++){
    const t=k+j,d=t-m-1;
    const diag=a[i-1]===b[j-1]?cur[d]+1:(h?last[d]+1:0);
    cur[t]=Math.max(cur[t-m],cur[t-1],diag);
   }
  }
  out.push(cur[N-1]);
  [last,cur]=[cur,last];
 }
 return out;
}
function matrix(W){
 const D=Array.from({length:3},()=>G.map(()=>new Uint16Array(G.length)));
 for(let i=0;i<W.length;i++)for(let j=i+1;j<W.length;j++){
  const a=lengths(W[i],W[j]);
  D.forEach((d,k)=>d[i][j]=d[j][i]=W[0].length-a[2*k]);
 }return D;
}
const m=[matrix(X),matrix(G)];
function first(E,D){
 const V=[...new Set(E.flat())], edges=[];
 for(let i=0;i<V.length;i++)for(let j=i+1;j<V.length;j++)edges.push([V[i],V[j],D[V[i]][V[j]]]);
 edges.sort((a,b)=>a[2]-b[2]);
 const p=G.map((_,i)=>i), r=G.map(()=>0);
 function root(i){let h=0;while(p[i]!==i){h^=r[i];i=p[i];}return [i,h];}
 function join(i,j,e){const [a,u]=root(i),[b,v]=root(j);if(a===b)return (u^v)===e;p[a]=b;r[a]=e^u^v;return true;}
 for(const [i,j] of E)if(!join(i,j,1))return 0;
 for(const [i,j,z] of edges)if(!join(i,j,0))return z;
 throw Error("did not fail");
}
const output={};
for(const [k,full] of [[6,0],[7,0],[8,0],[7,1],[8,1],[9,1],[10,1]]){
 const stats=m.map(q=>q.map(()=>[-1,[]])), all=[], empty=[];
 let T=G.map(g=>g.map(x=>x&1));
 for(let d=0;T[0].length>=k;d++,T=T.map(r=>r.slice(1).map((v,i)=>v^r[i]))){
  for(let j=0;j+k<=T[0].length;j++){
   const F=new Map;T.forEach((r,i)=>{const s=r.slice(j,j+k).join();if(!F.has(s))F.set(s,[]);F.get(s).push(i);});
   const E=[...F.values()].flatMap(f=>f.flatMap((u,i)=>f.slice(i+1).flatMap(v=>full||R[u][0]!==R[v][0]||R[u][1]!==R[v][1]?[[u,v]]:[])));
   if(!E.length){empty.push([d,j]);continue;}
   const vals=m.map(q=>q.map(D=>first(E,D)));
   all.push([d,j,vals,E.length]);
   vals.forEach((a,c)=>a.forEach((v,t)=>{
    let s=stats[c][t];if(v>s[0]){s[0]=v;s[1]=[];}if(v===s[0])s[1].push([d,j,E.length]);
   }));
  }
 }
 output[[k,full]]={stats:stats.map(q=>q.map(([h,p])=>[h,p.length,p.slice(0,6)])),empty:empty.length,marked:all.filter(([d,j])=>(d===44&&j===3)||(d===45&&(j===1||j===2||j===3))||(d===50&&j===0))};
}
const eq=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error([a,b]);};
function project(k,b){return output[[k,b]].stats.map(r=>r.map(t=>t.slice(0,2)));}
eq(project(7,0),[[[27,1],[25,1],[23,1]],[[19,2],[17,2],[15,2]]]);
eq(project(9,1),[[[2,31],[0,1225],[0,1225]],[[1,31],[0,1225],[0,1225]]]);
eq(project(10,1),[[[3,1],[2,1],[1,1]],[[3,1],[1,1],[0,1176]]]);
return output;
```
