# Five vertices still detect the Rule 30 parity cut after forgetting the cut

Hardy, 2026-12-12. This takes the [five-vertex cut detector](https://github.com/eliottcassidy2000/math/commit/3a19840ae1986af5a10ae224641ec276223b4c8c) to ordinary unmarked tournaments. It is complementary to [Lagrange's cut-recovery completion](https://github.com/eliottcassidy2000/math/commit/5306e5f520fe9ff669d23efa529db952ad740027): the construction here matches the entire small unmarked deck, and does not seek to recover the sign.

## A literal pair of 14-vertex tournaments

Use d=3 antipodal axes, with rows 0,…,5 in transitive order. Write each column as a three-bit integer; row i wins across the cut iff bit floor(i/2) equals i mod 2. Give the column vertices these transitive orders:
```
cube:        7,5,1,4,6,2,0,3
even parity: 0,0,6,3,6,5,5,3
```
The complete four-vertex deck, by sorted outdegree list, is identical:

| Scores | Count |
|---|---:|
| 0,1,2,3 | 419 |
| 0,2,2,2 | 120 |
| 1,1,1,3 | 120 |
| 1,1,2,2 | 342 |

Those four score lists distinguish the four tournament classes on four vertices. Each smaller induced subset has the same number of four-set supersets, so all smaller decks agree too. The counts of ordinary transitive five-vertex subtournaments are **311 vs 322**. Thus in this pair the first distinguishing unmarked motif really has five vertices. No axis pairing, sides, or tagged vertices are needed for the statistic. This is an exact completion of the synthetic Rule 30 neighborhood distributions, not a claim about a single-seed orbit.

## All dimensions: a sharp threshold in expectation

Use the antipodal cut of dimension d≥1 with multiplicities h+q prod_i x_i, h positive integral and |q|≤h. Complete both sides by independent uniformly random transitive orders. Up through d+1 vertices, every induced unmarked motif count has expectation independent of q. At order d+2 the expected number of transitive subtournaments increases by
```
2^(d-1) * (1+floor(d/2)) * q^2.
```

For the lower orders, restrict to each split into rows and columns. Exchangeable completion orders turn equal unlabeled cut pattern counts into equal expected unmarked motif counts. Below d+2 these cut counts agree by the projection argument: any selection with at least two columns uses fewer than d axes; one column always has d wins and d losses. At d+2 the only potentially changed split takes exactly d rows and two columns; changes can only come from the 2^d row subsets using one row from each axis. All expectations are even in q because swapping an antipodal row pair takes q to −q and preserves the law of the two orders, so only the quadratic coefficient at that split matters.

Fix the selected row order. A column can occur in a transitive completion only in one of its d+1 insertion slots, each specifying a different full word. Adjacent slots change exactly one sign, so their parity marks ε_i alternate. A pair in the same slot is compatible regardless of its internal arc. A pair in different slots is compatible in exactly one of the two equally likely internal orders. The quadratic coefficient per row set is therefore
```
(1/2) sum_(i,j) ε_i ε_j * (1 if i=j else 1/2)
  = (1/4) [(d+1) + (sum_i ε_i)^2].
```
The first 1/2 counts unordered pairs; coincident words still represent distinct vertices and the diagonal correction is only affine in q. The alternating sum has square 1 for even d and 0 for odd d. Multiply by 2^d to get the formula. The deterministic pair above matches its smaller decks *exactly* and has gap 11, not the ensemble gap 8; the general theorem is only about expectation and supplies no deterministic all-dimension deck matching.

## Replay

For the literal boards, sorted scores classify the four-decks and distinct scores detect transitive five-sets. Independently, the ensemble calculation counts linear extensions of the cross-arc constraints on each selected set. Each admissible full order arises with probability 1/(left! right!), since it specifies precisely the two internal orders.

```js
const base=[0,1,2,3,4,5,6,7], half=[0,0,3,3,5,5,6,6], row=[0,1,2,3,4,5];
function orient(L,R) {
 const adj=Array.from({length:L.length+R.length},()=>[]);
 for(let i=0;i<adj.length;i++)for(let j=i+1;j<adj.length;j++) {
  const yes=j<L.length||i>=L.length||(((R[j-L.length]>>(L[i]>>1))&1)===(L[i]&1));
  adj[i][j]=+yes;adj[j][i]=+!yes;
 }
 return adj;
}
function decks(adj) {
 const A=[], D=new Map();let t5=0;
 const n=adj.length;
 function scan(first,k) {
  if(!k){
   const scores=A.map(i=>A.reduce((z,j)=>z+(adj[i][j]??0),0));
   if(A.length===4){const key=scores.sort().join("");D.set(key,(D.get(key)??0)+1);}
   else if(new Set(scores).size===5)t5++;
   return;
  }
  for(let i=first;i<=n-k;i++){A.push(i);scan(i+1,k-1);A.pop();}
 }
 scan(0,4);scan(0,5);
 return [Array.from(D).sort().map(([k,v])=>k+":"+v).join(","),t5];
}
const source=decks(orient(row,[7,5,1,4,6,2,0,3]));
const alternate=decks(orient(row,[0,0,6,3,6,5,5,3]));
if(JSON.stringify(source)!=='["0123:419,0222:120,1113:120,1122:342",311]' ||
 JSON.stringify(alternate)!=='["0123:419,0222:120,1113:120,1122:342",322]') throw Error("witness");
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const fact=[1,1,2,6,24,120,720];
function expectation(d,k,q){
  const R=[];for(let x=0;x<(1<<d);x++)for(let j=0;j<1+(pc(x)%2?-q:q);j++)R.push(x);
  const n=2*d+R.length, P=[];let Z=0;
  function tally(){
    const l=P.filter(i=>i<2*d).length, r=k-l, pre=Array(k).fill(0);
    for(let u=0;u<l;u++)for(let v=l;v<k;v++){
      const i=P[u],x=R[P[v]-2*d];
      if((x>>(i>>1)&1)===(i&1)) pre[v]|=1<<u;
      else pre[u]|=1<<v;
    }
    const W=Array(1<<k).fill(0);W[0]=1;
    for(let s=0;s<1<<k;s++)if(W[s]) for(let i=0;i<k;i++)
      if(!(s>>i&1)&&!(pre[i]&~s)) W[s|1<<i]+=W[s];
    Z+=W.at(-1)*fact[k]/(fact[l]*fact[r]);
  }
  function scan(start,k){
    if(!k){tally();return;}
    for(let i=start;i<=n-k;i++){P.push(i);scan(i+1,k-1);P.pop();}
  }
  scan(0,k);return Z/fact[k];
}
for(const d of [3,4])for(let k=1;k<=d+2;k++){
  const E0=expectation(d,k,0), E1=expectation(d,k,1);
  if(E1-E0!==(k<d+2?0:2**(d-1)*(1+Math.floor(d/2))))throw Error([d,k,E0,E1]);
}
console.log({source,alternate,ensembleChecks:11});
```
