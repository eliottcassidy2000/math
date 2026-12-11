# No finite Rule 30 end algebra of size 4 through 64

**FINITE-EXACT at the indicated time caps, with an infinite-input
consequence.** For the fixed right seed in the delayed Rule 30 tournament,
the Boolean algebra of out-neighborhoods modulo finite sets cannot have
4, 8, 16, 32, or 64 atoms. If the first common clock of size four
occurs at address i, the common clock is at least 128 by address
i+103, and 103 is sharp. This is for every unknown left input,
not just the single-cell seed or a finite tape census. Finite end
algebras of size at least 128, and finite unique peeling, remain open.

## Swap the direction of the finite-state search

In [Lagrange’s end-algebra theorem](lagrange_rule30_delayed_tournament_intrinsic_dyadic_end_algebra_20261211.md)
the chronological diagonals obey
`D_i(t+1)=D_i(t) XOR (D_(i-1)(t) OR D_(i-2)(t))`.
The period of the first i+1 diagonals is a power of two, growing by
factors of at most two. An algebra with exactly P atoms is equivalent
to that common period eventually attaining and staying at P.

Fix a dyadic cap P. Read each whole P-periodic diagonal as a word,
including its value at t=0. A state is (u,v), a pair of adjacent such
words, and the initial state is (0,1), the negative-index zero and
the index-zero all-one words. A transition to (v,w) exists iff

    w(t+1) XOR w(t) = u(t) OR v(t)    on the time circle Z/P.

If the right-hand word has odd parity there are no solutions. If it
has even parity there are precisely two, both from prefix XOR and
distinguished by w(0). They are exactly the two possible choices of
the next input bit. Thus every bounded prefix is a reachable path;
conversely each path gives such an input prefix, by the triangular
recurrence. For an infinite input the equivalence holds by taking
every finite prefix. Temporal P-periodicity of each coordinate
implies temporal P-periodicity of its full prefix even if the
minimal period of the last pair has dropped. The reachability
argument never assumes the current pair remembers earlier periods.

Delete outdegree-zero states iteratively. What remains is exactly
the part with infinite continuation: a survivor can take an edge
to another survivor, and any infinite path avoids the pruning.
The deleted vertices form a DAG with no edges back to survivors.
A deleted vertex’s rank is one plus the largest deleted child
rank, with a leaf ranked one. Its rank is exactly the largest
number of further *capped states including itself* one can visit.
The earliest state with clock four must be entered from a pair
with period dividing two into a pair of period four. Conversely,
every such transition is a valid first period-four transition:
a path to that period-two pair might already have left the
two-period sector, but the reachable pair sources of all such
transitions can be checked against the separately explored cap-two
graph. The certificate below checks this inclusion.

| P | Reachable pairs | Survive pruning | Maximal rank at first period 4 |
|---:|---:|---:|---:|
| 2 | 7 | 5 | not applicable |
| 4 | 11 | 5 | 1 |
| 8 | 35 | 5 | 3 |
| 16 | 67 | 5 | 4 |
| 32 | 2,115 | 5 | 14 |
| 64 | 171,779 | 5 | 103 |

Every survivor in the table has both words of period dividing two,
and any infinite path from the start consists only of survivors.
Thus even when P=64, the only bounded cases are the two period-two
inputs previously identified by Lagrange. A longest path at P=64
contains 103 capped states from the first clock-four state; the
very next address must escape. The replay independently applies the
triangular time update to a literal maximizer prefix and verifies
that either added bit takes it from clock 64 to 128.

## Dictionary and primary source

The tower’s ordinary finite nodes are A000568 classes; the infinite
end invariant is the neighborhood algebra modulo finite changes.
This argument uses chronological labels for the intermediate
two-word presentation, retains every possible t=0 phase choice,
then returns a bound on the size of the *unlabeled* invariant.
It does not recover the labels, nor claim a full isomorphism
criterion. [S153’s finite word-interface and recognizable-series
routes](../../00-navigation/S153.md) suggested closing a local
extension language under all continuations before drawing a
global conclusion. In [Wolfram’s 1983 original paper, Fig. 8 and
its surrounding setup](https://files.wolframcdn.com/pub/www.stephenwolfram.com/pdf/statistical-mechanics-cellular-automata.pdf#page=10),
the simulation uses a **spatial** ring and detects a repeated
full configuration in time. Here the ring instead runs in
**time**, and the entire reachable graph is searched in the
address direction. The two periodicity questions are different.
Next test: bound the reachable graph under simultaneous time
translation, or find an invariant that excludes a reachable
nonalternating directed cycle for arbitrary dyadic P.

## Reproducible certificate

```js
const capTwo = new Set();
function cert(P){
 const M=(1n<<BigInt(P))-1n;
 function split(u){let w=u;for(let j=1;j<P;j*=2)w^=w<<BigInt(j);if(w>>BigInt(P-1)&1n)return [];w=w<<1n&M;return [w,w^M];}
 const nodes=[[0n,M]],pred=[-1],es=[],seen=new Map([[M,0]]);
 const key=(u,v)=>u<<BigInt(P)|v;
 for(let i=0;i<nodes.length;i++){
  const [u,v]=nodes[i];es.push(split(u|v).map(w=>{
   const k=key(v,w);let j=seen.get(k);if(j===undefined){j=nodes.length;nodes.push([v,w]);pred.push(i);seen.set(k,j);}return j;
  }));
 }
 const parents=nodes.map(()=>[]),remain=es.map(e=>e.length),rank=nodes.map(()=>1),Q=[];
 for(let i=0;i<es.length;i++){for(const j of es[i])parents[j].push(i);if(!remain[i])Q.push(i);}
 for(let i=0;i<Q.length;i++){
  const j=Q[i];for(const k of parents[j]){rank[k]=Math.max(rank[k],rank[j]+1);if(--remain[k]===0)Q.push(k);}
 }
 let live=0,entry=0,count=0;const mask2=(1n<<BigInt(P-2))-1n;
 const tw=(u,v)=>(u>>2n)===(u&mask2)&&(v>>2n)===(v&mask2);
 if(P===2)for(const [u,v] of nodes)capTwo.add((u&3n)+","+(v&3n));
 let first4=0,start=-1;
 for(let i=0;i<nodes.length;i++)if(tw(...nodes[i]))for(const j of es[i])if(!tw(...nodes[j])){if(remain[j]||!capTwo.has((nodes[i][0]&3n)+","+(nodes[i][1]&3n)))throw Error('first four');if(rank[j]>first4){first4=rank[j];start=j;}}
 let head='';if(start>=0){let j=pred[start];while(j>=0){head=String(nodes[j][1]&1n)+head;j=pred[j];}}
 let witness='';while(start>=0){witness+=String(nodes[start][1]&1n);let z=es[start].find(j=>!remain[j]&&rank[j]===rank[start]-1);start=z??-1;}
 if(witness.length!==first4)throw Error('witness');
 for(let i=0;i<nodes.length;i++){
  if(remain[i]){
   const [u,v]=nodes[i],S=(1n<<BigInt(P-2))-1n;
   if((u>>2n)!==(u&S)||(v>>2n)!==(v&S))throw Error("live beyond two");
   live++;
   for(const j of es[i])if(!remain[j]){count++;entry=Math.max(entry,rank[j]);}
  }
 }
 return {P,total:nodes.length,live,entry,count,first4,head,witness};
}
const got=[2,4,8,16,32,64].map(cert);const expected=[[7,0],[11,1],[35,3],[67,4],[2115,14],[171779,103]];
function direct(s){
 let a=0n;for(let i=0;i<s.length;i++)a|=BigInt(s[i])<<BigInt(i);
 const mask=(1n<<BigInt(s.length))-1n;let b=a,p=0;
 do{b=(b^((b<<1n)|(b<<2n)))&mask;p++;if(p>128)throw Error("direct cap");}while(b!==a);
 return p;
}
got.forEach((g,i)=>{
 if(g.total!==expected[i][0]||g.first4!==expected[i][1]||g.live!==5)throw Error("table");
 if(g.first4){
  if(direct(g.head)!==2||direct(g.head+g.witness[0])!==4||
     direct(g.head+g.witness)!==g.P||direct(g.head+g.witness+"0")!==2*g.P||
     direct(g.head+g.witness+"1")!==2*g.P)throw Error("direct witness");
 }
});
console.log(got);
```
