# Pascal parity tapes are cuts of a series–parallel graph

2026-12-13. Exact for the linear Newton/Pascal code. Generalizes the
[one-pin fault-tolerant guard](https://github.com/eliottcassidy2000/math/commit/0dd9bf658031e980f61d355836d07be76bdd2e16)
to many hard pins, arbitrary finite mixed banks, optional reads of either
sign, and arbitrary costs. The graph is not a statement about nonlinear
integer lifts.

## Literal construction

Write C(P,H) for the F2 evaluations of the first H digit monomials, in
index order. A graph cut word assigns a potential in F2 to each vertex
and labels an edge by the difference of its endpoints. At P=1 start from
one edge. Write M=P/2.

* If H<=M, construct the smaller graph for (M,H) and replace each edge
  by two parallel edges, indexed in the low and high coordinate halves.
  The two labels are identical, exactly the Newton split.
* If H>M, construct the smaller graph for (M,H-M) and subdivide each
  edge once, indexing the two resulting edges in the two halves.
  The pair of labels can be arbitrary subject to their XOR being the
  old label, since the intermediate potential is free independently on
  each edge. This is exactly f(x,b)=a(x)+b g(x), with unrestricted a
  and g in C(M,H-M).

This proves equality of cut words, not just equality of dimension. The
old start and end vertices serve as graph terminals and every
replacement has a binary series/parallel parse tree.

The graphic dictionary makes some guard facts immediate. A set of
trusted binary edge labels extends iff its cycles have XOR zero
(propagate potentials in each component). With one trusted 1 on a
marked edge and every other chosen read prescribing 0, robust guarding
against e bad reads is exactly having e+1 edge-disjoint zero paths
between the marked edge’s endpoints, by max flow/min cut. Trusted zero
edges, if any, can first be contracted. A cheapest fixed list of eligible
reads then follows by unit-capacity min-cost flow. Arbitrary hard 1s
and mixed optional reads instead use the state vector below.

## Arbitrary prime alphabet, mixed marks, and the exact optimizer

For P=p^m, put M=P/p and t=floor((H-1)/M), J=H-tM. Over F_p the
digit monomial split, with largest digit b, is

    f(x,b) = a_0(x)+a_1(x)b+...+a_(t-1)(x)b^(t-1)+g(x)b^t,
    g in C(M,J), each a_j an arbitrary function on the lower digits.

Thus replace every position from the smaller code by a p-way node
labeled t. Its incoming symbol g controls the highest coefficient,
and the lower coefficients on this node can be chosen independently
of other nodes. The root incoming symbol is unconstrained because
C(1,1) consists of all constants. For p=2,t=0 and t=1 these are
precisely parallel and series, respectively.

For a fixed selected bank define V(z) on every node to be the least number
of disagreements with selected reads below it, conditional on its incoming
symbol z; give a hard violation cost infinity. At leaves, sum the local
disagreements. At an internal node minimize the sum of child costs over
the p^t choices of lower coefficients, separately for each z. Minimize
over z at the root. This gives the distance from an arbitrary mixed
reply bank to the feasible code, without requiring all replies to be cold.

To optimize marks, fix the required distance k=e+1 and truncate each
component of V at k. At each node keep the minimum price for each
attainable vector in {0,...,k}^p. At a leaf enumerate the local options
(one candidate read may be chosen or declined; multiple physical reads
of different target symbols can use a local count DP). Hard pins are
mandatory and incur no choice cost. At an internal node combine each
possible tuple of child vectors by the exact recurrence above and keep
the cheapest realization of the resulting truncated vector. At root
require the all-k vector. Backtracking constructs a minimum-price bank.
Truncation commutes with these sums and minima because disagreement
costs are nonnegative. This is polynomial in P and k for any fixed p,
and handles forbidden marks without changing the recurrence.
An infeasible hard bank has distance infinity and already excludes the
code; this is the correct zero-price outcome.

For p=2, the two entries are distances at equal or unequal terminals.
Parallel combines them by componentwise addition. Series takes the
two min-plus sums of alternatives for each relative terminal label.
This distinguishes checking a circuit on a chosen bank from finding
the cheapest robust mixed bank.

## Replay

333 reproducible small mixed banks, including binary periods 4 and 8
and ternary periods 3 and 9, compared against all admissible words and
all subsets of candidate reads. One optional or hard read per position
is enough for the replay.
```js

const choices=(p,n)=>Array.from({length:p**n},(_,i)=>Array.from({length:n},(_,j)=>Math.floor(i/p**j)%p));
function graph(p,P,H) {
  if(P===1)return 0;
  const M=P/p,t=Math.floor((H-1)/M),J=H-t*M;
  const rep=x=>typeof x==="number"?[t,Array.from({length:p},(_,b)=>x+b*M)]:[x[0],x[1].map(rep)];
  return rep(graph(p,M,J));
}
function opt(p,P,H,k,L) {
  const C=(g)=>g===Infinity?k:Math.min(k,g),opts=Array.from({length:p},(_,t)=>choices(p,t));
  function dp(G){
    const out=new Map();
    function set(a,c){const z=a.join(",");if(c<(out.get(z)?.[1]??Infinity))out.set(z,[a,c]);}
    if(typeof G==="number"){const [v,w,hard]=L[G];const d=Array.from({length:p},(_,x)=>hard&&x!==v?k:0);set(d,0);
      if(!hard&&Number.isFinite(w))set(d.map((z,x)=>C(z+ +(x!==v))),w);
      return [...out.values()];}
    const [t,K]=G,D=K.map(dp);
    function combine(B,cost) {
      if(B.length<p){for(const [a,c] of D[B.length])combine(B.concat([a]),cost+c);return;}
      const d=Array.from({length:p},(_,g)=>Math.min(...opts[t].map(a=>C(B.reduce((s,V,b)=>s+V[(a.reduce((z,v,j)=>z+v*b**j,0)+g*b**t)%p],0)))));
      set(d,cost);
    }
    combine([],0);
    return [...out.values()];
  }
  return Math.min(Infinity,...dp(graph(p,P,H)).filter(([v])=>v.every(x=>x===k)).map(([,w])=>w));
}
function brute(p,P,H,k,L){
 const m=Math.round(Math.log(P)/Math.log(p)),ds=choices(p,m);
 const E=ds.map(x=>ds.slice(0,H).map(j=>j.reduce((s,e,i)=>s*x[i]**e,1)%p));
 const W=choices(p,H).map(a=>E.map(e=>e.reduce((s,z,i)=>s+z*a[i],0)%p)).filter(w=>L.every(([v,c,h],i)=>!h||v===w[i]));
 let ans=Infinity;
 for(let b=0;b<2**P;b++){let c=0;for(let i=0;i<P;i++)if(b>>i&1)c+=L[i][2]?Infinity:L[i][1];
 if(c<ans&&W.every(w=>w.reduce((z,x,i)=>z+((b>>i&1)&&x!==L[i][0]?1:0),0)>=k))ans=c;}
 return ans;
}
let tests=0,seed=919;const rnd=k=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return (seed>>>0)%k;};
for(const [p,P] of [[2,4],[2,8],[3,3],[3,9]])
for(let H=1;H<=P;H++)for(let j=0;j<(p===3&&P===9?7:18);j++){
  const L=Array.from({length:P},()=>[rnd(p),rnd(7)+1,rnd(5)===0]);
  const k=1+rnd(3),a=opt(p,P,H,k,L),b=brute(p,P,H,k,L);
  if(a!==b)throw Error(JSON.stringify({p,P,H,k,L,a,b}));
  tests++;
}

console.log(tests);
```
