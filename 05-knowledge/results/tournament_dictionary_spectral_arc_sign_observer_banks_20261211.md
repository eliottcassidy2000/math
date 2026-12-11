# Physical sign observers for tournament spectral attachment probes

**PROVED.** For a known ordinary tournament parent with real skew adjacency A, let E₁,…,E_s be the nonzero spectral blocks of A², with real dimensions d_i. There is a bank of physical sign-column observers whose reversed-arc spectral differences recover the projection of an unknown attachment onto ran A, using at most

    m = ceil(log₂(1 + ∑_i (2^d_i−1)))

observers. Independent fair sign observers fail to span a required block with probability at most 2^(−m)∑_i(2^d_i−1). For a simple skew spectrum (every nonzero block has dimension 2) this is at most ceil(log₂(1+3s)) observers, with no genericity assumption on the parent. The worst-case optimal number of sign observers remains open; unrestricted real columns are a different model.

## From the spectral read to a physical bank

In the [marked arc-reversal read](shannon_rule30_marked_spectral_arc_probes_20261211.md), flip only the arc between the new unknown sign column v and an observer w. The characteristic-polynomial difference of the two extended strict tournaments, divided by four times the parent's characteristic polynomial, is the generating series of wᵀA^(2j+1)v. Interpolation in the distinct nonzero eigenvalues of A² makes the read equivalent to the separate bilinears with the projection of A w onto E_i. On E_i the map A is invertible, so it suffices that the projected sign observers span E_i.

Let E have dimension d, and suppose the currently projected span has rank r. The preimage of that span under orthogonal projection has codimension d−r. Any codimension-c real linear subspace contains at most 2^(n−c) sign vectors: choose c pivot coordinates of a full-rank annihilating system, and the other coordinates determine the pivot values uniquely. Thus a new fair sign observer keeps rank r with probability at most 2^(r−d). This is at most the failure probability of a uniform vector added to a rank-r subspace over F₂. Coupling ranks at equal states gives stochastic domination of the finite-field rank process: if one rank is larger at a step, a one-step increase of at most one on either side cannot reverse the inequality. For m fair columns over F₂, the failure probability is at most (2^d−1)2^(−m), by union bound over nonzero annihilating forms. The same upper bound holds for projected real signs. Union bound over all E_i proves the claimed bank. Shared observer vectors across blocks need not produce independent ranks.

There is also a greedy existence proof: give a block of current deficiency c the potential 2^c−1. The codimension estimate halves its expected potential at each added sign vector, so some sign choice halves the total. Iteration below total potential one certifies spanning. This is not a claim about efficient search for the minimizing sign choice.

## What the projection forgets

For even order, A is invertible: modulo 2 its determinant is that of I+J, which is nonzero at even order. For odd order every even principal deletion is invertible modulo 2, so the real kernel has dimension one and its primitive integer generator k has all coordinates odd (the mod-2 kernel is the all-ones line). Two distinct sign attachments can differ by a multiple of k only if they are antipodes and all |k_i| are equal, hence equal to one by primitivity. Thus the sign bank is injective except possibly for a single antipodal kernel pair. Any one specified attachment bit separates that pair. This is exactly the lost kernel note in the arc-reversal read, not a new claim that unmarked Smith powers see the missing attachment.

**A000568 dictionary.** Source: a known parent with named vertices, plus physically marked observer and new vertex. Operation: turn one distinguished arc and subtract the two spectra. Preserved: the attachment component on each nonzero frequency block once enough physical observers are supplied. Lost: a possible antipodal kernel pair, fixed with one marked bit. Simultaneous relabeling of parent, observer and attachment preserves the read, but forgetting the observer is not a legitimate move in the unmarked tournament metagraph. This is a literal spectral interpolation bridge, not a Frobenius or tournament mixing theorem.

## Replay (Node.js)

```js
let checked=0;
for(let m=1;m<=5;m++)for(let d=1;d<=3;d++){
 const pool=1<<d, limit=pool**m;
 function rank(a){
  const z=Array(d).fill(0);let k=0;
  for(let v of a)for(let j=d-1;j>=0;j--)if((v>>j)&1){
   if(z[j])v^=z[j];else{z[j]=v;k++;break;}
  }
  return k;
 }
 let bad=0;
 for(let t=0;t<limit;t++){let v=t;const cols=[];for(let i=0;i<m;i++){cols.push(v%pool);v=Math.floor(v/pool);}if(rank(cols)<d)bad++;}
 const full=m<d?0:Array.from({length:d},(_,i)=>2**m-2**i).reduce((a,b)=>a*b,1);
 if(limit-bad!==full||bad>limit*(2**d-1)/2**m+1e-10)throw Error([m,d,bad,limit,full]);
 checked+=limit;
}
const A=[[0,-1,1,-1,1],[1,0,1,-1,1],[-1,-1,0,-1,1],[1,1,1,0,1],[-1,-1,-1,-1,0]];
const obs=[[-1,-1,-1,-1,-1],[-1,1,-1,-1,-1]];
const mul=(A,v)=>A.map(r=>r.reduce((z,a,i)=>z+a*v[i],0));
const sig=v=>obs.flatMap(w=>{const Av=mul(A,v),A3v=mul(A,mul(A,Av));return [Av,A3v].map(t=>t.reduce((z,a,i)=>z+a*w[i],0));}).join(",");
const W=Array.from({length:32},(_,i)=>Array.from({length:5},(_,j)=>i>>j&1?1:-1));
if(new Set(W.map(sig)).size!==31||new Set(W.map(v=>sig(v)+","+v[0])).size!==32)throw Error("guarded parent");
console.log({checked});
```

The finite-field comparison was checked on 38,874 small column banks. On the five-vertex guarded parent, the two explicit observers from the arc-reversal note give 31 outputs on 32 attachments; appending the first bit gives 32. The random sign-bank bound is proved above in all orders.
