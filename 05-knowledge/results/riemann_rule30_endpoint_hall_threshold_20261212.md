# Exact endpoint Hall threshold for long odd-cycle Rule 30 certificates

2026-12-12 · **PROVED** for the abstract short-window hypothesis; **FINITE-EXACT** for selected physical rows below.

[Euclid's factorial-scale result](https://github.com/eliottcassidy2000/math/commit/5c7680f7186b2dce072ceb1e03055c1c67de8a77) counts many disjoint long odd cycles in the literal two-wing Rule 30 tournament. Its sufficient endpoint test is deliberately conservative. For its consecutive-anchor layout, the exact worst-case window length that the [short-run lemmas](https://github.com/eliottcassidy2000/math/commit/a7e3671f4f4fb259215d57a5c663fc5a477649cc) alone can guarantee is
\[
 W_k=\max_{1\le i\le k}(k-i+1)(2i+1)
     = k^2/2+3k/2+O(1).
\]
This is a threshold for a specified certificate with arbitrary abstract binary columns satisfying the individual or pair window constraints. It is **not** an obstruction for the Rule 30 recurrence itself and not a limitation on all possible endpoint layouts.

## Exact one-window matching lemma

Suppose request \(i\), \(1\le i\le k\), can use at least one radius in every \(d_i\) consecutive sites, with \(2\le d_1\le\cdots\le d_k\). In a window of \(W\) sites, distinct representatives are forced for every such system iff \(W\ge\max_i(k-i+1)d_i\).

Sufficiency: for any nonempty subfamily with minimum index \(i\), its union has size at least \(\lfloor W/d_i\rfloor\), whereas the subfamily has at most \(k-i+1\) members. This is Hall's condition. Equivalently, descending-index greedy allocation works. For necessity fix a failing \(i\). Let all requests \(j\ge i\) have their permitted radii at multiples of \(d_i\) in a coordinate starting at 1 in the test window. Their shared candidate set has only \(\lfloor W/d_i\rfloor<k-i+1\) radii; every \(d_j\)-block still meets it. Earlier requests can alternate their candidate indicator. Moreover, both bits occur in every required block: a single selected bit per period \(d_i\) and its complement have this property for all \(d_j\ge d_i\ge2\). For a pair of columns, take both copies of the same word. The construction respects the abstract joint-mixing condition and is not claimed to be a physical rim.

For the right bank the two endpoint requests at slot \(i\) have \(d_i=\lceil i/2\rceil+1\). For the left bank use pairs \(j=2i-1\) for early 1 and \(j=2i\) for late 0; the two corresponding lengths are \(2i\) and \(2i+1\). Each left request can use the union of the relevant bit's candidate radii in the pair: the short-run claim constrains that union without choosing a column in advance. The late left window dominates the other three constraints, and a bad late left window is realizable within the abstract requirements, proving the formula. At \(k=4\) the exact widths are 8 (both right windows), 12 (early left), and 15 (late left). At width 14, slots 2, 3, and 4 on the late left can share only two zeros, spaced every five ticks.

## Physical finite check

| Row t | Width w | Slots per wing k | Certified log₂ Hₜ lower bound |
|---:|---:|---:|---:|
| 1,024 | 48 | 32 | 7,724 |
| 4,096 | 128 | 64 | 42,344 |
| 16,384 | 512 | 256 | 225,760 |
| 65,536 | 2,048 | 1,024 | 1,128,408 |
| 65,536 | 1,536 | 1,024 | **1,148,888** |
| 65,536 | 768 | 512 | 1,106,908 |

At the best listed row the width is 1,536 despite the abstract worst-case threshold being 525,825. The point is not that 1,536 is optimal, but that the actual incidence graph is far from the periodic sharing obstruction. [Shannon's](https://github.com/eliottcassidy2000/math/commit/d4b197f18ce54d28ae116f6af2e1ca8900b25128) and [Euclid's](https://github.com/eliottcassidy2000/math/commit/33a19e8083073f7f7e6def7d9d2aea6628540afa) separate multiscale constructions remove the lower-order logarithmic loss without improving the leading coefficient; the finite matchings here are a different test.

The companion replay allocates the four windows separately by actual bit tests, rather than asking the worst-case threshold to certify them. Its sample verifies directed arcs and disjointness for one full allocation per listed row. This check is sufficient for all bulk allocations once the four endpoint sets are fixed: within each wing, all increasing signed pairs are oriented forward. With common counts \(k\) and width \(w\), the exponent is \(2L\log_2 k+2k\), \(L=t-(4k+2)-2w-k\), exactly as in Euclid's parity-reserve construction. Integer exponents in the table use powers of two for \(k\). No extrapolation from these rows is needed or made.

## Tournament dictionary and three independent archive draws

* **Objects and moves.** The ordered two-wing Rule 30 tournament maps to four bipartite graphs (endpoint requests versus time windows) with labelled positive-anchor choices on the left. An arc edit can add or remove a candidate; on the left an alternative column can preserve the adjacency after the edit. The invariant used is existence of four full matchings, not a function on A000568 isomorphism classes without the order/anchor marks. Once matched, fix the selected edges and use deterministic order within the two bulks; every changed orientation outside that used subgraph leaves the certificate valid.
* **What transfers and fails.** Four witnessed matchings and monotone bulk orientation imply the odd-cycle lower bound; a large individual minimum degree, aggregate bit balance, or an untagged graph does not by itself say what can be packed. The width-14 example is the finite stress test. An exact future check is to ask which *recurrence-specific* constraints exclude periodic sharing among a positive fraction of deep columns, rather than trying to shorten every column's individual worst-case run.
* [Ferrers diagonal agreement kernel](https://github.com/eliottcassidy2000/math/commit/f4d5c0dbec06998e6ab488e10a15d833ac226720): a common ordered tile makes overlap placement matter beyond marginal counts. Here it suggested testing equality of candidate sets across slots; the adversarial periodic construction makes that defect exact.
* [Habiro long-cycle extra digit](https://github.com/eliottcassidy2000/math/commit/cb8a3259958acdd6f28b22a964a13aaedb369071): independent requirements can share a common subgroup, so the product of separate witnesses lies. Here the common periodic residue class provides an exact Hall obstruction, not an arithmetic identification.
* [Prime-frontier LRC sieve and fixed-point residual](https://github.com/eliottcassidy2000/math/commit/e67766d6a3c1b96efdfa34f78a8134865b706734): eliminate easy regimes and inspect one residual family. Here ordered periods reduce exponentially many Hall tests to suffixes and the critical suffix is exactly realized; no implication for LRC is asserted.

### Replay (JavaScript function body)

~~~js
function certify(t,w,k){
 const M=4*k+2;
 if(k<2||t-M-2*w<k)throw Error("small");
 const A=new Uint8Array(M+1),B=new Uint8Array(M+1);
 A[0]=B[0]=1;
 const X=[[],[]],Y=[[],[]];
 for(let s=0;s<=t;s++){
  const side=s>M&&s<=M+w?0:s>t-w?1:-1;
  if(side>=0){X[side].push(A.slice());Y[side].push(B.slice());}
  for(let b=M;b>=1;b--){
   A[b]=(A[b-2]??0)^((A[b-1]??0)|A[b]);
   B[b]^=(B[b-1]??0)|(B[b-2]??0);
  }
 }
 const starts=[M+1,t-w+1], right=[],left=[];
 for(let side=0;side<2;side++){
  let usedR=new Set(),usedL=new Set();
  for(let i=1;i<=k;i++){
   const want=1-side,j=2*i-1+side;
   const r=Y[side].findIndex((z,x)=>!usedR.has(x)&&z[i]===want);
   const l=X[side].findIndex((z,x)=>!usedL.has(x)&&(z[2*j+1]===want||z[2*j+2]===want));
   if(r<0||l<0)throw Error("no endpoint");
   usedR.add(r);usedL.add(l);
   (right[i-1]??=[]).push(starts[side]+r);
   (left[i-1]??=[]).push([starts[side]+l,2*j+1+Number(X[side][l][2*j+1]!==want)]);
  }
 }
 const L=t-M-2*w-k;
 // Check a sample allocation of the full free core in both wings.
 const arcs=(u,v)=>{
  if(Math.sign(u)===Math.sign(v))return u<v;
  const neg=u<0?u:v,pos=u>0?u:v,s=Math.max(-neg,pos);
  const side=s<=M+w?0:1, n=s-starts[side];
  const bit=pos>-neg?Y[side][n][-neg]:X[side][n][pos];
  return u<0?bit===1:bit===0;
 };
 let seen=new Set();
 for(let wing=0;wing<2;wing++)for(let i=0;i<k;i++){
  let C=[];for(let j=i;j<L;j+=k)C.push(M+w+1+j);
  if(C.length%2!==wing)C.push(t-w-k+1+i);
  let cycle;if(wing===0){const [p,q]=right[i];cycle=[-i-1,p,...C,q];}
  else {const [[p,b],[q,d]]=left[i];cycle=[-p,b,d,-q,...C.reverse().map(x=>-x)];}
  if(cycle.length%2!==1||!cycle.every((u,h)=>arcs(u,cycle[(h+1)%cycle.length])))throw Error("cycle");
  for(const u of cycle){if(seen.has(u))throw Error("overlap");seen.add(u);}
 }
 return {t,w,k,L, lowerLog:2*L*Math.log2(k)+2*k};
}
return [[1024,48,32],[4096,128,64],[16384,512,256],[65536,2048,1024],[65536,1536,1024],[65536,768,512]].map(x=>certify(...x));
~~~
