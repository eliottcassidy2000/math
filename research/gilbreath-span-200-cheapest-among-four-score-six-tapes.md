# Span 200 wins the modulus comparison through span 460

[Shannon's bounded-span census](https://github.com/eliottcassidy2000/math/blob/7fa172d8327c9bf0a810c100544b773333ba45a5/research/shannon-gilbreath-score-six-shortest-tapes-and-prime-adjacency.md) contains exactly four admissible score-six tapes, up to reflection, through span 460. The span-200 tape has the smallest possible composite-fence modulus **among those four tapes**, even allowing arbitrarily large fence primes. The longer three cannot come close to the [explicit span-200 progression](https://github.com/eliottcassidy2000/math/blob/caeec81b03fe5eae27fd1fb43f1e2a06c49c20e6/research/euler-gilbreath-span-200-smaller-composite-fence.md):
```
span     lower bound on 1000 log₂(any fence modulus)
200                     76624
390                    134124
392                    134124
440                    147633

span-200 explicit fence: 1000 log₂(modulus) < 88851.
```
In particular the two closest competitors need a modulus more than 4×10^13 times as large as that existing fence. This settles the rank among the four, not the exact minimum modulus for span 200.

## A relaxation that tolerates residues changing jointly

Let U be the unprotected offsets of a tape, including odd offsets until the prime 2 is actually assigned. For each prime p one may omit the prime or choose a residue class of offsets disjoint from the protected ones. Branch over **all** choices at primes at most 13, including omissions. At a leaf, calculate for every larger prime p its maximal possible number c_p of newly covered positions in the remaining U. Forget which positions these are and allow each later prime once, contributing capacity c_p and costing floor(1000 log₂ p).

A one-dimensional 0/1 knapsack computes the least cost to purchase capacity ≥|U|. It is a lower bound because overlaps can only reduce actual coverage, and the sum of the rounded-down costs is no greater than the actual logarithmic product cost. Minimize this relaxed figure over the exact small-prime branch states. For primes greater than the span, every row covers at most one position and each unprotected offset is eligible. One may replace all primes beyond the span by the first that many primes beyond the span, preserving feasibility and not increasing the modulus; no more than the initial |U| such primes are needed. This gives a finite bank without a large-prime cutoff assumption. Prime powers cannot help a residue fence. Reflection maps residue choices bijectively and keeps their product.

## Integer replay

The logarithm floors are exact bit lengths of p^1000, so no floating-point solver or logarithmic rounding affects the certificate.
```js
function fenceLower(g,D=13){
 let V=[0];for(let x of g)V.push(V.at(-1)+2*x);
 let span=V.at(-1),U=Array.from({length:span+1},(_,i)=>i).filter(t=>!V.includes(t)),P=[],extra=0;
 for(let p=2;extra<U.length;p++)if(!P.some(q=>p%q===0)){P.push(p);if(p>span)extra++;}
 const lg=p=>(p**1000n).toString(2).length-1;
 const A=P.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>!V.some(t=>t%p===r)));
 const c=P.map(p=>lg(BigInt(p)));let O={min:Infinity,nodes:0,w:null};const k=P.findIndex(p=>p>D);
 function scan(i,U,s,W){
  if(i<k){scan(i+1,U,s,[...W,-1]);let seen=new Set();for(let a of A[i]){let Z=U.filter(t=>t%P[i]!==a),key=Z.join();if(Z.length===U.length||seen.has(key))continue;seen.add(key);scan(i+1,Z,s+c[i],[...W,a]);}return;}
  O.nodes++;let F=new Int32Array(U.length+1).fill(1e8);F[0]=0;
  for(let j=k;j<P.length;j++){let p=P[j],n=1;if(p<=span){let freq=Array(p).fill(0);for(let t of U)freq[t%p]++;n=Math.max(0,...A[j].map(r=>freq[r]));}if(!n)continue;
     for(let a=U.length-1;a>=0;a--)if(F[a]<1e8){let b=Math.min(a+n,U.length);F[b]=Math.min(F[b],F[a]+c[j]);}}
  let f=s+F[U.length];if(f<O.min){O.min=f;O.w=W;}
 }
 scan(0,U,0,[]);return [span,D,O.min,O.nodes,O.w];
}
const tapes=[
 [7,9,12,14,15,15,1,15,3,9],
 [19,21,24,26,27,27,1,26,3,21],
 [19,21,24,26,27,27,1,27,3,21],
 [22,24,27,29,30,30,1,30,3,24]
];
const expected=[76624,134124,134124,147633];
for(let i=0;i<4;i++){
  const row=fenceLower(tapes[i],13);
  if(row[2]!==expected[i])throw Error(row);
  console.log(row.slice(0,4));
}
if((557940830126698960967415390n**1000n).toString(2).length-1!==88850)
  throw Error("fence comparison");
```
The small-prime branching has 576,640,960,400 leaves respectively. Larger primes are never assigned one at a time in this replay; their capacities are relaxed together.

Archive transfers: [the span-200 sharp largest-prime certificate](https://github.com/eliottcassidy2000/math/blob/b7bf75e97a5e26da20b6954194070aa294624f87/research/gilbreath-span-200-sharp-largest-fence-prime.md) uses exact position-aware branches, while the relaxation here asks only for a certified lower bound; [the weighted ledger](https://github.com/eliottcassidy2000/math/blob/cd5602574d3d841a702adc3b8e12dc5d86f6d717/research/gilbreath-adversarial-loss-selector-cuts-depth-fourteen.md) separates a heuristic choice from integer certification; the [marked atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) motivates retaining the small-prime choices that consume most of the offsets. This concerns fence cost, not the probability of an actual consecutive-prime realization.
