# Petersen still needs seven cuts with feedback

In the [shared-edge cut model](https://github.com/eliottcassidy2000/math/blob/ca9cfcb702ba24ac6b946fed9a830feec6f42d28/research/moore-shared-edge-free-cut-decoder-hamming-seven.md), distinguish zero marked edges from two distinct marked edges, with at most one bad cut-parity report. A physical cut may be read at most once along any branch. There are no compulsory star reads. **Petersen needs seven even with feedback.** The pentagon, in contrast, drops from six fixed reads to five adaptive reads.

## The adaptive obstruction at 2^k−1 edges

Let X be a nonbipartite graph on 2^k−1 edges, k≥2. In the distinct-cut model no depth-(k+2) strategy works. If a graph does not have that many distinct cuts, the strategy can be padded by legal cuts up to that number if stock allows; in the low-stock case the same contradiction is seen on its shorter all-zero branch by padding with zero coordinates for the distance bound. For Petersen the full stock is larger than the claimed depth.

Follow the all-zero transcript through the first k+1 queries. The no-mark hypothesis has spent no error. A final single query cannot separate it from any still-possible alternative, because under no marks either last bit is allowed. Thus the k+1 fixed cuts on that prefix must give the 2^k−1 edges signatures of pairwise distance at least two.

Such a near-full independent set in the (k+1)-cube must lie in one parity shore. To prove it, assume it uses both shores. Choose its smaller shore A, so 1≤|A|≤2^(k−1)−1. Drop the final coordinate; both parity shores identify separately with the k-cube. Neighbors of A on the opposite shore correspond exactly to the closed neighborhood of the projected A. The external boundary has at least two vertices: the complement has at least two, and removing one boundary vertex cannot disconnect a cube with a spanning Hamilton cycle. If |N(A)|≥|A|+2 then the independent set has size at most 2^k−2, a contradiction.

Every edge signature on the prefix thus has the same parity. Since the graph is nonbipartite, that parity must be even: the XOR of the k+1 cut indicator vectors cannot equal the all-edges vector, whose sum around an odd cycle is odd. In particular the last cut of the prefix is exactly the XOR of the first k cuts. The first k signatures are distinct and fill the k-cube except for one word.

Now use the transcript with k initial zeros and a **one** on cut k+1. No marks is possible with its one bad report spent. So is any two-edge alternative whose k-bit edge signatures differ in exactly one position: its one lie was in the first k answers, and the parity cut is truthfully one. The final cut must distinguish no marks from *every* such pair, so its values on the single-edge signatures must alternate along every k-cube edge in the cube with one word deleted. That graph is connected (delete the word from a Hamilton cycle). There are only two alternating bits, parity and its complement. Parity is the physical cut already used at step k+1. Its complement is not a cut on a nonbipartite graph. No legal final cut exists.

For Petersen k=4; the earlier seven fixed Hamming cuts meet the lower bound. This argument differs from the [hidden vertex split read on literal edges](https://github.com/eliottcassidy2000/math/blob/7268109a75177521c0280058a79041978a2d2300/research/moore-one-lie-physical-edge-switch-cut-budgets.md) or the [located-erasure shared-edge model](https://github.com/eliottcassidy2000/math/blob/47a0c89bcd37b4fbc80a7462d509cece4af995b4/research/shared-edge-erasure-round-gap-cycles-and-petersen.md). In the present model allowing a new copy of the parity cut would remove the specific final-step obstruction. It is not justified by a computed XOR of two physical product reads.

## Smaller links and replay

Adaptive minima are C₃ impossible, C₄ four, C₅ five, C₆ six, and K₄ six. The replay searches every possible unread cut. Its state is the set Z of worlds with zero errors used, the set O with the one error used, and the remaining physical cuts R. A transcript is terminal exactly when either the zero-mark world is gone or all two-mark worlds are gone. Two alternatives giving the same vertex-boundary mask merge because every cut reads the parity of that mask. In a cycle C₄ opposite edge pairs can thus have the same mask, without losing the zero-versus-two answer.

```js

function adapt(n,E){
 const D=[0];for(let i=0;i<E.length;i++)for(let j=0;j<i;j++){
   D.push((1<<E[i][0])^(1<<E[i][1])^(1<<E[j][0])^(1<<E[j][1]));}
 const W=[...new Set(D)],full=(1n<<BigInt(W.length))-1n,C=(1n<<BigInt((1<<(n-1))-1))-1n;
 const Q=Array.from({length:(1<<(n-1))-1},(_,i)=>i+1);
 function parity(x){let s=0;for(;x;x&=x-1)s^=1;return s;}
 const M=Q.map(q=>W.reduce((a,w,i)=>a|(BigInt(parity(w&q))<<BigInt(i)),0n)),cache=new Map();
 let nodes=0;
 function go(Z,O,R,d){
   const A=Z|O;
   if(!(A&1n)||A===1n||A===0n)return [];
   if(!d)return null;
   const k=Z+'/'+O+'/'+R+'/'+d;if(cache.has(k))return cache.get(k);
   nodes++;
   for(let i=0;i<M.length;i++){
     const bit=1n<<BigInt(i);if(!(R&bit))continue;
     const m=M[i],S=R^bit;
     const zero=go(Z&~m,(O&~m)|(Z&m),S,d-1);
     if(zero===null)continue;
     const one=go(Z&m,(O&m)|(Z&~m),S,d-1);
     if(one!==null){const out=[Q[i],zero,one];cache.set(k,out);return out;}
   }
   cache.set(k,null);return null;
 }
 let out=null,d=0;
 for(;d<=7;d++){out=go(full,0n,C,d);if(out!==null)break;}
 return {d,out,nodes,W};
}
const cyc=n=>Array.from({length:n},(_,i)=>[i,(i+1)%n]);const K4=Array.from({length:4},(_,i)=>Array.from({length:i},(_,j)=>[i,j])).flat();

const x=[3,4,5,6].map(n=>adapt(n,cyc(n))).concat(adapt(4,K4));
if(x.map(v=>v.out===null?"impossible":v.d).join()!=="impossible,4,5,6,6")throw Error("budgets");
```

The [flag atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/cf58f716eded85fb3047b8cff60207e8f1581cb8/concepts/guarded-computation/located-erasure-and-adaptive-batch-opening.md) motivates keeping a physical read unavailable even when an abstract parity would be useful later. The [equal-distance flag families](https://github.com/eliottcassidy2000/abstract-structures/blob/13374897c81270dbfdda60a9dcf790ea5ad114f9/abstract-concepts/four-world-equal-hamming-geometry-unbounded-read-gap.md) show why the remaining menu is part of an adaptive lower bound. This graph result does not change the literal Collatz aperture.
