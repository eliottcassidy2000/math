# Optimal mixed reads after a binary Gilbreath cut

The [cap-ten sharp binary cutoff](https://github.com/eliottcassidy2000/math/commit/1522bd5151b2503e673068ded889bb233db75014) gives a sixteen-gap-parity read at cut 46. At cap twelve, the [fixed-bank proof](https://github.com/eliottcassidy2000/math/commit/29f06069acfecf077ec155525b03ad068be2644e) and the [adaptive sensitive star](https://github.com/eliottcassidy2000/abstract-structures/commit/04f511ff21ea5758ae648a9cbbfcd97759762a98) price the two kinds of observations separately. Here are the exact *mixed* budgets. The general theorem is a linear promise; the cap-twelve application below also works on the all-prime congruence domain.

## Linear read model and sharp Pareto curve

Assume a binary apex at cut r≥1 is certified, so its literal value is its parity. Let b_i be the mod-4 color of odd label i, 0≤i≤r+1. Normalized gap parity is b_i+b_(i+1)+1 over F₂. By Lucas the target sums precisely the gaps indexed by submasks of r. Constants cancel because that is an even number of gaps. The same target is the sum of the label bits at submasks of r+1, by one more forward difference. A label read costs A and a gap read costs B, both uniform within their types.

Write L=2^v₂(r+1) and R=2^popcount(r)/L. The exact cost on arbitrary binary label tapes is

    R · min(L B, 2 A).

The Pareto counts of gaps and labels are (jL,2(R−j)) for 0≤j≤R. This also holds against exact adaptive algorithms. For nonuniform prices the fixed-bank optimum is the minimum-weight parity join in the graph below, or a two-state scan of the path.

**Proof.** Make a graph of label vertices with an extra ground vertex. A gap read is a path edge; a label read is an edge to ground. After removing the known +1 offsets, each read is the binary incidence vector of its edge with ground suppressed. To obtain the target, the selected edges must have odd-degree set equal to the Lucas label terminals. Equivalently their vectors must span the target. Even for an adaptive exact algorithm the reads along any transcript must span it: otherwise two tapes consistent with the transcript give different target bits. This proves the same cost lower bound for adaptive reads.

The Lucas gap set is a union of R runs of length L: the trailing one-digits of r are optional in each submask and the next digit is forbidden. Starts of distinct runs differ by at least 2L. Thus the 2R label terminals at run boundaries have pairwise spacing at least L. Any parity join decomposes, after discarding irrelevant cycles, into R terminal-to-terminal paths. Each either stays on the line (at least L gap reads) or uses ground (at least two label reads). This proves the lower bound and the Pareto constraint. Conversely realize each run by all L of its gaps or by its two endpoint labels, independently. At arbitrary prices, one can directly choose gap incidence x_i sequentially; the needed label incidence at i is its target parity XOR x_(i−1) XOR x_i, with the boundary gaps zero. This gives the claimed two-state minimum.

A depth tradeoff follows without a new collapse proof. At cap ten, cut 46 can use 16 gaps or 32 labels. Cut 47 can use 32 gaps or just 4 labels, and cut 48 can use just 4 gaps or 8 labels. These are exact linear-register budgets, not all-domain arithmetic lower bounds at 47 or 48.

## Cap twelve, cut 68: mixed adaptive sharpness in the congruence model

Use the [published single-base sensitive star](https://github.com/eliottcassidy2000/abstract-structures/blob/04f511ff21ea5758ae648a9cbbfcd97759762a98/abstract-concepts/gilbreath-cap12-adaptive-sensitive-star.md). At each of the eight terminal labels 0,1,4,5,64,65,68,69 a separate single-label move gives a legal congruence tape with the opposite apex. Along the base transcript an exact algorithm must cover each of these eight alternatives. A label query can cover only its own moved label; a gap query can cover either endpoint, and the only gaps covering two terminal moves are the four disjoint corner gaps 0,4,64,68. No gap bridges two different terminal pairs. Thus each pair costs at least min(B,2A): use its central gap or cover its two alternatives separately, which costs at least 2 min(A,B). The upper bound uses the independent gap/endpoint choice in each pair. So the mixed optimum is exactly **4 min(B,2A)** even adaptively on the full residue-admissible cap-twelve input domain. A one-error guarantee with at most one read per site is impossible even if all label and gap positions are exposed: the base and its endpoint-label move have opposite answer and differ in only two observations (the endpoint label and its one adjacent gap). Their radius-one error balls overlap.

The arithmetic lower bound is for the congruence model, not an assertion of unconditional realizability of the star by actual primes. None of these read optimizations supplies a binary cutoff where no cutoff has been proved.

## Replay

The code compares the two-state scan with the uniform formula, and independently checks the known star's one-label and neighboring-gap sensitivities.

```js
const pc=x=>{let k=0;while(x){k++;x&=x-1}return k;};
function best(r,A,B){
 let q=[0,Infinity];
 for(let i=0;i<=r+1;i++){
  const T=+((i&(r+1))===i),w=[Infinity,Infinity];
  for(let z=0;z<=+(i<=r);z++)for(let x=0;x<2;x++)
   w[z]=Math.min(w[z],q[x]+B*z+A*(x^z^T));
  q=w;
 }return q[0];
}
for(let r=1;r<=512;r++){
 let L=(r+1)&-(r+1), R=2**pc(r)/L;
 for(const [A,B]of [[1,1],[2,1],[1,2],[12,1],[1,17],[3,2],[2,3]])
 if(best(r,A,B)!==R*Math.min(B*L,2*A))throw Error("mixed formula");
}
const tape="424362345166356364654213656313654321662345154635466546353343216626426";
const w=[-5];for(const h of tape)w.push(w.at(-1)+2*Number(h));
const sites=[0,1,4,5,64,65,68,69], d=[6,-2,6,-6,-2,+2,+2,-10];
const gaps=x=>x.slice(1).map((y,i)=>(y-x[i])/2-1);
const apex=x=>{let g=gaps(x);while(g.length>1)g=g.slice(1).map((y,i)=>Math.abs(y-g[i]));return g[0]};
const prime=n=>n>1&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,i)=>i+2).every(k=>n%k);
const ok=x=>gaps(x).every(g=>g>=0&&g<=5)&&Array.from({length:x.length},(_,i)=>i+1).filter(prime)
 .every(p=>new Set(x.map(y=>(y%p+p)%p)).size<p);
if(!ok(w)||apex(w)!==0)throw Error("star base");
for(const [i,j] of sites.entries()){
 const x=w.slice();x[j]+=d[i];if(!ok(x)||apex(x)!==1)throw Error("star neighbor");
 const S=gaps(w).flatMap((v,t)=>(v-gaps(x)[t])%2?[t]:[]);
 if(S.join()!==[j-1,j].filter(i=>i>=0&&i+1<w.length).join())throw Error("support");
}

```
