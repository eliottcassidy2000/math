# One deficient Lucas digit gives an exact omission circle

The [dense-digit clique obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/1a153c0c83fd448fc436a587c5eb3bb0fd605889/research/gilbreath-odd-lucas-clique-cover-and-unbounded-rounding-loss.md) tests when two translated supports can never be disjoint. For exactly one deficient digit, we can instead compute the entire overlap graph and the exact price of near-saturated coverage, even with prescribed forbidden starts.

Let p be odd prime, N=p^m, h=(p−1)/2, and let depth d have digits d_i. Let S be its indexed Lucas support. Suppose d_j<h and d_i≥h for every i≠j. Set M=p^(j+1), R=Σ_{i=0}^j d_i p^i, and a=R+1. Then

**Two translated supports overlap iff the cyclic distance of their starts modulo M is less than a.** Therefore the minimum number of reads for at least |S|−1 reports at each site is N−floor(M/a).

The integer differences using digits below j fill the full centered interval of radius L=Σ_{i<j}d_i p^i. Inductively a dense digit gives translates of the preceding interval whose centers differ by p^i, and 2Σ_{k<i}d_k p^k+1≥p^i ensures no gap. At digit j, translate this interval by every allowed difference from −d_j p^j through d_j p^j at spacing p^j; no gap occurs even though that digit is deficient. The union is [−R,R]. Higher digits realize every possible high residue by balanced digits, independently of the choice of the low representative. Hence S−S is exactly the inverse image of that centered arc modulo M. The bound R≤h p^j−1 keeps the arc from wrapping over itself (apart from the natural change of representatives).

An omitted start subtracts one report at each site of its support. Thus omissions must have pairwise disjoint supports, or equivalently be a-separated on this projected circle. With k omissions their successive cyclic spacings total M and are at least a, so k≤floor(M/a). Place starts at residues 0,a,2a,...,(floor(M/a)−1)a to attain equality. Any lift of each chosen residue works.

**Already forbidden starts.** If two such starts have coincident projected residues or distance below a, target coverage is impossible. Otherwise write g_1,...,g_k for their successive projected gaps, taking g_1=M for a singleton. The largest total number of omissions extending them is Σ_i floor(g_i/a). Each gap is independent: it can fit at most floor(g_i/a) spacings of length at least a, and placing its new points at a,2a,... from its left end attains that bound. Subtract this total from N for the minimum queried bank. This counts the forbidden starts among the omissions.

**Neighboring widths.** In radix three on 81 sites, width 38 has d=37=(1101)_3, support size 8, M=9, and a=2. Protecting seven copies per site costs 77 reads, not the rounded counting bound 71. Width 39 has d=38=(1102)_3, support size 12, M=9, a=3: protecting eleven copies costs 78 reads rather than 75. In width 38 the forced omissions at residues 0 and 3 are permitted but allow only floor(3/2)+floor(6/2)=4 omissions; residues 0 and 1 prohibit sevenfold coverage altogether. For a strict reduction in achievable omissions while still feasible, use residues 0,3,6: the feasible three gaps of length 3 allow only three omissions instead of four.

Archive links: [cyclic interval counts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-interval-counts-and-cumulative-rounding.md) motivate replacing a fractional threshold by actual gap constraints; the [Erdős odd omitted-one matching](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos25-odd-omission-matching-stability.md) prices a different use of omissions, where the graph is a fractional guard rather than a physical spacing constraint; [layered common omissions](https://github.com/eliottcassidy2000/math/blob/71db55f6c09377417411ee54a02e54709a1c3dd5/research/gilbreath-complete-layered-shared-origin-near-linear-storage.md) distinguish projecting an index from merging all histories that have that index. Here the projection is exact for the overlap predicate, not a license to reread a physical start or omit two lifts of it. This is an indexed cyclic support model, not a statement about the actual prime wall.

## Replay
The following function directly checks all differences in 144 cases, and recursively computes the largest disjoint family in 34 of those. These are tests of the formula, not assumptions in the proof.

```js
const verified = (()=>{
let cases=0,small=0;
for(const p of [3,5,7]) for(let m=1;p**m<=125;m++){
 const N=p**m,h=(p-1)/2,I=Array.from({length:N},(_,i)=>i);
 const digits=x=>Array.from({length:m},(_,j)=>Math.floor(x/p**j)%p);
 for(const d of I){
  const D=digits(d),J=D.flatMap((v,j)=>v<h?[j]:[]);if(J.length!==1)continue;
  const j=J[0],M=p**(j+1),a=1+D.slice(0,j+1).reduce((z,b,i)=>z+b*p**i,0);
  const S=I.filter(i=>digits(i).every((v,k)=>v<=D[k]));
  const diff=new Set(S.flatMap(u=>S.map(v=>(u-v+N)%N)));
  for(const x of I)if(diff.has(x)!==(Math.min(x%M,M-x%M)<a))throw [p,m,d,x];
  cases++;
  if(N>27)continue;
  let best=0;
  function pick(P,k){if(P.length+k<=best)return;if(!P.length){best=k;return;}const [v,...W]=P;pick(W.filter(w=>!diff.has((w-v+N)%N)),k+1);pick(W,k);}
  pick(I,0);if(best!==Math.floor(M/a))throw [p,m,d,best];small++;
 }
}
return [cases,small];
})();
if (String(verified)!=='144,34') throw Error(verified);
```
