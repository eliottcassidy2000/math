# Prime-wheel scores can differ at exactly one arbitrary order

For every m≥2 and every prescribed finite wheel horizon B containing m distinct primes p₁,…,pₘ at least 2m+1, there are two integer boards with one mark 0 and 2m distinct positive named holes on each board. Let S_j be the sum, over j-hole subsets, of their joint survival probabilities under uniform CRT phases conditioned on the mark avoiding all guards in the chosen prime prefix.

- Before the last chosen prime enters, the two boards have identical S_j at **every** j.
- From that prime through B they still agree at **every** j≠m, while
```
S_m(untwisted) − S_m(twisted) = 2 / ∏_(i=1)^m (p_i−1).
```

Their fully guarded fractions differ by (−1)^m times that quantity, by inclusion–exclusion. For m=4 with primes 11,13,17,19 the difference is exactly **1/17,280**, and the first three scores and all scores above order four still tie. The board offsets depend on the prescribed horizon. This is not a claim that the same small offsets preserve ties at every larger ordinary prime cutoff or that any such translated board occurs on actual primes.

## Construction

Label holes (i,s), i cyclic modulo m, with two sheets s∈{0,1}. At prime p_i, impose two residue collisions, given by the two colored edges between fibers i and i+1. Each edge is one nonzero residue class of size two, the two edges have distinct residues, and all other hole residues are distinct from each other and these classes and the mark. In the untwisted board edges preserve the sheet everywhere. In the twisted board only the last interface swaps the sheets. At all other primes ≤B put every hole in the same residue class as the mark. CRT realizes these arrays by distinct positive integer offsets (take representatives and add different multiples of the wheel modulus). At each selected prime there are exactly two paired classes and 2m−4 singletons, so the prescribed primes give enough space.

For a j-hole subset U let e_i(U) be the number of full p_i-colored edges it contains. The factor at that prime for keeping U safe is
```
1 − [j−e_i(U)]/(p_i−1).
```
It costs one forbidden residue for each distinct nonzero hole class. Nonselected primes contribute factor one because holes share the already-safe mark class there.

## Why there is just one differing order

Expand the product over colors, choosing either the constant term at a color or the term proportional to its edge count. Terms involving a proper subset of colors agree after summing over fixed-size U: remove a missing interface and relabel the two sheets on the resulting path to carry the selected-colored graph from one board to the other.

For the all-colors term, choose one edge per color. Let d count interfaces where successive chosen edges have different endpoints in their common fiber. The union of their endpoints then has m+d vertices. In the untwisted case only even d is possible; in the twisted case only odd d is possible. In either case fixing the set of mismatch fibers and an initial sheet fixes everything, giving 2·binom(m,d) choices for the indicated parity. For a specific endpoint union of size m+d, the subsets U containing it have generating polynomial z^(m+d)(1+z)^(m−d). Hence the difference of the two all-colors sums is
```
(2 / ∏(p_i−1)) z^m Σ_d (−1)^d binom(m,d) z^d (1+z)^(m−d)
 = (2 / ∏(p_i−1)) z^m.
```
This proves equality even *above* the first differing order, not only below it.

The same proof works with s sheets and a terminal permutation π, choosing primes large enough for the s paired classes and all other singletons. For the all-colors term, the per-fiber weight is 1+z when adjacent endpoints match, otherwise z, after factoring out z^m. The transfer is I+zJ, where J is the all-ones matrix on sheets. The trace with terminal permutation differs from the untwisted trace by fix(π)−s, since J commutes with permutations and JP=J. Therefore comparing identity to π changes just S_m by (s−fix(π))/∏(p_i−1). This counts the fixed sheets of the seam, rather than detecting a vague statistical difference.

## Archive bridges

- [The four-hole order-three tie](https://github.com/eliottcassidy2000/math/blob/593f925b1b45905a2c8e30a6a48e527cdf2a1f9b/research/gilbreath-wheel-third-order-tie-two-disjoint-prime-marks.md) organizes the surviving term by coincident names. Here a cyclic seam controls arbitrary orders rather than two interacting prime labels.
- [The shared-hole atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/b771bb6684165f8d4bdab765e9cffa85760df072/abstract-concepts/shared-hole-fences-local-star-vs-global-core.md) separates a local admissible residue from genuinely joint behavior. Every proper color subgraph is literally transportable in this construction.
- [The cycle and marked overlap atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) gives a cycle-lift analogy: an odd sheet swap changes the closing cycles even though any cut-open arrangement can be relabeled. The arithmetic statement here is the exact coefficient cancellation, not a transfer from a Moore graph.

## Exact replay

Enumerate all subsets for m=2 through 6, directly from constructed integer offsets. Use the unnormalized numerator for each conditional CRT probability to keep every operation exact.

```js

const primes=n=>Array.from({length:n-1},(_,i)=>i+2).filter(p=>{for(let i=2;i*i<=p;i++)if(p%i===0)return false;return true;});
function boards(m,B){
 const P=primes(B), C=P.filter(p=>p>=2*m+1).slice(0,m);
 if(C.length!==m)throw Error("not enough colors");
 const mod=(x,p)=>Number(x%BigInt(p));
 function one(twist){
  const data=P.map(p=>{
   const k=C.indexOf(p), out=Array(2*m).fill(0);if(k<0)return out;
   for(let a=0;a<2;a++) {
    out[2*k+a]=a+1;out[2*((k+1)%m)+(a^(twist&&k===m-1))]=a+1;
   }
   let r=3;return out.map(v=>v||r++);
  });
  const out=[];for(let j=0;j<2*m;j++){
   let x=0n,M=1n;
   P.forEach((p,i)=>{while(mod(x,p)!==data[i][j])x+=M;M*=BigInt(p);});
   out.push(x+BigInt(j+1)*M);
  }return out;
 }
 return [P,C,one(0),one(1)];
}
function nums(H,P){
 const R=P.map(p=>H.map(h=>Number(h%BigInt(p)))), out=Array(H.length+1).fill(0n);
 for(let s=0;s<(1<<H.length);s++){
  const a=H.map((_,i)=>i).filter(i=>s>>i&1);
  let z=1n;for(let i=0;i<P.length;i++)z*=BigInt(P[i]-new Set([0,...a.map(j=>R[i][j])]).size);
  out[a.length]+=z;
 }
 return out;
}
for(const m of [2,3,4,5,6]){
 const [P,C,A,B]=boards(m,59);
 for(const cutoff of [C[0]-1,C.at(-1)-1,C.at(-1),59]){
  const Q=P.filter(p=>p<=cutoff), a=nums(A,Q),b=nums(B,Q);
  const scale=Q.filter(p=>!C.includes(p)).reduce((z,p)=>z*BigInt(p-1),1n);
  if(a.some((x,j)=>x-b[j]!==((j===m&&cutoff>=C.at(-1))?2n*scale:0n)))throw Error([m,cutoff]);
 }
}

```
