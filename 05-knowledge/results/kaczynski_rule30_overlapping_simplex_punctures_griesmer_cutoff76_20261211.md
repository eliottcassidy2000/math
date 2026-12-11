# Overlapping punctures lower the noisy-latch Griesmer cutoff from 132 to 76

2026-12-11. [Hadamard's fixed parity-sketch construction](hadamard_rule30_noisy_parity_exact_griesmer_tail_20261211.md) starts from q complete copies of the 255 nonzero masks in F₂⁸ and deletes subspaces for the binary digits of the target deficit. Putting disjoint subspaces in each physical copy is sufficient, but it is stronger than necessary: identical copies are indistinguishable, so it suffices that **every nonzero mask is deleted at most q times in total**. Allowing overlapping deletions gives the exact Griesmer optimum for every error budget **e≥76**. This is for fixed linear sketches in the eight-cell immediate-or-never menu.

Put d=2e+1, q=ceil(d/128), delta=128q−d, and let D contain dimension j exactly when 2^(j−1) occurs in delta. Then there is a nonzero-mask deletion packing with multiplicity at most q exactly in the following cases:

* q≥3: always.
* q=2: D does not contain {7,6,5} or {7,6,4}.
* q=1: the two largest dimensions in D sum to at most 8 (or there are fewer than two).

This is a complete classification of **this binary-digit puncturing method**, not an exclusion of other codes when it fails.

## Why the weaker packing works

Give mask v multiplicity q minus the number of selected subspaces containing v. This integer is nonnegative by the packing condition. A j-dimensional subspace removes 2^j−1 coordinates and at most 2^(j−1) positive answers on any nonzero row (either the linear functional vanishes on it or half of it is positive). Thus distance is at least d and length is

    255q − 2 delta + popcount(delta),

which equals the Griesmer sum, sharp by the standard residual bound. No decomposition of the deletions into disjoint per-copy bins is needed.

For q=1 any two subspaces with dimensions summing above eight have a nonzero intersection. For q=2 any triple whose dimensions sum above sixteen has a common nonzero vector, since the codimensions add at most. These explain every stated necessary condition. Conversely the maximal allowed dimension sets are the eight rows in the finite basis certificate below. Taking any subset of one valid row cannot increase multiplicity. For q=2, the forbidden deficits start at 64+32+8=104, so every delta≤103 works, including every odd distance from 153 through 255; all larger odd distances have q≥3. At d=151 the binary-digit method itself fails, since delta=105 contains dimensions 7,6,4.

## Reproducible basis certificate

Entries use the ordinary eight-bit coordinates of masks. Each displayed list is an independent basis, checked by the literal replay; it is not necessary to reproduce the search.

```js
const fixtures=[[3,[7,6,5,4,3,2,1],[[5,4,139,162,232,28,140],[152,200,10,190,247,18],[179,117,101,245,103],[127,73,108,172],[39,22,218],[79,1],[118]]],[2,[6,5,4,3,2,1],[[74,146,246,3,199,77],[82,244,139,170,168],[159,41,237,117],[147,194,113],[52,116],[171]]],[2,[7,5,4,3,2,1],[[133,223,100,236,190,36,175],[89,91,203,45,30],[103,223,185,137],[63,100,222],[208,95],[213]]],[2,[7,6,3,2,1],[[177,135,229,161,235,200,24],[158,156,28,148,227,23],[96,46,72],[225,100],[198]]],[1,[7,1],[[72,134,185,66,6,86,202],[62]]],[1,[6,2,1],[[150,180,15,167,190,233],[81,79],[178]]],[1,[5,3,2,1],[[50,104,155,56,85],[223,174,52],[65,210],[67]]],[1,[4,3,2,1],[[11,211,25,98],[251,212,248],[13,82],[110]]]];
for(const [q,dims,bases] of fixtures){
 const count=new Uint8Array(256);
 for(let i=0;i<dims.length;i++){
  const S=[0];
  for(const a of bases[i]){const n=S.length;for(let j=0;j<n;j++)S.push(S[j]^a);}
  if(S.length!==(1<<dims[i])||new Set(S).size!==S.length)throw Error("basis");
  for(const a of S.slice(1))if(++count[a]>q)throw Error("multiplicity");
 }
}
for(let delta=0;delta<128;delta++)for(let q=1;q<=3;q++){
 const D=Array.from({length:7},(_,i)=>i+1).filter(j=>delta>>(j-1)&1).reverse();
 const max=D.slice(0,q+1).reduce((a,b)=>a+b,0);
 const want=D.length<=q||max<=8*q;
 const fit=fixtures.some(([p,S])=>p<=q&&D.every(j=>S.includes(j)));
 if(fit!==want)throw Error("dimension census");
}
```
