# 071: Dyadic fixed-center budget for adjacent reflected tetrahedral pairs

Scope: [000071-pke-from-sublinear-gap-bdd](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000071-pke-from-sublinear-gap-bdd) is cryptographic; manifest only inspected. Independent Pollock local arithmetic extending [070](https://github.com/eliottcassidy2000/math/commit/684f4e4208fcad5d1ef870b3a44ac846b4f311f9).

Let F_m(a,b)=m(m+1)(2m+1)/3+m a²+(m+1)b² with unrestricted Z₂ offsets, and fixed positive integer centers m. The minimum size of a center palette whose Z₂ value sets cover all Z₂ is between FOUR and FIVE. Explicit five centers {2,5,6,18,19} suffice at EVERY dyadic precision. No three centers can cover even modulo128 (all possible 128 center residues checked). This gives a small named palette for the 2-adic side; not a fixed positive-height Pollock representation.

## Infinite precision upper certificate
For a coefficient c in {m,m+1}, v2(c)=t, fix the other variable b. Let the variable for c range over 2^v times the odd integers. Its term c a² then fills the entire residue class c·2^{2v} modulo2^{t+2v+3}: odd squares are precisely 1+8Z₂. Therefore if t+2v+3≤5, every residue class mod32 contained in
F0(m)+c·2^{2v}+(2m+1−c)b² mod 2^{t+2v+3}
is fully represented in Z₂, not just at shallow precision. For the five centers the following are the union of these CERTIFIED full cylinders (listed as mod32 residues):
- m=19: 0,3,7,8,11,12,15,16,19,23,24,27,31
- m=5: 1,2,3,4,8,9,11,17,19,20,24,25,26,27
- m=18: 5,6,7,8,12,13,14,15,21,23,24,28,29,31
- m=6: 3,5,8,10,11,12,13,18,19,21,24,27,28,29
- m=2: 5,7,8,12,13,15,21,22,23,24,28,29,30,31
Their union is all 0,...,31. Thus every 2-adic target is covered by one of these fixed centers. This proof needs no unproven stabilization of finite-depth searches.

## Lower certificate
F0(m) is a polynomial in Z₂[m], so mod128 center depends only on m mod128. Enumerate exact square residues a²,b² mod128 and construct each of 128 support masks, including center0 or1 residues even though positive centers can be congruent to them. No union of three masks covers all128 residues. Reproduce:
```js
const q=128, S=[...new Set(Array.from({length:q},(_,i)=>i*i%q))], B=[];
for(let m=0;m<q;m++){
 let F=m*(m+1)*(2*m+1)/3,A=0n;
 for(let a of S) for(let b of S)
   A |= 1n<<BigInt((F+m*a+(m+1)*b)%q);
 B.push(A);
}
const full=(1n<<128n)-1n;
let hits=0;
for(let i=0;i<q;i++)for(let j=i+1;j<q;j++)for(let k=j+1;k<q;k++)
 if((B[i]|B[j]|B[k])===full)hits++;
console.log(hits); // 0
```
Any repeated-center palette of size≤3 is contained in a distinct triple, so the check covers it too. Four centers do cover some finite depths (e.g. mod512 centers 492,2,9,18); this is not a certificate that those fixed integers cover Z₂. The exact infinite-depth minimum4 versus5 remains open.

## Dictionary
This is the named center-pallete counterpart to Fermat's prime-colored veto hypergraph and Parmenides' fixed-center modulus obstruction: even after one-site gliding repairs every modulus when the center may vary, fixed centers cost at least four choices at the dyadic place. Three roots: the 8/32/128 carry stencils, same-center square-sum rail, and finite marked residue observer. The distinction between certified full cylinders and finite-prefix coverage echoes the actual Gilbreath wall vs finite checks. Positivity can still be obtained by increasing m in a residue class when centers are allowed to vary, but not for a fixed finite positive-height palette. No unrestricted Pollock or cryptographic theorem.
