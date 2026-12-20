# Exact seam readout horizon beyond dyadic replication

This extends [Hadamard's exact integer dyadic renormalization](https://github.com/eliottcassidy2000/math/blob/9bd2438155db846923371d7c606c0d4c0d25165f/research/hadamard-gilbreath-exact-integer-dyadic-block-renormalization.md). Let U_b repeat each input entry b times, and let D be adjacent absolute differences. For arbitrary integer b≥1 (including odd widths), there are **two different clocks**:

1. Even when the row is not a replicated coarse row, at every depth **t≤nextpow2(b)** one named cell per seam still recovers its original absolute magnitude, with a dependency cone touching no other seam. This horizon is sharp for that isolated-cone read at an interior seam.
2. At any positive time t, the largest width c for which D^t U_b(a) is universally block-constant on the aligned c-grid is exactly **2^min(v₂(b),v₂(t))**. Thus an odd factor of b can never be restored as universal aligned block constancy by waiting longer.

## Isolated read until the next dyadic time

After the first fold let s be a seam of height H; its neighboring seam distances are L and R. A depth-t cell at address s−k depends on that seam and no other if
```
max(0,t−R) ≤ k ≤ min(t−1,L−1).
```
It reads H exactly when k is a submask of t−1. This is a purely local test for nonuniform block widths too. At either end, use the available boundary distance in place of a missing neighboring seam. The proof is just the input window [s−k,s−k+t−1] in the first-difference row. On that one-sparse window the values stay in {0,H} and fold by Pascal XOR, so the recorded bit decides whether the output is H or zero.

For uniform width b and t≤P=nextpow2(b), choose k=0 at t=1 and otherwise the highest power of two ≤t−1. It is <b, and t−1−k<b as well, so the named read meets the inequalities. This is valid even for seams next to the tape ends. For t>P, any submask k<b omits the highest power q in t−1, since q≥P≥b. Then k≤t−1−q<t−b, which is too small. Therefore no single-seam cone carries this read later (for interior seams). This does not rule out a later joint decoder. Example: a width-3 tape still gives a direct exact seam read at depth 4, although its depth-3 output is not a width-3 coarse row.

## Sharp permanent spatial grid at a given time

Any universal candidate c divides b and t since all sufficiently long output lengths b·n−t must be multiples of c. Conversely a dyadic c dividing both gives the exact identity
```
D^t U_b(a) = U_c ( D^(t/c) U_(b/c)(a) )
```
by c-fold renormalization. To rule out additional factors, use a binary tape with just one coarse step and arbitrarily long padding on both sides. In its (t+1)-st difference row, the two earliest nonzero coefficients relative to the seam are separated by the lowest set bit of t: that is the first gap in Pascal row t's odd support. If row t were block-constant on the c-grid, its next fold could change only at boundaries, all congruent mod c. Hence c divides that power of two. Combining both requirements proves the sharp claim.

These are exact synthetic-tape identities and local observational costs. They do not assume that the bands of actual prime data allow repeated blocks.

```js
console.log((()=>{
const D=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
const U=(a,b)=>a.flatMap(x=>Array(b).fill(x));
const vals=b=>{let p=1;while(p<b)p*=2;return p};
let read=0,blocks=0,solo=0;for(let b=1;b<=70;b++){
let p=vals(b);for(let t=1;t<=2*p;t++){
let e=false;for(let k=Math.max(0,t-b);k<=Math.min(t-1,b-1);k++)if((k&(t-1))===k)e=true;if(e!==(t<=p))throw Error([b,t]);solo++;
}}
for(let b=1;b<=48;b++){
const a=[3,1,4,1,5,9,2,6,5,3],V=U(a,b);let R=V.slice(),p=vals(b);
for(let t=1;t<V.length;t++){R=D(R);const c=(b&-b)<(t&-t)?b&-b:t&-t;
 if(R.length%c||R.some((x,i)=>x!==R[i-i%c]))throw Error([b,t,c]);blocks++;
 if(t<=p){const q=t===1?0:2**Math.floor(Math.log2(t-1));
 for(let j=0;j<a.length-1;j++){if(R[b*(j+1)-1-q]!==Math.abs(a[j+1]-a[j]))throw Error([b,t,j]);read++;}}
}
}
return {solo,read,blocks};
})());
```
