# Two CRT fences first separate at fourth order

Extend [Kaczynski's third-order tie](https://github.com/eliottcassidy2000/math/blob/593f925b1b45905a2c8e30a6a48e527cdf2a1f9b/research/gilbreath-wheel-third-order-tie-two-disjoint-prime-marks.md). Mark 0 and compare hole lists
```
A = {6,24,54,150,168}
B = {6,48,54,60,168}.
```
All single, pair and triple subset-survival **sums** match at every prime cutoff. The full five-hole joint survival also matches. The completely guarded fractions first differ at cutoff 19, and for every cutoff B0≥19 the fraction for A minus the fraction for B is exactly
```
(1/432) * product_{11≤p≤B0, p prime, p≠19} (1 − 4/(p−1)).
```
Thus the first nonzero coefficient of the difference in the exact Mertens variable is degree four. This is an unrestricted wheel construction, not an additional placement of the five named Gilbreath tapes and not a prime-occurrence result.

## Why the lower orders tie

For a chosen subset of holes J, mark-safe conditional survival at p is (p−ν_p)/(p−1), where ν_p counts distinct residues of {0}∪J. At 2 and 3, every offset vanishes. The only other primes that ever make two offsets collide in either board are 5,7,19: check the prime factors of the offsets and all same-board differences. For each subset size 1,2,3,5, the two boards have **identical multisets** of (ν_5,ν_7,ν_19). This finite check is in the replay below, and implies equality of those sums at every cutoff, even before 19.

For size four, abbreviate the safe survival factors by x_j=(5−j)/4, y_j=(7−j)/6 and z_j=(19−j)/18; set a factor to one if its prime isn't yet in the wheel. The two size-four decks differ in where the repeated collision at 19 is placed. After subtracting their common terms the difference factors as
```
(z_4−z_5)(x_3−x_4)(y_3−y_4).
```
For instance the 19-colliding entries in A have (ν_5,ν_7)=(3,3),(4,4),(4,4); in B they have (3,4),(4,3),(4,4). The aggregate deck ignoring 19 is the same. This factor vanishes below cutoff 19 and equals 1/432 above, before including the other primes. The sign in the completely-guarded inclusion–exclusion sum is positive for size four.

```js
const A=[6,24,54,150,168], B=[6,48,54,60,168];
const P=Array.from({length:167},(_,i)=>i+2).filter(p=>{
 for(let d=2;d*d<=p;d++)if(p%d===0)return false;
 return true;
});
function deck(H,k){
 const out=[];
 for(let m=0;m<32;m++){
  const J=H.filter((_,i)=>(m>>i)&1);
  if(J.length!==k)continue;
  for(const p of P)if(![2,3,5,7,19].includes(p)
    && new Set([0,...J.map(j=>j%p)]).size!==k+1)
     throw Error("unlisted collision");
  out.push([5,7,19].map(p=>new Set([0,...J.map(j=>j%p)]).size).join(""));
 }
 return out.sort().join(",");
}
for(const k of [1,2,3,5])if(deck(A,k)!==deck(B,k))throw Error("lower/full deck");
if(deck(A,4)!=="334,345,435,444,444"||
   deck(B,4)!=="335,344,434,444,445")throw Error("quartet deck");
```
