# The shared length-24 wheel has an exact law for how many words survive

The [phase-count law](https://github.com/eliottcassidy2000/math/blob/1a306e444de0c8f83bcb787d0a0ab855583fcf6c/research/gilbreath-length24-wheel-compression-exact-phase-law.md) gives the total savings; the same marked intersections determine the whole multiplicity profile. Choose a group/phase class uniformly among those with at least one surviving word, and let J be the number of surviving words in that group. As the wheel limit Y tends to infinity:

* The probabilities J=2 and J=3 are each of order 1/log Y. Their ratio tends to approximately **49.48134:1**.
* Conditional on a phase sharing at least two words, **1.98093%** have exactly three in the limit; the rest have two, up to a vanishing error.
* The probability J≥4 is O((log Y)^−2). In particular a pair-only model misses part of the leading term even though every union in that leading term has just one extra site.

These are counts of wheel phase classes, not of prime starts.

## Mark multiplicity before taking the limit

Use the [same 40-row catalog](https://github.com/eliottcassidy2000/math/blob/be3ad34b4f667692977cb66ee007a0e0e83aec4f/research/euler-gilbreath-cap-nine-length24-mask-sieve-through-ten-quadrillion.md) and overlap components. For each nonempty subset I of the named masks in one group let A_I be their union and W_I(Y)=∏_(13≤p≤Y)(p−|A_I mod p|). For j≥1 the number N_j(Y) of phases with exactly j surviving masks across all groups is

    N_j(Y) = Σ_(I: |I|≥j) (−1)^(|I|−j) binom(|I|,j) W_I(Y).

Indeed W_I counts phases supporting I; at a phase with t surviving names, its total contribution is binom(t,j)(1−1)^(t−j). This inversion retains inclusion by named word, not just the size of the union.

At primes above 384 a set of cardinality b has b distinct residues. Thus, writing B(Y) for the total word-tagged count in the earlier note, each fixed cardinality b contributes to N_j(Y)/B(Y) on the scale (log Y)^(28−b). The leading shared scale b=29 has only the following nonzero coefficients after dividing by A_28 (the word-tagged count through 384):

    j=2: 0.397670119…,
    j=3: 0.008036769…,
    j≥4: 0.

These are exact rational small-prime counts, not fitted from a large-wheel sample. The common Euler product for size 29 cancels in their ratio, and the earlier U(Y)/B(Y)→1 transfers the ratios to the uniform surviving-phase law. For the compression excess B−U, size 29 therefore contributes N₂+2N₃ at leading order, not simply N₂.

## Integer replay of the leading coefficients

Use the masks, groups, and prime enumeration in the linked phase-count note; the following replacement for its final loop computes the vector. Here each entry in St is [number of names, union of shifted selected offsets].

```js
const p=primes(384), C=Array(10).fill(0n);
let A28=0n;
function binom(n,k){let z=1n;for(let l=1;l<=k;l++)z=z*BigInt(n-l+1)/BigInt(l);return z;}
for(const lists of St)for(const [r,A] of lists){
  if(A.length>29)continue;
  let w=p.reduce((v,l)=>v*BigInt(l-new Set(A.map(x=>x%l)).size),1n);
  if(A.length===28){if(r!==1)throw Error("duplicate mask");A28+=w;continue;}
  for(let j=1;j<=r;j++)C[j]+=((r-j)%2?-1n:1n)*binom(r,j)*w;
}
if(C[2]<=0n||C[3]<=0n||C.slice(4).some(Boolean))throw Error("leading layer");
if(C[1]!==-2n*C[2]-3n*C[3])throw Error("mass conservation");
console.log(C.map(x=>Number(1000000000n*x/A28)/1e9));
console.log(Number(100000000n*C[2]/C[3])/1e8);
console.log(Number(100000000n*C[3]/(C[2]+C[3]))/1e8);
```

The last conservation check holds because the number of word-tagged observations has no correction of union size 29. The result isolates genuine three-word sharing in the finite carry register, not in the values of consecutive prime gaps.
