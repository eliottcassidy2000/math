# One uncloned count resolves the palindromic leading fibers

Euler's [exponential leading ties](./chord-disk-leading-collar-exponential-fibers.md) use v=A^h W B^h with W=s rev(s), s balanced of length h. The leading collar register is constant, but the internal intercept separates every pair except the transpose. In fact the strict ordering below holds for palindromic W of every length 2h, with no balance hypothesis on s.

Encode A=1, B=0, and let x be the usual big-endian integer of s, M=2^h−1. For a word w, H(w)=1+P_w(0)+P_w(2) is the original single-hub count. Then
```
H(s rev(s)) = 1 + x(M−x) + E(s),
E(s) = sum_(i<j, s_i≠s_j) [2^(j−i−1)+1_(j=i+1)].
```
The cross term follows by factoring the geometric contributions between halves: the reverse half's B mask is M−x when read from its left with ascending powers. There is no adjacent AB across that seam because its two letters agree. Inside the two halves, each unequal pair appears as AB exactly once at its original gap. Complement s leaves the formula invariant, corresponding to transpose of W.

## Exactly what the carry cancels

Restrict to the representatives whose first bit is 1. Increment x by one short of the all-ones endpoint, writing s=L 0 1^r and s'=L 1 0^r. This prefix L is nonempty and begins in 1, so B=2·value(L)−(2^|L|−1)≥1. The cross term changes by −2^(r+1)B. In E, pairs inside L or inside the trailing (r+1)-block do not change. The change in geometric weights between L and the block is (2^(r+1)−3)B: the pivot has weight 1 at the separation scale of a fixed prefix site, while the flipped trailing positions have weights 2,4,...,2^r with opposite signs. The adjacent-pair term across the cut changes by 1−2L_last. Hence
```
H(s' rev(s')) − H(s rev(s)) = −3B + 1 − 2L_last ≤ −2.
```
The growing power of the carry cancels exactly; the strict drop allows binary search for the half-word from one count and h. No balanced-word consecutive-rank assumption is needed.

For v=A^h W B^h the within-W contribution differs from H(W) only by a constant. Indeed the geometric interactions with the outer blocks use X(W)+Y(W), constant for palindromes: the reversed A mask equals the forward A mask. Exactly one of the two seams contributes an adjacent AB, since W begins and ends in the same letter. Thus H(v) is strictly ordered by the same x after choosing its first bit to be 1; so is every original Hamilton count after adding the alternating collars from the [finite lower-spectrum theorem](./chord-disk-hamilton-microscopic-lower-spectrum.md), since their leading terms are equal. For even h≥2 all binom(h,h/2)/2 transpose classes in Euler's family become distinct at the intercept. The transpose remains an actual twofold address ambiguity, not a collapsed orbit identity.

- [Binary-comb closure](../session212/cycle-bridge/PROOF.md) reads a binary word by a forced cycle seam. The palindrome keeps the path seam open but uses a carry cancellation to make its scalar invertible up to complement.
- [First-layer clone decoder](./cauchy-chord-first-layer-hamilton-spectrum-rigidity.md) avoids coefficient carries by enlarging the base. Here ordinary base 2 suffices precisely because the carry terms cancel.
- [Three shared Gaussian factors](./gauss-circle-shared-radius-three-factor-dyadic-collision.md) preserve a coarse dyadic report while varying named tournament comparisons. The two exact marks here are the palindrome’s first bit (selecting a representative) and the unscaled intercept, not a new equivalence for Gaussian radii.

```js
function H(s){let a=0n,r=1n,p="0";for(const c of s){if(c==="0")r+=a+BigInt(p==="1");a=2n*a+BigInt(c==="1");p=c}return r;}
const W=s=>s+[...s].reverse().join("");
for(let h=2;h<=17;h++)for(let x=2**(h-1);x<2**h-1;x++){
 const s=x.toString(2),t=(x+1).toString(2),r=s.match(/1*$/)[0].length,L=s.slice(0,-r-1);
 const B=2n*BigInt("0b"+L)-((1n<<BigInt(L.length))-1n),d=-3n*B+1n-2n*BigInt(L.at(-1));
 if(H(W(t))-H(W(s))!==d || d>=0n)throw [h,x];
}
```
The replay checks every adjacent carry in the upper half through h=17. The proof is unrestricted in h, but this restricted family is not a general Chan–Pak coverage result.
