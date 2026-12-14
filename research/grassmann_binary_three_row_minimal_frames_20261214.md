# Exact marks for every binary 3-by-b return rectangle

The [two-dimensional-side result](https://github.com/eliottcassidy2000/math/blob/be431086463b48060478f2809154501b8551c0dc/research/weil_rectangular_grassmann_returns_gap_and_minimal_frames_20261214.md#the-whole-two-dimensional-side-family) does not extend by fractional counting alone. For an image space U of dimension three over F2, let M(b) be the least number of rank-one commuting returns that have the invariant subspaces of the full U-by-F2^b rectangle in *every* dimension. Then, for b≥1,

    M(b) = ceil(7b/4) + 1[b ≡ 1 mod 4 or b = 2].

The first values are 3, 5, 6, 7, 10, 11, 13, 14, 17, 18, 20, 21. This is a finite marked-return theorem, not an unframed Frobenius comparison or an absolute shtuka construction.

## The finite seam: Fano complement counts are not arbitrary integers

Use the established rectangular criterion: for every image hyperplane ker h (h nonzero in U*), covectors paired with image u satisfying h(u)=1 must span F2^b. Indeed this is equivalent to the active images spanning U on every nonzero vector in the input space. Let m_u be the number of marked images of type u and M their sum. Set c_h=Σ_{u:h(u)=1} m_u. Each c_h≥b, and Σ_h c_h=4M, so M≥ceil(7b/4).

Two nonzero distinct images are jointly active in exactly two complements, and a single image is active in four. Thus

    Σ_{h:h(u)=1} c_h = 2M + 2m_u.

If b≡1 mod 4 and M=ceil(7b/4), writing c_h=b+e_h gives Σ e_h=1. Some u lies in the unique complement with e_h=1, violating evenness of the displayed equation. The extra mark is forced. At b=2 the exact two-dimensional-side formula instead gives M=3+ceil(3/2)=5.

## Two finite rank banks and a shortening operation

Encode a binary vector by its three- or b-bit integer. Below each column is one pair of an image and a covector. In the six-dimensional bank the doubled image types are 1,3,5,7, the complement of h=1 in the bitwise dot-product convention.

    b=4
    images:      1  2  3  4  5  6  7
    covectors:  11  5  4 10 12 13  2

    b=6
    images:      1  2  3  4  5  6  7  1  3  5  7
    covectors:  41  6 54 30 39 34 53  9 37 62 40

The seven complement counts in mask order h=1,…,7 are (4,4,4,4,4,4,4) and (8,6,6,6,6,6,6). Their ranks are exactly four and six respectively, as can be checked by XOR elimination:

```js
const dot = (u,h) => {let x=u&h; return (x^(x>>1)^(x>>2))&1};
function rank(xs) {
  const pivot=[]; let n=0;
  for(let x of xs) while(x) {
    const j=31-Math.clz32(x);
    if(pivot[j]) x^=pivot[j]; else {pivot[j]=x; n++; break}
  }
  return n;
}
for(const [b,U,F] of [
  [4,[1,2,3,4,5,6,7],[11,5,4,10,12,13,2]],
  [6,[1,2,3,4,5,6,7,1,3,5,7],[41,6,54,30,39,34,53,9,37,62,40]]
]) for(let h=1;h<=7;h++)
  if(rank(F.filter((_,i)=>dot(U[i],h)))!==b) throw Error("rank");
```

To get b=3, remove any one pair of the four-dimensional bank and quotient the covector space by that removed covector's line. Every complement remains spanning: one that contained the removed vector already kills it in the quotient; one that did not contained a full basis before quotienting. The other listed covectors survive because they were distinct and nonzero. For b=1 use a basis of images, each marked by the unique nonzero covector.

Banks on input direct-sum blocks add both b and their mark counts while keeping the same image space; complementwise spanning is preserved. Thus four-dimensional blocks contribute seven each. Add the b=1 or b=3 seed for residues one and three; for b≡2 and b≥6 use the eleven-mark b=6 seed plus four-dimensional blocks. The b=2 case uses the transpose of the two-dimensional-side construction. Each count meets the corresponding lower bound.

**Structural transfer.** The [marked-lattice atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) keeps integral constraints beyond projected rank. Here the overlap matrix of the Fano complements restores the parity that is lost in the average lower bound. The four-dimensional seed tiles the whole input direction by direct sums; the six-dimensional seed is the separate boundary repair needed to hit the fractional count in residue two.
