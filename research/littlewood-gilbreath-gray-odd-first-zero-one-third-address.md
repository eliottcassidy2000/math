# The one-third Gray address attains the Lucas bound at every r = 1 mod 4

Use the [dyadic balanced collar](https://github.com/eliottcassidy2000/math/blob/3b1f1fbaf789f2912d6ae606dfdeefb1bcf6e/research/gilbreath-balanced-collar-maximal-gray-fibers.md) of order r, with H=2^r:
```
(2,4,...,H, H-w,H+w, H,...,4,2),    w positive odd and w<H.
```
Rows use iterated absolute differences in [Odlyzko's convention](https://doi.org/10.1090/S0025-5718-1993-1182247-7). For all r=1 mod 4, the [Lucas lower bound](https://github.com/eliottcassidy2000/abstract-structures/blob/d78706798f643220deaf8b48069f4ceafb9c053c/abstract-concepts/gilbreath-dyadic-collar-first-zero-lucas-lock.md) at depth r+2 is attained by **w=(H+1)/3**. The two reflected middle addresses give the same entire unsigned triangle below the raw row. This is an exact integer-fold result, invariant under common scaling; it does not realize prime gaps.

There is now one uniform choice of address for all widths with at most one trailing binary one:
```
w = (2^r - (-1)^r)/3.
```
For even r, this is the largest element of the [known earliest-hit set](https://github.com/eliottcassidy2000/abstract-structures/blob/68206ccf811006fe2a058cdddf4cc2c7f195356d/abstract-concepts/gilbreath-gray-even-order-earliest-zero-exact-fiber.md), immediately by its two-fold recursion. The new part is all r=1 mod 4, including arbitrarily large non-Mersenne widths. The argument below does not classify all attaining addresses at those widths.

## Put the carries in three columns

For odd r>=3, let v_j be right-edge depth j in the prefix after appending H-w, z_j after appending H+w, and q_j after appending the following H. Thus q_(r+2) is the leading value at the proposed depth, since those first r+3 raw gaps determine it. The first column uses the known geometric edge:
```
v_1=w,       v_(j+1)=|v_j−2^(r−j)| for 1<=j<r.
```
The closed form, by substitution, is
```
v_j=(2^(r−j+1)+(-1)^(j−1))/3,      1<=j<=r.
```
The second column starts z_1=2w and obeys z_(j+1)=|z_j−v_j|. It satisfies z_j=2v_j+e_j for 1<=j<=r, where e_j=0 for odd j, 1 for even j. Indeed v_j−2v_(j+1)=(-1)^(j−1), and z_j>=v_j, so the correction toggles by +1 then -1. In particular z_r=2 and z_(r+1)=1. At every step 1<=j<=r we have z_j<=2z_(j+1), including the terminal equality.

The third column starts q_1=q_2=w and q_3=0. From then on, **0<=q_j<=2z_j is invariant**: if q_j lies in this interval, |q_j−z_j|<=z_j<=2z_(j+1). Thus q_(r+1) is one of 0,1,2. This is where the problem becomes a single Pascal parity check. At depth r+1 of the right edge of a prefix of length r+3, the cone uses the raw sites 1,…,r+2; the two odd entries have relative indices r−1 and r. For r=1 mod 4, r−1 is a binary submask of r+1 (add 2 in a zero low bit), and r is not (its units bit is odd). Hence q_(r+1) is odd, so it equals 1. The next fold with z_(r+1)=1 gives the asserted zero. The previously known Lucas bound rules out earlier zeros. The case r=1 is the direct four-site word (2,1,3,2).

For r=3 mod 4, the same argument gives the opposite local result: neither r−1 nor r is a submask of r+1, so q_(r+1) is 0 or 2, and the next leading height equals exactly 1. The higher trailing-one cases still need another mark or another address. Integer magnitude and Pascal parity play different roles: without the envelope, parity leaves every odd value possible; without the parity, folding leaves three candidates.

## Exact spot checks

```js
const abs=x=>x<0n?-x:x;
for(const r of [5,9,13,17,21,25,29,33,37,41,45,49,53,57,61,65,129,257]){
 const H=1n<<BigInt(r),w=(H+1n)/3n,p=Array.from({length:r},(_,i)=>1n<<BigInt(i+1));
 let a=[...p,H-w,H+w,H];
 for(let d=0;d<=r+2;d++){
  if((a[0]===0n)!==(d===r+2))throw Error([r,d]);
  a=a.slice(1).map((v,i)=>abs(v-a[i]));
 }
}
```
