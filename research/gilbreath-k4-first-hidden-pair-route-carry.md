# The marked K4 carries the first hidden pair of Gilbreath routes

Use the [exact cap-two first-hit count](https://github.com/eliottcassidy2000/math/commit/dd114d872054720e8ea2ad9d6444546ed0ee2c02), the [balanced tournament switches and signed Collatz character tetrahedron](https://github.com/eliottcassidy2000/math/commit/b09cb5faada9a8ed641dc4c61ee822098b9470c7), and the [tetrahedral Haar square-cycle chart](https://github.com/eliottcassidy2000/math/commit/b1bcb365843af6d029680d287f1bc022c08ec09a). The K4 here is marked: divide its six edges into the three perfect matchings relative to a fixed reference tournament. It is not the unmarked four-isomorphism-class census.

## Which XOR is a tournament cut

For bits a,b, flip the three matchings by the mask (a,b,a xor b). These four switches are cuts (the empty cut or a balanced two-by-two cut) and compose exactly by bitwise XOR. In the cap-two strip, for a boundary contact let a be its height-two mark times its even-prefix gate, and let b be a times its Lucas age gate. Combining these K4 switches across the contacts simultaneously gives the parity of candidates, the parity that reaches the left wall, and the parity rejected by Lucas. A missing live mark and two canceling live marks have the same tournament in this *cut* group.

## Exactly which canceled double routes come back at precision four

After its even-prefix gate passes, a contact at age k reaches the left wall along exactly binom(k−1,r−1) first-hit routes. Here r=2^a>=2 is the strip width and k>=r. Write k=qr+b with 0<=b<r. The count modulo four is
```
  b=0:                         2q−1 (mod 4)
  b=r/2 and q odd:             2
  all other b>0:                0.
```
The new class is one specific half-phase k ≡ 3r/2 (mod 2r), not every even route count.

For b=0, write the binomial as product_(1<=j<r) (qr−j)/j. After removing the powers of two, all its factors are 2-adic units. Those with j≠r/2 are −1 mod 4: v2(j)<=a−2. There are r−2 such factors, an even number. The remaining factor equals 2q−1. For b>0, use binom(k−1,r−1)=(r/k)binom(k,r). The valuation of binom(k,r) is v2(q): in the factorial-floor formula all scales <=r contribute zero, and larger scales contribute precisely until the first one bit of q. Consequently v2(binom(k−1,r−1))=a−v2(b)+v2(q). It is exactly one iff b=r/2 and q is odd, and otherwise at least two. The displayed classes follow. Width one has route count one at every positive age and no half-phase.

A second bit therefore restores a particular ghost direction of the XOR. Encode the two bits as the four vertices of the same marked tetrahedron, but use a **four-cycle of marked ports** to add one route, not composition of balanced cuts. If the present register is (low,high) and the new count has bits (a,b), the update is
```
             (low xor a, high xor b xor (low AND a)).
```
The carry is forced: a cut switch has order two, whereas adding one modulo four has order four. The port cycle is a relabeling/transport, not an automorphism of a fixed tournament (its square swaps opposite endpoints). Summing the routed counts modulo four reveals both an even pair of odd contributions and a single contact whose own multiplicity is two modulo four, although the ordinary wall marker sees neither. This is a higher-precision *route* diagnostic. It is not evidence that a height-four orange cell actually occurs, since the cap-two height rule uses only the low bit and a higher cap would need a new height update.

## Replay
```js
function choose(n,j){let b=1n;for(let i=1;i<=j;i++)b=b*BigInt(n+1-i)/BigInt(i);return b;}
for(let r=2;r<=128;r*=2)for(let k=r;k<5*r;k++){
 const q=Math.floor(k/r),b=k%r;
 const v=b===0?(2*q-1)%4:b===r/2&&(q&1)?2:0;
 if(Number(choose(k-1,r-1)%4n)!==v)throw Error([r,k,v]);
}
```
