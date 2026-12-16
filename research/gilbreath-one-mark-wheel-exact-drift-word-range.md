# Exact legality of an arbitrary one-mark drift word

The [one-mark independent-block threshold](https://github.com/eliottcassidy2000/math/blob/9e7a3e37dc0f47b7c70b66d6ad8f5e146f1dae6e/research/gilbreath-pascal-wheel-one-mark-exact-quadratic-construction.md) and the [adjacent-block correction](https://github.com/eliottcassidy2000/math/blob/9b9c32e621e75df7f6f84686b70e02d308cf8aad/research/gilbreath-one-mark-wheel-adjacent-letters-exact-boundary-cost.md) have an exact common extension to arbitrary tapes. Normalize the filler to 1, take any period R≥4, mark its second gap, and let each marked gap choose a net period return δ_i∈{−1,0,1}. Write s_0=0 and s_i=δ_1+···+δ_i as ordinary integers.

**The finite word can avoid zero from some start on the p wheel iff**
```
R + max(s_0,...,s_(T−1)) − min(s_1,...,s_T) < p.
```
No assumption of homogeneous blocks or independent starts is needed. The elapsed periods, not just the letter count, are captured by the ordered partial sums.

The period starting at s_(i−1) first takes the filler step 1, then the marked step δ_i−(R−1), then R−2 positive unit steps. Hence its visited-address set is the entire integer interval
```
[s_i+2−R, s_(i−1)+1].
```
Consecutive intervals share their common boundary s_i. The concatenation therefore visits every integer from the minimum left endpoint to the maximum right endpoint. Reduction modulo p covers the whole circle exactly when the interval length is ≥p. Otherwise shifting the start to put zero at a missing residue works. The integer representatives of negative normalized steps need not be literal negative gaps: the wheel only uses residues, so each can be replaced by a positive even gap with the same residue for odd p.

## Endpoints and infinite repetitions

* For a word in {0,1} with M positive returns, its interval length is exactly R+M−2 plus one if the first return is zero and one if the last is zero. Internal zero runs have no extra charge, however long they are. In particular either order of two blocks 0^k and 1^k has length R+k−1, explaining the adjacent cost and the one missing address of the isolated 1^k block.
* An infinitely repeated period word works iff its **net return is 0 as an integer** and its ordinary bridge range is ≤p−R−1, **or** its nonzero integer net return is a multiple of p and the single word passes the finite interval test. The latter alternative is actually impossible here: a displacement that is a nonzero multiple of p requires a unit-return walk to pass through p+1 boundary values, already covering the wheel. Thus the real criterion is exactly a zero-return bridge of range ≤p−R−1. If the net return is nonzero mod p, every word repeat shifts its first address and eventually visits all residues.
* Consequently an arbitrarily long two-letter alternating tape of the +1 and −1 returns is legal precisely when p≥R+2. It uses a bounded two-position walk, even though arbitrarily long homogeneous strings of either nonzero return are forbidden. This does not realize either gap as a consecutive-prime pattern.

This is a precise walk dictionary for the [Pascal-mask test](https://github.com/eliottcassidy2000/math/blob/4709bf885a6d5593d046ec35a16bb7057213b681/research/gilbreath-pascal-submask-two-block-quadratic-prime-wheel-cap.md) and the [same-gap simultaneous-wheel problem](https://github.com/eliottcassidy2000/math/blob/31572beca74d54235ed58847438fe13b5838089d/research/gilbreath-one-mark-simultaneous-wheel-physical-gap-height.md); it also echoes the [shared-seed table-wedge boundary](https://github.com/eliottcassidy2000/math/blob/dded51db81180ff7ad237367a3ec6f15ee8a233c/research/collatz-after-ascent-signed-joins-ferrers-boundary.md), where contact depends on the running position and not solely the final join.

```js
for(let R=4;R<=12;R++)for(let T=1;T<=7;T++)for(let a=0;a<3**T;a++){
 let w=[],z=a;for(let i=0;i<T;i++){w.push(z%3-1);z=Math.floor(z/3);}
 const s=[0];let x=0;const V=new Set([0]);
 for(const d of w){s.push(s.at(-1)+d);for(const g of [1,d-R+1,...Array(R-2).fill(1)]){x+=g;V.add(x);}}
 const L=R+Math.max(...s.slice(0,-1))-Math.min(...s.slice(1));
 if(V.size!==L||Math.max(...V)-Math.min(...V)+1!==L)throw Error("interval");
}
```
