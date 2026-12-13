# Lucas windows as carry-free margin ideals

**Proved.** With literal-one marks and no literal-zero projections, the feasible window margins on a length-n cap-three tape form an upper set in the bitwise submask order (truncated at n−1). Each free gap contributes at most O(log² n) generators, and the quadratic logarithm is sharp. This gives the full geometric spectrum in O(g log² n + n log n) word operations for g free gaps, instead of testing every possible interval. It is the geometric half of the [independent Newton rank criterion](https://github.com/eliottcassidy2000/abstract-structures/commit/faccf507cd39af33bbcfd20f16fb38e223ffeb42); intersection with that criterion gives the actual hot bands.

## Replace a window by its two carry-free margins

At length a, write t=n-a. A Lucas window starting at j is available iff j is a submask of t. With k=t-j, this is exactly the carry-free equation j+k=t, j&k=0. For a free gap [L,R], write M=n-1-R. Containment in the gap is equivalent to j>=L and k>=M. This proves monotonicity in the *bitwise* order: if t works, every added bit of a supermask can be assigned to either margin, making neither smaller. It need not be monotone in ordinary numeric order.

For a numerical lower bound x, form the list B(x) consisting of x itself and every word obtained by replacing a zero bit e of x by 1 and clearing all bits below e, leaving higher bits unchanged. Truncate to words <=n−1. Every entry is >=x. Every word y>=x contains an entry as a submask: use x if y=x, or the highest bit at which y differs from x otherwise. It follows that a complete set of generators for the gap is

    s = b OR c,   b in B(L), c in B(M), b&c=0, s<=n-1.

If s is a submask of t, assigning all extra bits to b explicitly constructs one Lucas start j. Conversely any available pair (j,k) contains some disjoint generators of its two threshold sets. Mark the union of generators from all gaps, then use an OR zeta transform on the Boolean cube of the next power-of-two width; for each bit, copy truth from the bit-cleared mask to the mask with that bit set. The same recurrence can carry one originating gap and pair if a witness is wanted. Finally intersect with the Newton rank flag for a=n-t. This algorithm counts word operations, with addresses of O(log n) bits.

The quadratic bound on minimal generators cannot be improved: the gap with L=M=1 has both margins positive, so its minimal feasible t are exactly all two-bit masks that fit. At n=2^w there are binom(w,2). The **smallest numerical t** is cheaper to compute: if L&M=0 it is L+M. Otherwise in a strictly increased pair consider the highest first-divergence bit. It is zero at both thresholds and all higher prescribed bits are disjoint. Rounding just that one side at that bit and retaining the other threshold still gives disjoint margins and can only lower t. Thus to find the smallest t it is enough to scan pairs with an unchanged threshold on one side, O(log n) candidates; that shortcut does **not** give the full spectrum.

## The two ledgers actually differ, and the closure has a boundary

- On four sites with literal ones at 0 and 1, the right window gives geometry at length 2 but the two pinned parities force the first Newton coefficient after the constant to be zero. Thus length 2 fails **only parity**. Lengths 3 and 4 each pass parity but fail **only geometry**.
- Literal zeros can destroy the bitwise upper-set property. On eight sites with literal 1 at 1 and literal zeros at 2 and 7, the margin t=2 (length 6) admits an integer hot word `21030000`. At its supermask t=3 (length 5), the two surviving candidate windows [2,6] and [3,7] project to the same set [3,6] and cancel. That length passes the parity ledger with `01011010` but has no hot lift. Hence the geometric monotonicity cannot be carried through the zero-projection without keeping the XOR of coincident products.

Checked 834274 gap/margin instances through width 50 against direct enumeration of all starts, including reconstructing each generator's two margins and checking the shortcut for the least numerical margin. This is a single-cone statement and does not assume prime gaps have the requisite literal marks.

```js
function lowerMasks(x,M){
 const A=x<=M?[x]:[];
 for(let E=1;E<=M;E*=2)if(!(x&E)){const a=(x&~(2*E-1))+E;if(a<=M)A.push(a);}
 return A;
}
function gen(L,R,M){
 const ans=[];for(const j of lowerMasks(L,M))for(const k of lowerMasks(R,M))if(!(j&k)&&j+k<=M)ans.push([j+k,j,k]);
 return ans;
}
// For one gap [L,R]: use gen(L,n-1-R,n-1).
```
