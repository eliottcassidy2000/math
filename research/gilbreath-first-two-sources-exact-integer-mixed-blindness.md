# Two source coordinates stay blind at every mixed integer order

Start with the [left-boundary classification](https://github.com/eliottcassidy2000/math/blob/a7768484ab0762914bc0e8c4c7b4e16c733e8260/research/gilbreath-minimal-first-source-blind-reference-exact-mixed-rank.md): for dyadic width P≥8, the first two interior sources are blind to the fourth-bit mixed span exactly when every even left-boundary height 4,...,P−2 is negative and all heights 1 mod 4 from 5 to P−3 are positive. Other boundary signs are free.

Under these conditions, all mixed interactions of two or more invisible edits vanish in coordinates 1 and 2 **over the integers**. In an arbitrary simultaneous edit subset the only possible change at these coordinates comes from (height,index)=(1,1). It gives coefficient changes of magnitude four if height 2 on the boundary is positive, and zero if height 2 is negative. Thus adding just that one negative to the minimum source-blind reference makes the two coordinates exactly invariant to *every* invisible-edit subset.

**Proof.** Write R_b for the product of boundary signs from height b through the apex. The signed downstream count S_(u,1) is the sum of R_b over u+1≤b≤P−1: the single step from index 1 to 0 specifies the path. For odd u≥3 this interval pairs even b with b+1. Every pair cancels by the forced even negative sign. For even u≥4 only R_(u+1) survives; for u=1 the sum is R_2+R_3, of magnitude zero or two. Invisibility at index 1 means u odd.

At index 2 an invisible gate has u=2 or 3 mod 4. The first step to index 1 is its only initial choice, so S_(u,2) sums S_(v,1) over u+1≤v≤P−2. The only remaining terms pair at v=4j and 4j+2. Their sum is R_(4j+1)+R_(4j+3)=0: the intervening signs at 4j+1 and 4j+2 are respectively positive and negative. This gives exact zeros for all invisible gates at index 2.

Any term in the expansion of a simultaneous edit uses the signed downstream factor at its last toggled gate. A term meeting a source of index at most 2 has last-gate index at most 2, since the forward index cannot increase. Index 0 is never invisible. By the exact zeros just proved the only possible surviving last gate is (1,1), which has no earlier invisible gate (height zero has none). Its isolated term has magnitude 2|S_(1,1)| on both incident coordinates. This proves the full simultaneous integral statement.

This is frozen transport, not a statement about prime perturbations or the Gilbreath wall anchored at 2.
