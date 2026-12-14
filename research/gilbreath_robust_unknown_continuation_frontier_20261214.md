# Robust Gilbreath completeness after unknown bounded gaps

**Actual prime anchor, adversarial continuations.** From the normalized gaps of the odd primes ending at 1,742,563 (rank 131,072), every continuation of up to **374** normalized gaps in [0,65] produces complete antidiagonals at every new endpoint. No later prime endings or later height rows are read. This is a finite robust fallback for the cap, distinct from the [finite actual-prime cap through the anchor](https://github.com/eliottcassidy2000/abstract-structures/commit/664dadfc8a85f806efbe4975585397264fa63c4f), which supplies row 110. It is not an all-order upper bound on prime gaps, nor a proof that this same fixed anchor works forever.

The same anchor certifies all 348-gap extensions with cap 80, 318 with cap 100, 284 with cap 128, 181 with cap 256, and 105 with cap 512. For **one** further step it certifies that every normalized gap through **32,706** produces a *complete new antidiagonal*, not just a binary new apex. [Standalone exact replay](https://github.com/eliottcassidy2000/math/commit/2239fe05354388b1f68cf3b5b6a78881ee60d208).

## A moving binary frontier pays a second budget

Let w=(w_0,...,w_(n−1)) be a right antidiagonal in increasing depth, with all entries at most D. Appending the raw gap x in [0,D] replaces w by y, where y_0=x and
```
                    y_(r+1)=|y_r−w_r|.
```
Every entry remains at most D. Suppose w_r is binary for all r≥R. Across this old binary suffix each encountered 1 subtracts one from any y_r>1, while a zero does nothing. Once binary, y stays binary. Hence if old w has at least D−1 ones in [R,S−1], new y is binary from depth S, whatever x was. No assumption about a comparison winner is needed before the tail cools.

Binary from depth S alone is not a completeness certificate. Use [the §10 ordered criterion](https://arxiv.org/html/2612.17568v1#S10): each entry must be at most one plus the sum of deeper entries. If the new binary suffix from S has at least D−1 ones, it pays for all shallower heights (all ≤D), and every binary entry meets the criterion automatically. The required frontier can consequently be deeper than half the antidiagonal. Forcing it to remain within the lower half only certifies the first 232 steps at D=65; charging the remaining suffix directly raises this to 374.

## Neither budget uses any future endings

Fix the initial rank n and measure its full parity antidiagonal c once. At endpoint n+j the parity in the depth interval [R,S−1] is the word in labels d=R+1,...,S. Transporting it back j steps gives the exact affine equations
```
           (1+shift)^j y = c|_[R+1,S−j].
```
The [exact affine decoder](https://github.com/eliottcassidy2000/math/commit/e5fdd72d3c6f732eb5f12dab77c5acb4ad987f8f) gives the least possible number of odd cells in this interval. Here even an interior band is admissible for that minimization: complete to the left with the coefficient of y_d equal to one, and to the right with the last coefficient equal to one. Then invert the whole Pascal transform to recover an ending extension consistent with the anchor. In particular the computed minimum is valid regardless of what graph of future folds is realized. On the induction's certified binary part, odd cells are actual ones.

Choose the least S with this minimum at least D−1. The exact minimum is nondecreasing when the tested interval is enlarged (extensions of any smaller interval still match its anchor equations), so doubling and binary search suffice. Next evaluate the minimum for the *new* suffix from S using jump j+1 and the ending rank n+j+1. If it is at least D−1, the depth-S cap and completeness both hold at the new rank. Carry S forward as the next frontier. This induction conditions only on the original parity anchor and the uniform numerical height bound D. The cap is a conclusion of the transport, not an additional assumption on any future antidiagonal.

At D=65 the last certified frontier is 130,705 after 374 steps. The guaranteed paying count is never below 128. At the one-step cutoff S=65,537 there are 32,716 actual binary ones in the old interval and the new suffix has at least 32,705 ones for every ending bit. Thus any raw x≤32,706 meets both D−1 tests. The replay checks the rank, the old raw cap, those exact affine counts, and the stopping depths in the table. Row 110 of the original finite array comes from the separate replay linked above.

This turns a measured old cap into a local renewal certificate. It still leaves the all-order renewal problem: find new shallow binary frontiers from prime arithmetic instead of letting the certified frontier drift to the end, and cope with unbounded normalized prime gaps. The proof deliberately does not conclude anything beyond its certified window.

## One more guaranteed step from the surviving binary reserve

For a bounded new raw gap x≤D and an old antidiagonal entirely bounded by D, a binary tail with B≥max(0,2D−3) ones suffices to make the next antidiagonal complete. This universal B threshold is sharp for D≥2. All new heights stay ≤D. On the binary tail, even for the cheapest placement of its B ones (delete the zeros), the sum of the new heights is at least floor((B+1)/2); this follows directly by cooling z to 0/1, then alternating. The threshold makes that sum at least D−1, paying every earlier height. Within the binary tail of drivers, every new height above one is paid by the next, and the final height is binary because z≤D≤B+1 (check D=1 directly). Sharpness is the old prefix [D] followed by 2D−4 ones, with appended raw gap D: the new prefix height D enters the tail at zero, and is paid by only D−2 ones. This is the bounded-input variant of [the sharp one-step reserve](https://github.com/eliottcassidy2000/math/commit/59139f4b07e78635515f7afa9e98729deb2088f5).

At the end of the 374-step D=65 certificate, its frontier has **at least 128** binary ones left. Since 2D−3=127, this proves **375 steps of completeness** for every continuation in the same cap. The extra step does not claim another certified renewal reserve; the reported 374 is the length with both the explicit frontier and the residual reserve tracked. More generally the terminal binary reserve is at least 2D−3 also for D=100 and 128 (236 and 253 respectively), so those completeness-only lengths gain a step (319 and 285). For D=80, 256 and 512, the terminal reserves 143, 432 and 905 do not justify this final shortcut.
