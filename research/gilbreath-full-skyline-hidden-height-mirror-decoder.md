# An appended cap decodes the hidden height in the six-gap skyline switch

Start from [Shannon's actual consecutive-prime collision](https://github.com/eliottcassidy2000/abstract-structures/blob/aea89cb1af7fbff0252a39c486b17ae0dc488bca/abstract-concepts/gilbreath-actual-prime-full-last-crossing-regeneration-collision.md). Its two six-gap words start at 118931 and 2461601, have the same incoming last crossings of every height, and really append half-gap 5. Their old right edges are (4,1,1,23,1,14) and (4,1,23,23,1,14). The following calculation isolates the extraordinary strength of that common append: its outgoing cap alone is injective on the entire odd-height one-coordinate class, not just on the two prime witnesses.

**Exact law.** Freeze the old edge to (4,1,x,q−1,1,14), with integer q≥24 and 1≤x≤q−1. This whole interval keeps the old last crossings unchanged. Appending g=5 gives the new edge
```
(5,1,0,x,q−1−x,|q−2−x|,||q−2−x|−14|).
```
Its maximum is M=max(x,q−1−x). Its last maximizing depth is 3 if 2x>q−1, otherwise 4. To check that no later site can win, first take x≤q−2: the depth-five height is one less than q−1−x, and the depth-six height either shrinks it by 14 or is 16−q+x < x. For x=q−1 the last two heights are 1 and 13, both below x. Depths 0,1,2 are also strictly below M because M≥(q−1)/2. Thus M and its maximizing address recover x outright: use x=M at depth 3 and x=q−1−M otherwise.

Without an address the only possible alias is reflection x↔q−1−x. For even q those candidates have **opposite parity**. Hence M and the already known incoming parity recover x; for odd q the reflection instead stays within the same parity class whenever both positions are allowed. This is an exact parity dependence, not a numerical analogy. At q=24, M=22 recovers x=1 and M=23 recovers x=23. Every one of the twelve odd inputs x=1,3,…,23 gives a different cap, and those caps are exactly 12 through 23.

Checked the algebra by an exact integer scan for all 130,563 pairs (q,x) with 24≤q≤512 and 1≤x≤q−1, applying the literal right-edge update and verifying the maximizing address and decoder. The two endpoint prime windows were independently replayed using the linked lists. The interior fiber is an integer-edge model: there is no assertion that its other members arise from prime windows, or that arbitrary last-crossing states have this decoder.

The [first touching receipt](https://github.com/eliottcassidy2000/math/blob/566ff58dd3e6d1b019bb2748f0c2ed75edc82a3c/research/gilbreath-first-touching-receipt-exit-height-budget.md) is a different observation problem: there one predicts the outgoing cap from selected incoming reads. Here the outgoing cap is the read and it recovers the hidden incoming coordinate. These opposite directions should not be identified.