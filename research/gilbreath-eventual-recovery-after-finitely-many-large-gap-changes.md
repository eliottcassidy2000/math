# Gilbreath recovery after finitely many large changes of half-gap

The bounded-change rule can recover even after the leading 1 has already failed. Start an increasing integer sequence at 2,3 with positive integer half-gaps g_i. Suppose all but finitely many successive changes satisfy |g_(i+1)−g_i|<=2, and the parity word of those changes is **not eventually periodic with a power-of-two period**. Then the leading entry of its absolute-difference array is eventually always 1. There is no upper bound on the half-gaps themselves, and the exceptional changes can be arbitrarily large. This is a statement about a restricted infinite class of integer sequences, not about the actual prime gaps.

The [renewable change-at-most-two rule](https://github.com/eliottcassidy2000/math/blob/9c7ee4465008f35a403b3af0bb9c1420d2a85bda/research/weil-gilbreath-bounded-gap-increments-renewable-leading-one.md) assumes the cap everywhere and a good start. Here one phase retires the legacy high values; a second restores the odd boundary even if it was previously wrong.

## Finite retirement of all heights above two

Let D denote adjacent absolute difference on an infinite nonnegative row. Put w=Dg. The row w is bounded, with at most finitely many entries above 2. For any fixed r, the tail of D^r w is again capped at 2, since a dependency window wholly in the old tail cannot create a larger entry. Moreover that tail has infinitely many odd entries. Otherwise D^r w modulo 2 eventually vanishes; composing with further differences gives eventual zero for D^(2^k) for some 2^k>=r. Over F₂ that operator is 1 plus shift by 2^k, contrary to the hypothesis.

Consider any current derived row with largest value B>2. Choose a position t in its tail with value 1 after every entry above 2. The [maximum-level lemma](https://github.com/eliottcassidy2000/math/blob/b3626ecc9f86809f31cef32cbf642af2db8c7919/research/littlewood-gilbreath-top-height-retirement-actual-prime-gaps.md) says that a descendant equaling B must have its entire input window in {0,B}. Every window ending at or beyond t either contains the 1 at t or lies entirely in the tail capped at 2. Neither can give B. Consequently taking t further differences retires B from the **entire** infinite row: every cell at that depth has right endpoint at least t. Repeat at most B−2 times, choosing a new t in each current row. Eventually one entire derived row is capped at 2.

In fact this retirement step only needs that no finite derived row's tail is identically zero: at the selected t a value 2 works just as well as 1 to block any B>2. The parity hypothesis is the convenient stronger condition used for the next step.

## Restore the physical leading cell

In the derived row capped at 2, choose one odd entry (necessarily 1). Any sufficiently long prefix contains that 1, so its full apex cannot be 2 by the same maximum-level lemma. Taking the remaining differences shows that the half-gap triangle's successive complete-prefix tips T_n are therefore in {0,1} for all large n.

Infinitely many of these tips are 1. If they were eventually all 0, invert binary Pascal: g_n mod 2 would be an XOR of finitely many sequences binom(n,j) mod 2 for fixed j, each periodic with a power-of-two period by Lucas. Then g's parity, and hence w's parity, would be eventually dyadically periodic.

The exact update of the full odd boundary A is A↦|A−2T_n|. This follows by appending one endpoint in the original triangle: all even entries on its right diagonal are exactly twice the corresponding half-gap triangle entries, and the previous full odd tip is the final comparison. Once T_n is binary, a zero is inert and each 1 lowers A by two until A=1; it then stays 1. The infinitely many ones therefore restore the leading boundary, without needing any earlier leading value to have been correct.

More generally, once the half-gap tips are known to be binary, recovery needs exactly (A−1)/2 later tips equal to 1 from a current odd boundary A, unless it is already 1. This separates retirement of hot drivers from restoration of the actual boundary.

## Why the parity premise cannot simply be dropped

Take g=(1,4,5,6,7,...). The exceptional first change has magnitude 3 and every later change has magnitude **one**. But w=(3,1,1,1,...) has dyadically periodic tail, and Dw=(2,0,0,0,...). The half-gap tip is therefore exactly 2 at every length at least three, making the full boundary alternate 1 and 3 forever after its initial failure. Conversely, after the same first shock one can take the subsequent changes to be 1 exactly at positive square indices and 0 otherwise; infinitely many ones with unbounded intervening zero runs rule out eventual periodicity, so the boundary recovers. These examples are synthetic, not prime subsequences.
