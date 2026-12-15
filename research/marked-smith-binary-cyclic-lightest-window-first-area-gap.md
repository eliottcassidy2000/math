# The first discriminant-area gap for a lightest-window cyclic word

In [Euler's equal-area Smith alias](https://github.com/eliottcassidy2000/math/blob/efb5de7ac88cc188f55ea65564697c4b2bb8a273/research/marked-smith-rational-alias-equal-discriminant-rank-eight.md), a cyclic order is closed under multiplication when every prefix is a lightest cyclic window of its length. This note calculates the *first gap below the largest possible prefix area* for binary weights of density 1/b (and, by reversal and complement, density (b−1)/b). It explains why an interval assumption about attainable discriminants already fails at rank six.

Take b≥2, k≥2, n=bk, and k weight-1 entries. Write P_j for the prefix sum, extended by P_(j+n)=P_j+k. The lightest-window condition is P_(i+j)≥P_i+P_j for all nonnegative i,j. The sum over all cyclic windows of length j gives P_j≤M_j=floor(j/b). Thus the largest area S=sum_(j=1)^(n−1) P_j is b k(k−1)/2, attained by the mechanical word with prefix M_j. The smallest area is k(k−1)/2, attained by placing all ones last.

**Exact next area.** Let q be the smallest prime divisor of k. The largest area strictly below the maximum is
```
b k(k−1)/2 − (k−k/q).
```
In particular the binary balanced rank-six case (b,k)=(2,3) has possible areas 3,4,6, not 5; for n=10 and k=5 there are no areas 17,18,19.

To prove the lower bound on the loss, the fundamental period d of the word must be a multiple b d' with d' dividing k (its block has exactly d/b ones). If d'=1 the lightest condition pins the single 1 to the last position and the word is mechanical. Otherwise d'≥q. At each j=bi, equality P_j=i in the averaging bound forces *all* length-j windows to have the same sum. Subtract consecutive windows: that is equivalent to period j. Hence among these k−1 prefix positions at least k−k/d' have deficit at least one.

For the matching construction let D_j be 1 if b divides j but bq does not, and 0 otherwise. Set P_j=M_j−D_j. At each deficit location the mechanical word's 1 is moved one step to the right, so this is a binary prefix function. Superadditivity holds: if i+j is not a deficit there is nothing to show; if both i,j are multiples of b, a deficit at i+j forces a deficit at i or j; otherwise the complementary nonzero residues give a unit carry in M_(i+j)−M_i−M_j. Thus the desired area is realized exactly. Reverse and complement a lightest-window word to preserve the property and transfer the same gaps to the complementary density (the new prefix is j−k+P_(n−j)).

Adding a common constant to all weights and multiplying their binary difference by a positive integer merely rescales the gaps. The same conclusions apply to the available discriminant exponents after subtracting the common contribution when an order is realized with the cyclic monomial construction. This does not classify the full area set or the actual Project 11 quotient.
