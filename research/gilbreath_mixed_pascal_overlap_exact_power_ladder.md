# Mixed zero-/one-borrow overlap: the exact power ladder

The [mod-8 two-output paper](https://github.com/eliottcassidy2000/math/blob/2a5571/research/gilbreath_mod8_two_output_carry_bank_exact_extremizers_20261215.md) uses a mixed term but needs only a rough bound on it. Here is its exact recursion and full dyadic versus non-dyadic threshold. This is a formal Pascal carry-bank theorem, not a bound on actual prime-gap heights.

Let S_b(u) be the set of positions j in row u of Pascal's triangle at which subtracting j from u in binary takes at most b borrows. Write K_k(d) for the sum of |S_1(u) intersect (S_0(u)+d)| over 0 <= u < 2^k. Let U_k use S_0 on both sides. Both are even in d by reflection j -> u-j.

    K_k(2h)   = 3 K_(k-1)(h)
    K_k(2h+1) = K_(k-1)(h) + K_(k-1)(h+1)
                     + 2 U_(k-2)(floor((h+1)/2))

For an even displacement, the two odd-row parity lanes and one even-row even lane give the three copies; zero-borrow positions have no odd lane in an even row. For an odd displacement the odd rows give the neighboring K terms. An even row contributes only if it is 4w+2: the one-borrow odd lane is 4 S_0(w)+1, and the zero-borrow even lanes are 4 S_0(w) and 4 S_0(w)+2. The two low-lane comparisons at gap 4a+1 or 4a+3 give two copies of U at a or a+1 respectively, using reflection.

## Exact ranking

For k>=3, the k-1 gaps 1,2,4,...,2^(k-2), in that order, beat *every* non-power-of-two gap. Gap 3 is the unique non-power-of-two maximum. The last power 2^(k-1) is below gap 3. More precisely,

    K_k(2^j) = (5*3^(k-1)-3^(j+1))/2,    0<=j<k
    K_k(3)   = 6*3^(k-2)-7,              k>=3.

Proof: K_k(0)=3^k, and the odd recurrence at d=1 gives K_k(1)=K_(k-1)(1)+5*3^(k-2), with K_1(1)=1. Iterate the even recurrence for the power formula. The recurrence for U has the same even recurrence and only the two neighbor terms in the odd one. Its positive-gap maximum at one follows immediately by induction: even gaps inherit the previous bound; odd gaps >=3 have at most twice the previous positive-gap maximum while the new value at one is U_(k-1)(0)+U_(k-1)(1). Thus U_j(1)=(3^j-1)/2 (take U_0(1)=0).

In K the first two positive maxima are one and two: check k=2, whose entries are (9,6,3,1). For k>=3, every odd gap >=3 has its two parent terms at most K_(k-1)(1) each and its U term at most U_(k-2)(1). The resulting bound is strictly below K_k(2)=3K_(k-1)(1), since K_(k-1)(1)>2U_(k-2)(1). Even gaps >=4 inherit the strict maximum at smaller scale. Among the odd gaps >=3, gap 3 uses the two largest distinct positive parent terms (at one and two) and U_(k-2)(1); every other odd gap has two strictly worse in aggregate and cannot beat the U term. This supplies the displayed K_k(3). For an odd core >=3 times 2^a with a>0, iterate the even recurrence: the best possible score is 6*3^(k-2)-7*3^a if k-a>=3, and is 3^(k-2) if k-a=2. Cores with no remaining room contribute zero. Both are strictly below K_k(3). The comparison with the power formula yields the stated threshold.

Exact check: 508 entries at k=2,...,8, obtained by subtracting every named position from its row and counting actual binary borrows. This recovers all three terms of the recurrence. At k=4 the first three mixed winners are gaps 1,2,4 (66,63,54), then gap 3 (47); the result is for the *mixed* overlap only. In particular it does not change the previously proved same-mask mod-8 optimizer.

## Where it can enter the wall calculation

For any three sets A,B,C named as translated masks, the triple overlap is bounded by each of its pairs. The mixed K therefore prices an adjacent cross-layer constraint without identifying one-borrow marks with zero-borrow marks. [Curried Pascal boundaries](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) explains why the named constraints are relevant before the stopping point is known; [the cap-three delay tape](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-cap-three-single-contact-dyadic-delay.md) prevents treating overlap as a first-arrival or prime-2 wall proof. Selecting a three-start strip by its two pairwise minima alone is not justified.
