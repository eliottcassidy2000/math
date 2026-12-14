# Distinct parity handoff orders are pairwise independent on a fair tape

Start from the [prime-prefix palindrome filter](https://github.com/eliottcassidy2000/math/commit/c480f2300723278ab396c53605ce8c39bfd49e87) and [curried Pascal boundaries](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md). This is a **random-tape benchmark**, not random behavior claimed for prime colors or a test of integer fold equality.

Let x be an infinite fair iid binary tape. For raw length n and deterministic onset r<n, let E_(n,r) be the event that the prefix of its rth Pascal-XOR row, length n−r, is a palindrome. By the cited filter this is exactly matching the two raw edges mod 2 from r onward. The probability is 2^(−floor((n−r)/2)); moreover, **E_(n,r) and E_(m,s) are independent whenever n≠m, even if r≠s**.

## Reciprocal-polynomial proof

Regard finite reads as polynomials in F₂[z], pairing coefficient j with input x_j. Set L=n−r. The palindrome equations are represented by
```
    (1+z)^r (z^j + z^(L−1−j)),  0 ≤ j < floor(L/2).
```
They are independent: the unmultiplied vectors have disjoint two-point supports and multiplication by (1+z)^r is injective. Every polynomial P in their span is reciprocal around raw length n:
```
                  P(z) = z^(n−1) P(z^−1).
```
This is because each unmultiplied vector is reciprocal around L and the Pascal factor is reciprocal of degree r. Membership in a second constraint span at raw length m gives the same identity with m. Subtracting, or dividing the monomial factors for a nonzero polynomial, shows that the common span is zero when n≠m. The ranks of the two constraint lists therefore add, and uniform binary input turns additive rank into probability multiplication. At the same raw length the events instead nest in the onset: the adjacent XOR of a palindrome stays palindromic. Pairwise independence also does not upgrade to joint independence: at depth zero, passes at lengths 2 and 3 force the first three bits equal, so length 4 then passes with probability 1/2 rather than its unconditional 1/4.

## Two sharp benchmark consequences

1. Fix r and count all passing lengths n>r. The mean is 3 and the variance is 4/3: sum the probabilities 1,1/2,1/2,1/4,1/4,… and their squared complements. Pairwise independence makes the variance additive; the expected total is finite. If M is the longest residual width n−r passing, its tail is S_L+O(S_L²) for cut L, where S_(2k)=2^(2−k) and S_(2k+1)=3·2^−k. Indeed the expected number of passes at widths ≥L is S_L, and the two-term Bonferroni inequalities bound the upper/lower error by S_L²/2. For the observed prime-tape pattern of six consecutive initial passing residual widths 1 through 6, the fair-tape chance of *at least* those six is 1/32, since passing all six forces the first six bits equal. This is not a calibrated prime p-value.
2. For any deterministic schedule r(n), put L_n=n−r(n). Infinitely many parity handoffs pass almost surely exactly when the series sum_n 2^(−floor(L_n/2)) diverges. Convergence is the first Borel–Cantelli lemma. In the divergent case, a finite block with expected count M has variance ≤M, so by Chebyshev the probability that the entire block fails is ≤1/M. Let the upper endpoint grow from any fixed lower endpoint, then take a countable intersection. In particular a residual width L_n=2 log₂ n + b log₂ log n + O(1) has infinitely many passes for b≤2, but only finitely many for b>2. Thus in the fair model an onset retaining a fixed positive fraction of each raw width is far too optimistic. No assertion is made for an onset schedule selected in response to the entire tape.

Finite checks: 42,550 ordered distinct-width and onset pairs with widths up to 24 gave additive constraint ranks; 455 pair comparisons also matched direct enumeration for tapes up to length 14. The exact theorem uses the marked raw reflection center; two different rows cannot be treated as independent merely because their depths differ.
