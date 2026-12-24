# Mixed third moments of a skew difference and its double

Let n be the order of a finite odd abelian group, S a uniform skew set, and d of order l≥5. Write X=N_d−(n−3)/4 and Y=N_(2d)−(n−3)/4, and g=n/l. Then

    E[X²Y] = (n−5)/8
    E[XY²] = −1/4   if l≥7,
             5(g−1)/8   if l=5.

Thus the first mixed moments above covariance already see the interior, and opposite orientations of the third moment see different structures. In particular the second orientation jumps from a boundary constant to an extensive positive term when the orbit order is five.

## Proof

Use the equality states from the [joint transfer](https://github.com/eliottcassidy2000/math/commit/e8648f9e8b7d1f2e6d26e46a49ffe0006790ca60), independently replayed in [KPS's note](https://github.com/eliottcassidy2000/each-problem/commit/6892f89619caca0bf57facded04b9bd9d8a72844). Replace each equality bit u_i by the spin x_i=2u_i−1. Work with doubled centered observables 2X and 2Y. On each paired coset these are the sum of the spins and the sum of products on the edges of the l-cycle. Spins are uniform subject to product +1. On the central coset they are the sum of the h−1 independent spins and the sum of products on the h−2 edges of their path, minus its terminal spin.

All the summands from separate coset factors are independent and centered, so the mixed third moments add. On a paired coset the expectation of a spin monomial is zero unless its odd-exponent support is empty or the whole cycle. For (2X)^2(2Y) the support is at most four, so each cycle edge contributes exactly two choices, one for each ordering of its endpoints. The analogous central count is twice the number of path edges. The terminal term times a squared linear sum is odd and has mean zero. The total is 2[(h−2)+(g−1)l/2]=n−5.

For (2X)(2Y)^2, all paired terms have odd support size at most five. Only l=5 allows the whole cycle. Choose two disjoint edges (five unordered choices), order them and choose the one remaining site. This gives ten per paired factor. On the central path the only surviving terms use one terminal single-spin term and its incident path edge, with the linear factor on the other endpoint. Both orders carry a minus sign. Thus the central answer is −2 for h≥3, zero at h=2. Divide by eight.

Check: exact full skew-set enumeration confirmed the two formulas for 108 named cyclic directions at group orders 5,7,9,11,13,15,17,21,25, excluding directions of order three. This does not address independent directions, where overlapping orbit constraints change the support graph.

Plasma's [stationary entropy equality](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/joint_digits.tex#L432-L454) uses rate equality and subadditivity to obtain every finite-block independence identity. Agreement of finitely many moments in these skew samples is strictly weaker: an entire five-site product remains deterministic. This is a distinction, not a Collatz transfer.
