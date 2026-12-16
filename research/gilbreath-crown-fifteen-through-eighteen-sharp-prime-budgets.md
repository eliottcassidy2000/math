# Exact robust crown budgets for fifteen through eighteen rows

Continue the [eleven-through-fourteen classification](https://github.com/eliottcassidy2000/math/blob/9b325a1c1ed93975bedae233ff72de6eefb983b4/research/gilbreath-crown-eleven-through-fourteen-sharp-prime-budgets.md). Still in the disjoint-tile compiler: k(m,d) is the least length of m binary supports with each ordered difference of size at least d.

For m=15,16,17,18 one has k(m,1)=6 and k(m,2)=9. For d≥3:
    
    k(15,d) = ceil(15d/4);
    k(16,d) = ceil(15d/4) + [d≡4 mod 8];
    k(17,d) = k(18,d) = ceil(34d/9).

The d=1 answer is Sperner. The cut count gives the two displayed ceilings. At m=16 and d≡4 mod 8, the odd-length candidate would require balanced columns and equal directed counts in both directions at every pair; equal row weights would then be half an odd length, contradiction.

## The short-bank exception

An eight-coordinate bank with d=2 has at most 14 rows. Weight 0 or 1 is impossible for multiple rows, as are weights 7 and 8 by complementation. If a row has weight two, all others avoid its support, hence form a length-six, minimum Hamming distance four code of size at most four. If a row has weight three, the other rows meet its support in zero or one point, giving four classes. Inside each class the Hamming distance four is carried only by the five outside coordinates, so each class has at most two rows. These two size bounds follow by summing pairwise distances, using M(M−1)·4/2 ≤ l M²/4 on binary words of length l. We dispose of weights five and six by complementing. In the all-weight-four case each coordinate pair belongs to at most three words, since their two further coordinates must be disjoint among those words. Counting pairs gives 6M≤3·28, thus M≤14. Shorter banks pad with zero columns.

At nine coordinates take the following 18 support masks, with least significant bit the first coordinate:
    
    454,421,412,403,346,369,333,299,310,
    185,203,213,242,488,174,103,124,31.
    
Each mask has weight five; the intersection of any two is of size at most three. This proves attainability simultaneously at all four sizes.

## The repeating banks

The prior note gives the Paley, affine Walsh and square/nonsquare designs. For m=15,16 use these bases:

    d                3   4    5   6   7   8   9  10
    k(15,d)         12  15   19  23  27  30  34  38
    k(16,d)         12  16   19  23  27  30  34  38

Use the balanced order-12 Hadamard rows and their complements at d=3. At d=4, Walsh on F₂⁴ with its zero coordinate removed supplies 15 rows in 15 columns; keeping zero and using the nonconstant affine functions supplies 30 rows in 16 columns. At d=5,6,7 use quadratic-residue translates in F_19,F_23,F_27. At d=8 pair the 15 nonzero Walsh coordinates with their complements to get 16 rows of length 30. At d=9 take q=17 in the square/nonsquare construction on F_q plus ∞: all 18 rows have weight 17, and every pair occurs in eight columns, giving nine directed witnesses in 34 columns. At d=10 use two d=5 banks. Repeat the d=8 bank to cover all d≥3.

For m=17,18 the bases d=3,…,11 cost 12,16,19,23,27,31,34,38,42. The changes are d=8 using the 31 nonzero Walsh functions on F₂⁵ (omit coordinate zero), and d=11 using the 43-column quadratic-residue design on F_43 and then dropping a coordinate after selecting 18 rows that all agree there. All other bases already supply at least 18 rows. Repeat the d=9 bank.

These are numerical optima for the compiler, not claims on unrestricted finite wheel designs or consecutive primes.
