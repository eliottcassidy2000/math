# Exact robust crown prime budgets for eleven through fourteen rows

Use the [disjoint-tile crown compiler](https://github.com/eliottcassidy2000/math/blob/e1bdf9179107565489623245474e8de37bc7623a/research/gilbreath-crown-compiler-sharp-robust-prime-budgets.md). The budget k(m,d) is the shortest length of m binary words such that every ordered pair has at least d positions with first bit 1 and second bit 0. For m=11,12,13,14, k(m,1)=6. For d≥2,
    
    k(11,d) = ceil(11d/3);
    k(12,d) = ceil(11d/3) + [d≡3 mod 6];
    k(13,d) = k(14,d) = ceil(26d/7).

The d=1 lower bound is Sperner, attained on triples of a six-set. The general cut count gives k≥ceil(m(m−1)d/floor(m²/4)). For m=12 at d≡3 mod 6, equality before rounding would force every column balanced and both directions of every pair to have exactly d witnesses. Row weights would then be equal and equal to k/2. But k=11d/3 is odd, so one additional column is necessary.

## Construction toolkit

* Nonconstant affine characters on F₂³ give 14 weight-four words of length eight and Hamming distance at least four. Thus they give d=2 throughout.
* The translates of the nonzero squares in F_q, q≡3 mod 4, give q words of length q, weight (q−1)/2 and pair intersection (q−3)/4, hence witness count (q+1)/4. This is the quadratic-character construction: off the zeros, expand the product of (1+χ)/2 and use the sum −1 for the pair of distinct shifts; the endpoint corrections cancel the linear χ terms because χ(−1)=−1. Use q=11,19,27. For q=27 one can take F₃[T]/(T³−T−1).
* The [Paley Hadamard matrix](https://onlinelibrary.wiley.com/doi/10.1002/sapm1933121311) of order 12 gives 22 weight-six length-12 words at Hamming distance at least six: normalize the first row to all ones, omit it, and retain the other rows and their negatives. Explicitly the remaining square block is Q−I, Q_ij=χ(j−i) on F_11, with an initial +1 column and all-ones top row. Thus 12 columns buy d=3 even at m=14.
* The 15 nonzero binary Walsh functions on F₂⁴, with zero removed from the coordinates, give weight eight and Hamming distance eight on length 15. Thus d=4 costs 15.

For m=11, the bases d=2,3,4 cost 8,11,15 and concatenating the 11-column d=3 bank gives all d≥2.

For m=12, the bases d=2,…,7 cost 8,12,15,19,22,26. For d=5 use q=19. For d=6 take the orthogonal 12×12 sign matrix above, remove its all-ones column and pair every other column with its complement. The 22 resulting columns have six directed witnesses for each distinct pair. For d=7 use the q=27 quadratic-residue design; retain 12 rows that all agree on one coordinate, possible since each bit occurs in at least 13 rows, and delete that coordinate. The directional counts are unchanged. Concatenate the d=6 bank to reach every required residue class.

## The 26-column saturation for thirteen and fourteen rows

On F_13 union {∞}, let X be the nonzero squares and Z the nonsquares, each of size six. Use the 13 translates of the complement of X in F_13, and the 13 translates of Z with ∞ adjoined. Each column has size seven and each row weight 13. For any nonzero difference, the two finite overlaps of X and Z sum to five: expand the two same-color χ indicators on the positions avoiding the two zeros, where there are 11 positions and character-product sum −1. Passing from X to its complement adds one to its overlap, making every finite pair occur in exactly six columns. A finite point occurs with ∞ in six columns as well. Thus every ordered difference is 7. More generally the same argument works on F_q union {∞} for any prime power q≡1 mod 4, giving 2q columns and (q+1)/2 witnesses on q+1 rows.

For m=13,14 the bases d=2,…,8 cost 8,12,15,19,23,26,30. The d=6 bank concatenates d=2 and d=4; the d=8 bank concatenates two d=4 banks. Concatenating d=7 proves all higher cases. These are sharp within the disjoint-tile compiler only.
