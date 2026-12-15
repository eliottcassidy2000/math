# Rule 90 multiway overlap from a single-bit tensor

The [four-vertex two-cone read](https://github.com/eliottcassidy2000/math/blob/ec5e3c3a71b7db9493d900b99f47801f7c6f3d50/research/rule90-four-vertex-overlap-exact-dyadic-census.md) distinguishes overlap from emptiness. The [three-cone counterexample](https://github.com/eliottcassidy2000/math/blob/4ec25fdd5ff32b69cbad35b7b6b464a6479d9362/research/rule90-three-overlaps-pairwise-k4-record-incomplete.md) shows pair counts do not determine the three-way answer. The corrected object is an exact generating function in the *named differences*.

Stack ages 0 through 2^m−1 in the sheared Rule 90 grid. Let C_m(d_1,…,d_k) count age/address tuples in which x and all x+d_i are submasks of the same age. For variables z=(z_1,…,z_k), define
```
L(z) = 1 + product_i(1+z_i) + product_i(1+z_i^(-1)).
C_m(d) = [z^d] product_(j=0)^(m−1) L(z_1^(2^j),…,z_k^(2^j)).
```
At a single bit an age bit of zero permits only all zero. An age bit of one frees all occupancy bits; the reference address bit fixes whether the nonzero differences are positive or negative. Thus the constant term is 3 and every nonzero same-sign support occurs once. Taking the coefficient after multiplying all levels keeps carries; it does not assume separation of the arithmetic at each bit.

The recursion needs at most two children per bit: if all d_i are even then C_m(d)=3 C_(m−1)(d/2). Otherwise let r be the vector of parities. The only possible least digits are r and −r, giving
```
C_m(d) = C_(m−1)((d−r)/2) + C_(m−1)((d+r)/2).
```
The terminal rule is C_0(d)=[d=0]. Each coordinate of a recursive address is a floor or ceiling of the corresponding scaled original address, so for fixed k at most 2^k states occur per depth. In particular the exact count needs O(m·2^k·k) arithmetic with memoization, instead of enumerating the 2^m time rows.

For three cones the six nonzero directions are (1,0),(0,1),(1,1) and their negatives: a literal triangular-lattice hexagon with center weight 3. At adjacent shifts 0,1,2, the triple intersection over 2^m ages is C_m(1,2)=C_(m−1)(0,1)+C_(m−1)(1,1)=3^(m−1)−1 for m≥1. Thus the total three-seed XOR support is 3^m+3^(m−1)+1 after accounting for all three pairs and the fourfold coefficient of the triple correction. For four cones the same bit rule gives fourteen directions around the center; it retains the named fourth input rather than multiplying the pair estimates.

The exact overlap tensor is for Boolean Rule 90 and its integer occupancies *before* XOR. It is not a lower bound on the integer absolute-difference prime wall.
