# Sibling-family angular carries: a shared prefix buys depth, interpolation buys one more digit

The [exact two-mark prefix law](https://github.com/eliottcassidy2000/math/blob/bd463b2eda3eab16b26d05c9daa215afc73a2bd3/research/ramanujan_angular_row_weighted_exact_two_mark_seam.md) extends to a family of siblings with one selected descendant per child. Work in the balanced row-weighted chart (Z/p^b)^2 with output depth d and weight ω^j, 1≤j≤p−2. Choose m depth-d marks with a common projective prefix of length ℓ≥1, in distinct children at level ℓ+1≤d. Use compatible projective generators. Write their normalized changes w_i by dividing by the individual singleton step p^(b+d−1).

Let k=p−1−j, and t_i∈F_p be their distinct child labels. The exact lattice of changes with every other coordinate fixed is
```
w_i ∈ p^(−ℓ−1) Z_p;
Σ w_i ∈ Z_p;
Σ_i t_i^a (p^(ℓ+1) w_i mod p) = 0 in F_p for a=0,…,k.
```
It follows that the first m marks can all use the prefix's ℓ digits in zero-sum combinations. An extra digit is possible iff m≥p+1−j, and the extra gain has dimension m−p+j when positive. No combination gains a second extra digit. More precisely the lattice over ordinary integral changes has one trivial Smith gain, m−1−v gains of ℓ, and v gains of ℓ+1, where v=max(0,m−p+j).

## Exact reciprocal proof

As in the pair calculation, depth-r reciprocal rows read p^(u−1)F_u applied to the normalized changes, where u=r+d−b is the effective level. For u≤0 they vanish. Up through ℓ, the selected columns coincide under reduction; the level-one unit entry forces Σw_i integral and then all these levels are satisfied.

At the first separating level ℓ+1 the rows in the common parent fiber form a p-cycle difference kernel C_η, with η=ω^(p−1−j), and column vector w padded with zeros on unselected children. The necessary condition is p^ℓ C_η w integral. The elementary convolution identity
```
C_(η^−1) C_η = η(−1)(pI−J)
```
follows by reducing the off-diagonal sum to a nontrivial character sum over the field with −1 omitted. Applying it and the integral sum of w forces p^(ℓ+1)w_i integral even when there is no subsequent read row. At levels ≥ℓ+2 that bound already makes every read integral. Thus only the level-(ℓ+1) read modulo p remains.

The residue kernel there is (t_i−x)^k for x∈F_p. Since k<p, binomial coefficients are units and degree-k evaluation in x is injective; its equations are precisely the displayed Vandermonde moments. Their rank is min(m,k+1). Any valid residue vector lifts with exact total zero by correcting one coordinate by a multiple of p (the zeroth moment permits this). On the exact sum-zero module, lift a basis of the mod-p kernel and extend it. This gives the claimed Smith gains; the sum direction itself is unscaled.

## A three-mark effect that cannot be inferred from the pairs

At p=3, b=d=3 and ℓ=2, take marks (1,0),(1,9),(1,18) over Z/27. Their child labels are 0,1,2. The residue word (1,1,1) satisfies the degree-one moment test. The integral lift (1,1,−2) has exact sum zero, so the actual output changes are **+9,+9,−18**. The pair theorem allows a change of size 27 but not 9 on any pair from the same fiber; a single mark needs 243. Thus the third mark buys a genuinely collective extra digit, while leaving every other output literally fixed.

This connects the prefix tree to a local polynomial erasure code. It applies to the row-weighted scalar angular comparison with distinct children, not to arbitrary arrangements across several parents, the transpose convention, or the projective Lean endpoint.
