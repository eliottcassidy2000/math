# Self-converse tournament classes are simultaneous pairs of tournaments

An unlabeled self-converse tournament on 2m vertices is equivalent to an **ordered pair** of m-vertex tournaments modulo simultaneous relabeling. For 2m+1 vertices there is one additional bit on each of the m vertices. This is an invertible map of objects with stabilizers, not just a count.

## Canonical coordinates

Choose an anti-involution J. A tournament's automorphism group is odd-order, since a nonidentity involution would swap the ends of an arc. Its group including anti-automorphisms has index two over the automorphism group, so all reversing involutions are conjugate by automorphisms (Sylow conjugacy, adjusting a reversing conjugator by J if necessary). Therefore the choice of J does not affect the output isomorphism class.

Index the J-pairs by i. Write u_i for the winner of the arc inside pair i, v_i=J u_i for its loser. For i≠j put x_ij=A(u_i,u_j) and y_ij=A(u_i,v_j), with A the ±1 signed arc matrix. The anti-involution gives x_ji=−x_ij and y_ji=y_ij. The first reduced tournament records x. The second points i to j iff x_ij=y_ij. Indeed the two possible edge contributions to the signed scores at u_i,u_j are x_ij+y_ij and −x_ij+y_ij, so this second tournament is precisely the recipient tournament. The optional color at i is A(u_i,c) for the fixed vertex c.

Conversely the first tournament supplies x; the second supplies a sign t_ij equal to +1 iff it points i to j, and y_ij=x_ij t_ij is symmetric. The remaining signs are forced by J and u_i→v_i. The colors determine the fixed-site contacts. Every step commutes with permuting the pairs. An automorphism preserving J must send winners to winners, so the stabilizer is exactly the common automorphism group of the two reduced tournaments and colors. In the fixed-J uniform labeled experiment, the pair winners are independent gauge bits and the two reduced tournaments and optional colors are independent uniform objects.

## Exact count and the second exponential correction

Sum over partitions λ of m into odd parts. Write c=ℓ(λ), z_λ=∏_l l^(m_l) m_l!, and
```
b(λ) = Σ_i (λ_i−1)/2 + Σ_{i<j} gcd(λ_i,λ_j).
```
This counts the permutation's orbits on unordered pairs of indices. Within an odd cycle, distances 1 through (l−1)/2 give the orbits. Between two cycles, simultaneous rotation gives gcd(l,h) orbits. No even-order permutation fixes a tournament. Each odd-order permutation fixes 2^b possibilities for either reduced tournament (no orbit can force an edge reversal), and 2^(e c) colorings with e=0 or 1. Therefore the count C(2m+e) of self-converse classes is
```
C(2m+e) = Σ_(λ all odd) 2^(2b(λ)+e c)/z_λ.
```
The first values as m increases from 0 are C(2m)=1,1,2,12,176,8784,1492288 and C(2m+1)=1,2,8,88,2752,279968,95458560. Unlike the square of the ordinary unlabeled tournament count, this requires the same relabeling in both coordinates.

In units of the identity contribution 2^(m(m−1)+em)/m!, the complete next exponential tier is
```
1 + [(m)_3/3] 2^(−4m+8−2e)
  + [(m)_5/5 + (m)_6/18] 2^(−8m+24−4e)
  + O(m^C 2^(−12m)).
```
The second tier comes from both a 5-cycle and two 3-cycles: moving five or six sites yields exactly the same deficit 4m−12 in unordered pair orbits. To bound the rest let q be the nonfixed support and a the number of nontrivial cycles. Outside that support, each fixed site incurs q−a lost pair orbits. Except for the three listed types, q−a≥6, and for bounded q this gives the remainder. For q≥26, every touching pair lies in an orbit of length at least three, so the two tournament coordinates together lose at least q(2m−q−1)/2 bits. There are at most m^q choices, giving the stated exponential bound by a geometric sum. This expansion concerns the Burnside count, not the next term in the *probability* of nonrigidity, which would also need inclusion-exclusion.

The map explains why both the [recipient model for reflected paths](https://github.com/eliottcassidy2000/math/commit/3aeb5edf0aa533ec6b349db91a2c0c5357431c92) and the [sharp first centralizer correction](https://github.com/eliottcassidy2000/math/commit/e534cfa86537f54300116885d6103381d9da1aaa) can be written with two distinct coordinates. It is not a reduction of the full Hamilton count to either of the two reduced tournaments alone.
