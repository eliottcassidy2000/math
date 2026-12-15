# Every Fermat rung needs a different orientation twist

Put t_j=2^(2^j), F_j=t_j+1, and Q(t)=3t⁴−16t³+30t²−32t+27. Let D_j be the positive squarefree part of Q(t_j). The normalized orientation at the marked parent t_j splits rationally under exactly the negative squarefree twist −D_j. These twists are not only distinct: **the positive rational square classes D_0,D_1,D_2,… are linearly independent over F₂**. This makes no assumption about the primality of any F_j.

## The next Fermat number is the separating read

For j≥1, F_(j+1)≡5 mod 12. The quadratic reciprocity formula for (3/F_(j+1)) as a Jacobi symbol gives −1. Hence there is some prime p_j dividing F_(j+1) at which 3 is a nonsquare. This is an existence argument even when that Fermat number is composite. The order of 2 mod p_j is exactly 2^(j+2), so p_j≡1 mod 8 and t_j has order four. Thus t_j and −1 are both squares mod p_j.

At that prime the respective reads are
```
k=j     t_j² = −1   Q(t_j) = −16t_j, a nonzero square
k=j+1   t_k  = −1   Q(t_k) = 108, in the nonsquare class of 3
k>j+1   t_k  =  1   Q(t_k) = 12,  in the nonsquare class of 3.
```
No displayed Q value is zero there. In terms of S_j=[3D_j], prime p_j reads S_j as a nonsquare and every later S_k as a square. In any nonempty finite product of these normalized S_j, j≥1, take the smallest selected index and use its prime. This proves their independence without imposing any condition on earlier entries of the read matrix.

At prime 5, t_1=−1 and t_k=1 for k≥2, so all S_j with j≥1 are squares locally while 3 is not. Therefore [3] is independent of their span. Since D_0=3, and [D_j]=[3]S_j for j≥1, the claimed independence of the actual twist magnitudes follows by the invertible change of generators. In particular, a prescribed twist can hit at most one Fermat rung. The stronger statement is that no product of distinct hit magnitudes is a square.

## The witness passes the composite rung

The first witnesses at indices j=1,2,3,4 can be 17,257,65537,641. The last is a divisor of F_5, not a Fermat prime, and still separates the rung t_4=65536 from *every* later marked slope. This is a place where the arithmetic proof uses the Fermat *numbers* and keeps working beyond the known prime list. It is not a Fermat-prime cutoff.

This complements the [all-completions classification](https://github.com/eliottcassidy2000/math/blob/8eeaae71cee5b47ecb2c1dbf6cd0d39685ba22dc/research/berggren-orientation-local-twist-classification-mod40.md) and the [global construction with free residue charts](https://github.com/eliottcassidy2000/math/blob/b9b6371c7c5ff47e7401df9ae210b63ab5db1945/research/berggren-orientation-global-twists-with-prescribed-parent-cylinders.md): the variable chart was essential to those constructions, whereas fixing the marked orbit gives a one-way triangular register of actual rational square classes. Compare the [−3 orbit fence](https://github.com/eliottcassidy2000/math/blob/4c77540562a29847131e9cd1865ed0d429769d1f/research/berggren-minus-three-twist-fermat-spine-cutoff.md). No rank or global solubility result for an arbitrary specified twist is asserted.
