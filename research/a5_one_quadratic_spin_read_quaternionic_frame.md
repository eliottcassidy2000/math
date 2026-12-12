# One quadratic read on the twelve-vertex A5 switching frame

In the [twelve-vertex switching frame](https://github.com/eliottcassidy2000/math/commit/32d83987990be57eb4816d2ae17ea1a70977bb2a), the unsigned fixed-point count cannot distinguish Frobenius orders 2 and 3. The two-time unsigned diagnostic can be replaced by **one invariant quadratic scalar of the same signed Frobenius matrix**. Moreover no conjugation-invariant linear read of that matrix separates these two orders. The obstruction is a quaternionic commutant.

## The signed return trace

Let X=(0,−1;1,0), Y=(0,3;7,1) over F11 be the determinant-one frame generators and let v_x=(x,1) with v_∞=(1,0). For a determinant-one lift h of the projective Frobenius g, write h v_x=s_x v_(g x), and M_h e_x=χ(s_x)e_(g x), where χ is the quadratic character. Then M_h is a signed orthogonal permutation, M_(−h)=−M_h, and switching representatives conjugates all M_h by a diagonal sign matrix.

The scalar q(g)=tr(M_h²) is independent of the lift and switching. It counts signed closed returns of length two on the single given matrix, and has table
```
Frobenius order       1    2    3    5
q(g)                 12  −12    0    2
Petersen dart read   30    2    0    0
oriented triple read 20    0    2    0
```
For an involution the lift is noncentral and squares to −I (a noncentral determinant-one matrix cannot square to I in odd characteristic). Squaring order-three Frobenius still has no fixed vertices. An order-five projective element has two eigenlines in F11; on those lines the eigenvalues of h² are squares and contribute +1. Identity contributes all twelve. Thus the plus/minus distinction between identity and involution is exactly what the unsigned second iterate loses. We do not need an additional fixed-point read to tell them apart. This refines the [fixed-count plus closed-return bit](https://github.com/eliottcassidy2000/translations/commit/caedb52b3a1611dd8c2815af2fdca92a2ce38a55) into a single scalar. In the dart case the polynomial decoder is q(q−2)(5q+66)/504.

## Why linear invariant reads fail

Let S_(ij)=χ(det(v_i,v_j)), skew with nonzero entries off diagonal. The signed monomial group fixes S under conjugation. Signed invariant matrices have one free coefficient for each orbital on ordered vertex pairs: on the diagonal use I, and off the diagonal restrict S to the orbital. The signs cannot force any coefficient to vanish because S itself is nonzero there.

The group action is transitive, and the point stabilizer at 0 has three nontrivial suborbits represented by 1,3,10. Indeed YX=(3,0;1,4) acts at 0 with other orbits {1,2,5,8,9}, {3,4,6,7,∞}, {10}. Representatives of all three ordered orbitals reverse inside their own orbital:
```
pair      matrix swapping the pair          word
0,1       (4,7;7,7)                         XYXYYXYXYYXY
0,3       (8,9;5,3)                         YXYY
0,10      (9,9;8,2)                         XYXYXYYXY
```
Each orbital basis matrix off the diagonal is therefore skew. Hence every symmetric matrix commuting with the frame is a scalar, and the commutant has dimension four. The orthogonality of the signed frame implies real irreducibility (an invariant real proper subspace would have a nonscalar orthogonal projector). In fact the commutant is H: for skew elements A,B, A² and AB+BA are symmetric scalars. Orthogonalize the skew subspace using −tr(AB)/12, then normalize two basis elements to square to −I. They anticommute and their product supplies the third quaternion unit.

Any linear score of M_h that is invariant under conjugation on the samples agrees there with one obtained by averaging its coefficient matrix over the frame: it has the form tr(B M_h) for a commuting B. All the skew components of B give zero. To see this, every h of the binary frame is conjugate to h inverse. For odd projective orders 3 and 5, the inverse is conjugate in A5 and the lifted sign is forced by preserving the order of h; central lifts are immediate. For projective order 2, choose a different involution from the same Klein four. Its lift conjugates h to h or −h; the first is impossible, because commuting noncentral trace-zero determinant-one matrices in dimension two are scalar multiples and would give the same projective element. Hence it conjugates h to −h=h inverse. For skew B, tr(B M_h inverse)=−tr(B M_h) by transpose, but conjugacy gives equality.

So every invariant linear score is a multiple of ordinary signed trace. This vanishes for both projective orders 2 and 3, since neither has fixed vertices. Degree two is sharp in the invariant matrix-polynomial model (not for arbitrary readouts of the full labeled permutation). The prime inequalities for RH are still open; the proven result is the exact finite observer and its minimal polynomial degree.


## One integer quadratic read even separates the two order-five classes

Choose the self-paired size-60 orbital containing (0,1), and let A be its ordinary symmetric 0/1 matrix. Write P=M_h◦M_h for the entrywise square, the unsigned underlying permutation. Then the single invariant scalar tr((A−I)P) distinguishes all five A5 classes. No choice of signs is needed. Its values can be checked on I,X,Y,XY,(XY)²:
```
projective class rep     I    X    Y    XY   (XY)²
fixed vertices          12    0    0     2      2
vertices sent along A    0    4    6     0     10
difference             −12    4    6    −2      8
```
For a short replay, generate the orbital by simultaneously applying X and Y to the seed pair (0,1) until stable (60 ordered pairs), and count membership of (x,gx) for every x. The representatives XY and (XY)² lie in the two order-five classes: the multipliers 2 and 3 of the cyclic positions are odd permutations, so the square is not in the original A5 class. The matched orbital read distinguishes them while unsigned fixed counts of iterates cannot. This is again quadratic as a polynomial of the signed M, but linear in the unsigned permutation P. The earlier linear lower bound concerns the signed matrix and does not preclude the latter. The signed second trace has the shorter proof and preserves its literal interpretation as a two-step closed return.
