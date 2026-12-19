# Disjoint-pair parity dynamics: full normal form and Petersen pentagon pairs

Continue [Riemann's mod-four kernel law](https://github.com/eliottcassidy2000/math/blob/a92688da26b33c7bf79e7de4955dd9dcd247b3f4/research/riemann-tournament-disjoint-pair-read-mod-four.md). It counts what the first read forgets. The iterated read has a stronger exact property: there is at most one transient, and on its image every state is fixed or belongs to a 2-cycle. Its full binary normal form follows from the same incidence identity.

Let n>=2, m=binom(n,2), A the disjoint-pair adjacency on binary edge words of K_n, B the unsigned incidence matrix, H=B^t B, J=e e^t for the all-edge vector e. Then A=I+H+J. In F_2,
```
   H²=(n mod 2)H,     J²=(m mod 2)J,     HJ=JH=0.
```
Indeed BB^t=(n mod 2)I+J_vertex and the vertex all-ones vector is killed by B^t. Also Be is a scalar multiple of that vector. These identities give A³=A by direct multiplication. Thus A² is the projection onto im A with kernel ker A, and A is an involution on the surviving space.

Let d be the dimension of the surviving space and r the rank of A-I on that space. A has exactly m-d scalar zero blocks, r two-dimensional unipotent blocks, and d-2r identity blocks. In particular there are 2^(d-r) fixed states and (2^d-2^(d-r))/2 genuine two-cycles. The parameters are
```
 n mod 4        d                r
    0           m                n-1
    1           m-n+1            1
    2           m-1              n-2
    3           m-n              0
```
For odd n, H projects onto the cut space and ker H is the cycle space. For n=1 mod 4 the residual action on cycles is I+J, and J has rank one there: a triangle has odd weight. Here n>=5. For n=3 mod 4, the extra projector J removes the all-edge direction and the residual action is identity. For even n, the image of B is the vertex even-sum space and B^t has its one-dimensional kernel inside that space, so rank H=n-2. If n=2 mod 4, the surviving space is ker J and H has the same rank there because H e=0 and e is the complementary direction. If n=0 mod 4, the rank of H+J is n-1: e is not a cut for n>=3 (test a triangle), so the two images are disjoint, and the functional e^t is independent of the rows of the symmetric H. Consequently the shared kernel has codimension (n-2)+1. The two-vertex case fits the table directly.

## Literal five-cycle consequence at five labels

For n=3 the only nonzero cycle word, the triangle, disappears. For n=5 all six independent cycle coordinates survive. On those words A x=x+s e, where s is total edge parity. An odd-weight cycle word therefore goes to its edge complement, while an even-weight word is fixed. In particular each labeled C5 goes to its complementary C5 (the complement is another 2-regular simple graph on five vertices, hence connected here). The twelve labeled unoriented pentagons partition into six actual two-state orbits of the Petersen disjoint-pair read. In contrast a 4-cycle word stays put. This is a second literal 3→5 bridge, complementary to the [cubic quotient's odd-girth calculation](https://github.com/eliottcassidy2000/math/blob/24d51dd70c570ba666a6431a4c7fccfb91e5147d/research/erdos-cubic-parity-three-five-and-square-sum-tetrahedron.md).

These are statements about parity-edit words, not orientable Hamilton-cycle counts or Fermat primality.
