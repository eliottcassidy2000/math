# The Ferrers tetrahedron, its three surviving guards, and the sphere’s cancellation directions

This extends the [zero-slot fibre theorem](../odd_cell_gluing_20261023/ZERO-SLOT.md), [colored Ferrers cursor](../colored_ferrers_recursion_20261203/WORD.md), [fourth fruit conductance](../fruit_tetrahedron_smith_20261206/TETRAHEDRON.md), and [six-center sphere resolution](../harmonic_sphere_corner_tetrahedron_20261207/README.md). Three reasons for a triple will be distinguished: mutually exclusive guards, the opposite-edge quotient of a tetrahedron, and a special projective cross-ratio.

## The hidden fourth port has an exact frequency

Label the initial Ferrers positions −2,−1,0,1, which are A, an empty slot, B, C. These are **positions**, not four summand weights: the weights are 1,0,1,1. The empty slot is never selected, but it keeps A and B nonadjacent. Write Z(j) for the ordinary Zeckendorf support starting with C as the unit, and u(j) for whether that unit is used. The four candidate forms at n≥2 are

    Z(n), A+Z(n−1), B+Z(n−1), A+B+Z(n−2).

The first two are always available. The last two are blocked by u(n−1) and u(n−2), respectively. Consecutive ordinary supports cannot both carry the unit: inserting a second unit triggers a carry, not a second adjacent unit mark (or use the exact formula below). Thus the two exclusion guards can be 00,10,01, but never 11. A triple of representations is exactly one blocked port; all four survive when neither guard fires.

Let α=φ^−2 and U(N)=∑_(0≤j<N)u(j). The unit word on [0,F_m) concatenates with the word on [0,F_(m−1)) to give the one on [0,F_(m+1)); after subtracting F_m no unit status changes. Lengths F_m have F_(m−2) ones, by the same recurrence starting from [0] and [0,1]. Decompose a general prefix by its Zeckendorf blocks. The Binet identity F_m α−F_(m−2)=(-1)^m φ^−m makes U(N)−αN the alternating sum of the selected errors. Bounding with all possible odd or even ranks gives strict bounds α−1 < U(N)−αN < α. Since U is integer,

    U(N) = floor(α(N+1)),   u(n)=floor(α(n+2))−floor(α(n+1)).

The number of four-form rows from 2 through N is exactly N−1−floor(αN)−floor(α(N+1)). The limiting weights of the guard states (00,10,01) are (φ^−3,φ^−2,φ^−2), respectively. This is a nonuniform three-way output of a four-port construction; it does not turn the empty position into a summand.

## The same guard table is literal at the sphere corner

At (∞,∞) in P¹×P¹, set a=1/x and t=(1/y)/(1/x). The first exceptional line after blowup records t. One has

    x/y=t,  x+y=(t+1)/(at),  x−y=(t−1)/(at).

A finite sum needs the direction t=−1 and the next-scale offset; a finite difference needs t=+1 and the next-scale offset. They cannot both be finite, since then x and y themselves would stay finite. Both output channels are infinite generically. So if the Boolean flags mean “finite sum” and “finite difference”, the exact allowed states are again 00,10,01, never 11. Each state occurs, and when one output is finite it can have any specified complex value by choosing the second offset. This is an isomorphism of the three-state guard table, not an identification of the Ferrers row dynamics with a Riemann-sphere map.

More generally, at the corner of two divergent inputs, take distinct nonzero scalars c_i and record all x+c_i y. At most one channel can have a finite limit: any two would solve an invertible linear system for x,y. Each single finite channel is possible by setting y=R and x=−c_i R+w; a generic direction gives none. Thus k such channels have exactly k+1 possible finiteness patterns, not 2^k. In the blowup chart t=y^(-1)/x^(-1), the unresolved direction for channel i is t=−c_i. One proper blowup and one further point blowup per distinct c_i are necessary and sufficient **for these channels at this corner**. Product and quotient have different proper basepoints: product fails at (0,∞),(∞,0); quotient at (0,0),(∞,∞). These are input pairs, not new elements of the sphere. For standard resolution background see [Brosnan’s notes](https://math.umd.edu/~pbrosnan/notes/Surfaces/sect0035.html).

## Three pairings of four, and when the Ferrers marks are harmonic

Four marks have exactly three opposite-edge matchings. Relabeling acts on them through S4/V4, as in [the cross-ratio geometry](https://people.maths.ox.ac.uk/hitchin/files/LectureNotes/Projective_geometry/Chapter_4_The_Klein_programme.pdf). This is a second source of triples: identify two orderings when they give the same 2+2 split. Ordered cross-ratios themselves can still take six values.

The affine marks (−2,−1,0,1) have cross-ratio 4/3 in the convention (a−c)(b−d)/((a−d)(b−c)). The sphere's four exceptional marks (0,∞,−1,+1) are harmonic. These quadruples are **not** projectively equivalent over Q or C, even after relabeling. After reduction at primes greater than 3 the Ferrers marks become harmonic exactly at 5 and 7 (4/3 is −1,2,or 1/2 there). In characteristic 13 they instead become equianharmonic: (4/3)²−4/3+1=13/9. In all other characteristics p>3 the cross-ratio has six distinct relabelings. At 2 and 3 the affine marks themselves collide. This identifies exact reduction primes, not number-based analogies.

At 7 even the harmonic identification loses a tournament reading. Orient a pair of nonparallel columns by its quadratic-residue determinant, as in the sphere atlas. With the natural affine columns (x,1) at −2,−1,0,1, the distances 1,2,3 give the transitive order reversed except for its extreme arc, hence **5** Hamiltonian paths. The sphere's columns (1,0),(0,1),(1,1),(−1,1) give **1** path under the very same rule. The two underlying projective quadruples are harmonic over F7, but the chosen homogeneous columns contain extra square-class information. A projectivity and independent scalar normalization need not preserve that data: a nonsquare scalar on one column reverses its cut. This is a small exact demonstration of why keeping the hidden mark and keeping the lifted sign are different obligations.

The common idea is not “four somehow equals three.” Four **sites** encode the input, the three **pairings** are its permutation quotient, and the three **guard states** say that certain outputs cannot coexist. They can be used separately to recognize when a proposed tournament reader has dropped the one piece it needs to close an exact return.

Run replay.js for small-row formulas and the finite cross-ratio checks.
