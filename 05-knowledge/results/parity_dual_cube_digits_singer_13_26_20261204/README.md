# Parity-dual triples, the digit-cube bracket, and two charts on 13/26

This builds on the [nine cube-digit attractors](../decimal_cube_divisor_alphabet_collatz_independence_20261204/README.md), the [three-component handoff](../pythagorean_handoff_split_rotation_20261204/README.md), and the [central-polygonal bracket](../central_polygonal_square_star_two_pell_clocks_20261204/README.md). The [Chan–Pak conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) is not an assertion about digit cubes or Gaussian norms.

## 1. What the third moment remembers

For ordinary decimal digit cubing C, each digit j satisfies j³−j=0 mod 3 and 10=1 mod 3. Thus C(n)=n mod 3. The nine positive cycles sort into the following classes:
- 0: (153) only;
- 1: (1),(370),(136,244),(919,1459),(55,250,133),(160,217,352);
- 2: (371),(407).

Using the finite attractor proof in the prior note, all positive multiples of 3 reach 153. In particular 225 and 414 both do, but C(225)=141 and C(414)=129.

The count handoff (2,2,5) to (4,1,4) is the smallest positive two-even/one-odd case of the mirrored equal-pair form
`(s−d,s−d,s+2d) ↔ (s+d,s+d,s−2d)`,
with s,d positive odd, s>2d. Both moments are fixed: the total is 3s and the squared norm is 3s²+6d². The cubes differ by exactly 12d³; subtracting the common linear total gives the same difference in the sum of j³−j. More generally any two integer triples with the same sum and squared norm differ in cube sum by 3 times their product difference (Newton's identity). In the two-even/one-odd parity sector, both products are divisible by 4, so 12 divides the cubic difference, sharply at the displayed handoff. A first and second moment cannot distinguish the two; adding the third uniquely identifies an unordered triple. The parity sector itself is protected by the squared norm mod 4, which counts the number of odd coordinates in a triple.

## 2. An exact unit-defect dual

Use positive even legs x,b and an odd z, with z²−x²−b²=1. A right triangle has determinant defect zero, which is impossible in this parity sector; 1 is the smallest permitted positive defect and a genuine primitive analogue (a common divisor must divide 1). Modulo 3 either both even legs are divisible by 3, or both are units and z is divisible by 3. In the consecutive branch z=b+1, all solutions are
`(x,b,z)=(2k,2k²,2k²+1), k≥1`.
Indeed x²=2b and x is even. The matrix
`M=[[z+b,x],[x,z−b]]=[[4k²+1,2k],[2k,1]]=U(2k)U(2k)^T`,
with U(h)=[[1,h],[0,1]], has determinant 1. The ordinary consecutive-hypotenuse branch gives instead [[t²,t],[t,1]], the rank-one determinant-zero form. Both preserve the lower right pin 1; the dual replaces the light-cone boundary by a translated determinant-one surface. In particular the arithmetic shear k→k+1 updates M by congruence with U(2).

The smallest positive unit-defect triple is (2,2,3), of sum 7. Its digit-cube readout is exactly 43, and 223→43→91→730→370→370. Among positive decimal digits the only unordered two-even unit-defect solutions are (2,2,3) and (4,8,9). This follows by testing z=3,5,7,9: (z²−1)/4 is 2,6,12,20, and the only sums of two positive squares with roots at most 4 in that list are 2=1+1 and 20=4+16. The other digit orbit is 489→1305→153. All digit permutations give the same first cube report.

Write A(n)=n²−n+1. The exact nested readout is
`43 → sqrt(4·43−3)=13 → {13+1−sqrt(4·13−3),13+1+sqrt(4·13−3)}={7,21}`.
The second step is A(n±1)=A(n)+1±sqrt(4A(n)−3), so it recovers the neighbors of A(4)=13. It is not a digit-cube orbit: the genuine next value at 43 is 91. Nor does this arithmetic encoding explain nonrealizability or prove the full Chan–Pak conjecture.

## 3. Two exact 13/26 structures, and p³−p as a torsor

In the unit-defect chart modulo 13, U(2) has order 13, and −U(2) has order 26 in SL2(F13). For the latter statement an identity power needs both exponent even and the shear entry 2k zero. Both signs yield the same M=UU^T. The off-diagonal entry distinguishes the 13 projected matrices, so the 26 signed states genuinely collapse by pairs into 13 views.

A second, independent chart uses nonzero vectors of F27 over F3: 26 nonzero vectors project to 13 antipodal pairs, the points of PG(2,3). Multiplication by the field units acts as a regular cycle of length 26 before projection and length 13 afterward. The Singer incidence model labels points and lines by Z/13, joining point x to line l when x−l∈{0,1,3,9}; the twelve ordered differences run once through the nonzero residues. This gives one line through any two points, and the 26-vertex incidence graph is 4-regular, of girth 6 and diameter 3. (A six-cycle comes from any noncollinear point triple; any nonincident point and line are joined at distance 3 via a point of that line.) It is an exact bipartite Moore-bound example, of order 2(1+3+9)=26, distinct from the diameter-two degree-57 problem. Multiplication by 3 preserves the difference set, cycling 1,3,9 and fixing 0. This realizes cubing on the cyclic group of point labels. On the original vectors Frobenius fixes the two nonzero elements of F3 and cycles the other 24 in eight triples; after projecting there is one fixed point and four triples, not the decimal attractor census.

There is a sharper exact reason p³−p belongs here. For any prime p, PGL2(F_p) acts simply transitively on F_(p³) minus F_p by fractional linear transformations. The latter set has p³−p elements and every element has degree 3. A nonidentity fractional linear map fixing one would give a nonzero quadratic (or lower degree) equation over F_p, impossible. The orders therefore agree and the action is regular. Frobenius commutes with this action and becomes right multiplication by an order-three element once a seed is chosen. At p=3, choose a root alpha of X³−X−1 (no F3 root). Then alpha³=alpha+1, so that element is exactly the unipotent translation by 1. On the four points of P¹(F3) it fixes infinity and cycles 0,1,2, giving a literal three-plus-one symmetry. The same shear matrix type that gives the 13-clock in the dual chart gives the three-clock in this Frobenius torsor. Separately |SL2(F_p)|=p³−p by choosing a nonzero first column and a second column of determinant one; equality of the group orders does not make SL2 and PGL2 the same group.

A final separation: for the parity-dual handoff the cubic change is 12d³, which is −d³ mod 13. This is a diagnostic for the moment handoff, whereas the projective order 13 and the decimal dynamics come from their own state spaces.

### The same root makes both finite-field charts explicit

With this choice of alpha, its norm is 1 (from the constant term −1) and its trace is 0. Thus alpha has order 13 and −alpha has order 26. Also Tr(1)=0 in characteristic 3 while Tr(alpha²)=2. The trace-zero line therefore consists of the four projective points represented by 1,alpha,alpha³,alpha⁹, distinct elements of the length-13 cycle. The lines Tr(alpha^(−j)x)=0 give the whole Singer incidence chart above, since equality of two such kernels would make the two trace forms scalar multiples and the trace pairing is nondegenerate. This derives the difference set {0,1,3,9} from the very same alpha that satisfies the additive shear identity alpha³=alpha+1. On the nonfixed 24-element torsor, the antipodal pairing x→−x is left multiplication by the Möbius transformation x→−x; in the S4 action this is an odd permutation (a single transposition on P¹(F3)), whereas the Frobenius right translation is a 3-cycle. So projecting pairs the two sign cosets without identifying Frobenius cycles with decimal attractors.
