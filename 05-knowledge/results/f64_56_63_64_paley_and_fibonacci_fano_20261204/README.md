# 56, 63, 64: one square, two Paley tournaments, four Fibonacci addresses

## The AM–GM and triangle calculations

(7+9)/2=8, 7·9=63 and 8²=64. The unit gap is the identity ((7+9)/2)²−7·9=((9−7)/2)². On an 8×8 board with both axes labelled by the same eight states, delete the diagonal to get 56=7·8; delete just the origin to get 63. This explains why 56 and 63 are different deletions. Literally make a triangle with sides 7,8,9. Its semiperimeter is 12 and its three tangent lengths are 5,4,3, so its Heron area is 12√5 and its inradius is √5. The angle opposite 8 has cosine (49+81−64)/(2·7·9)=11/21. This is a geometric occurrence of 5,11,21, not a consequence for tournament path counts.

## Upgrade the inherited three 21-packets to exact directed graphs

The [prior F64 and 63 crossing work](../chanpak_63_octonion_and_transitive_port_barrier_20261202/README.md) split F64* into three cosets of a group of order 21 and compared their cardinalities with the 7–21–63 clock. What follows identifies each coset as a relation on a shared 8×8 board.

Let ζ be a nontrivial cube root of unity in F4⊂F64, and write z=xζ+yζ², x,y∈F8. It is a basis over F8 since ζ∉F8 and ζ+ζ²=1. Interpret (x,y) as a directed slot, including loops. The nine F8-lines divide the 63 nonzero slots into nine heptads. The color C(x,y)=z^21 divides these further into three packets of 21, because the map on F64* has image {1,ζ,ζ²} and kernel size 21. Color 1 consists exactly of the three heptads on x=0, y=0 and x=y. Origin is separate. Thus
    64 = 1 origin + 7 nonzero loops + 14 star arcs + 21 arcs + 21 reverse arcs.
After deleting all loops the 56 slots have a literal graph decomposition.

Swapping x,y applies z↦z^8, hence inverts C. For distinct x,y≠0, exactly one orientation has color ζ. This makes a tournament on F8*. Multiplying both coordinates by a nonzero scalar of F8 leaves the color unchanged. Squaring both coordinates applies z↦z^16, so it also leaves the color unchanged (16≡1 mod 3). Identify F8* with Z/7 by a primitive generator. Squaring is then doubling the exponent, and its two orbits on nonzero differences are {1,2,4} and {3,5,6}. Therefore the two colors are precisely the two converse Paley tournaments. In the replay F8=F2[g]/(g³+g+1), color ζ² gives exponent steps 1,2,4 and ζ gives 3,5,6. No assertion about a physical Moore attachment graph or a Hamiltonian count of 21 follows from an arc count.

In particular, each of the six non-star heptads is a directed Hamiltonian 7-cycle as a set of arcs: fixing a nonzero slope y/x≠1 means exponent translation by a nonzero step. The remaining two off-diagonal heptads are the out-star and in-star at zero. This also gives a concrete test board for the [old (8P−I)/63 operator](../moore_berggren_fusion_frames_63_20261202/README.md). On any one step heptad P is a cyclic shift, so its seven singular values before division by 63 are |8e^(2πij/7)−1|. The triangle inequalities give endpoints 7 and 9 (9 not attained); the squared arithmetic mean is 65, and the geometric mean of the magnitudes is (8^7−1)^(1/7)<8. On the zero-sum modes the minimum is strictly above 7 and the product is (8^7−1)/7=299593. This computation uses this P and does not assume all 56-slot Moore returns have that form.

## Four triangular–Fibonacci values, three Fano affine charts and one failed chart

[Luo Ming's theorem](https://fq.math.ca/Scanned/27-2/ming.pdf#page=1) gives the four distinct positive triangular–Fibonacci values 1,3,21,55, with triangular ranks 1,2,6,10. Their residues mod 8 are 1,3,5,7, so the two quadratic character bits u=(n−1)/2 mod 2 and v=(n²−1)/8 mod 2 give a bijection to F2². These are evaluations on the odd Fibonacci values as addresses; for Collatz itself the address is 2x−ε.

Put P={2,3,5,7}, U={1,3,7,9}, Q={4,5,3,9}. The prior [creation/Fano work](../creation_fano_20260925.md) gives the membership cube in which the seven labels have coordinates
    1=010, 2=100, 3=111, 4=001, 5=101, 7=110, 9=011.
Hence the three sets are exactly the affine planes of points with the first, second or third coordinate fixed to 1. Insert the character bits into those planes by (1,u,v), (u,1,v), (u,v,1):
    number   bits   P   U   Q
       1      00    2   1   4
       3      11    3   3   3
      21      01    5   9   9
      55      10    7   7   5
These affine charts preserve the three parallel pairings on a four-point set, which are the K4 opposite-edge matchings. They do not determine arrow directions, and the charts depend on the fixed order of the two character coordinates.

The fourth set R={9,4,2,5} has nonzero XOR (011, the label 9), so it cannot be the image of the four character states under an injective affine map. In fact {2,4,5} is one Fano line and 9 is an external point. This cleanly distinguishes the 3 quadrangles from a line-plus-point pattern, even though all four sets have size 4. Nor should the table be read as reduction of all target integer labels mod 8: in U, 1 and 9 already collide mod 8. What transports is the labelled affine geometry, not the integer values.
