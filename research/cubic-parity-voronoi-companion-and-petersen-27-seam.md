# Cubic parity, three Voronoi cells, and the hidden return at 27

Interpret the supplied rule i³=a+b i+c i² as the integral companion map T(x,y,z)=(az,x+bz,y+cz) in the coefficient basis (1,i,i²); o/e specify coefficient parities. "Preserves" below means preserving the **lattice of sites**, not necessarily acting as a Euclidean symmetry of the individual cell. The cube, rhombic dodecahedron and truncated octahedron are respectively Voronoi cells of Z³, the face-centered cubic lattice, and the body-centered cubic lattice ([standard lattice-quantization construction](https://courses.ece.ucsb.edu/ECE242/242_S11Gibson/Lattice%20Quantization.pdf#page=22)).

## The parity table comes from a covector and a line

For a modulus M put F=ker(x+y+z mod M) and B={x≡y≡z mod M}. At M=2 these are FCC and (scaled) BCC. The companion conditions are exactly
```
F stable iff a+b+c=1 mod M
B stable iff b=c=a−1 mod M.
```
Indeed the first tests the sum covector on the three columns; the second tests the image of u=(1,1,1). At M=2 the FCC words are **oee, ooo, eoe, eeo**; the BCC words are **oee, eoo**; all eight preserve the ambient cubic lattice. The shared word is uniquely oee. For M coprime to three, simultaneous preservation forces (a,b,c)≡(1,0,0). The exact representative T is the three-cycle permutation of the coordinates. A parity class need not be an orthogonal map and does not by itself preserve a Voronoi polyhedron geometrically.

## At 27 the two lattice directions both miss one three-torsion return

For M=3^k, k≥2, write d=3^(k−1). All common maps have coefficients (1+dt,dt,dt) mod M with t=0,1,2. Let C be the cyclic coordinate permutation and J the all-ones matrix. Since T=C+dt·u e₃ᵀ, the linear terms of its cube sum to dt·J, while all second-order terms vanish mod M:
```
T³ = I + dt J  mod 3^k.
```
This return fixes the sum-zero plane F and diagonal line B pointwise in the quotient (on the latter J multiplies by three). When t≠0 it is not the identity on the full module, and T has order **9**, whereas its restrictions both return after **3**. The missing map, divided by its common valuation d, is the sum residue mod 3 times the diagonal: the return factors through the order-three quotient by F+B into the order-three intersection F∩B. This is an exact shared seam, not an independent third direction. At k=3, the representative **(19,18,18)** retains oee mod 2, while mod 27 both charts miss the return I+18J. In particular the binary table cannot see the ternary lift.

## The 3+1 tournament geometry and Petersen extension

Under the isometry from the zero-sum score lattice on four vertices,
```
Φ(s)=(s₁+s₂, s₁+s₃, s₁+s₄),    s₁+s₂+s₃+s₄=0,
```
integer score differences give exactly the FCC lattice: the new coordinates sum to 2s₁ and any integer triple of even sum lifts. The three coordinates are the three unordered two-versus-two cuts with vertex 1 on the marked side. Each arc reversal changes the score by a root and maps to one of the 12 vectors ±e_i±e_j, the cuboctahedral shell in the [archived score-flip calculation](../05-knowledge/results/camion_busch_gaps_polyhedra_collatz_20261002.md). Pairing dual bases sends the dual score lattice to BCC at scale 1/2.

For an actual four-player score, s_v=d_v−3/2 is half-integral. The three cut coordinates are still integers, but now their sum is odd: these scores occupy the **other** FCC coset, while score *changes* are in the even one. More generally a four-name frame corrected by its own mean has four denominator classes. The centered degree of a tournament at odd order is integral, at even order half-integral; the four-player cut construction explains why a half-integral vector can give an integral, differently marked read.

Fixing the marked score direction s₁=0 cuts FCC by x+y+z=0, a triangular A₂ lattice with hexagonal Voronoi cells. Fixing a coordinate, for example z=0, gives the rotated square lattice x+y even. This is a literal square–triangular–hexagonal geometric dictionary on one lattice, not an assertion that these tiles themselves are Platonic solids.

Add a fifth vertex and take the disjointness graph of the two-sets. This is Petersen. The four two-sets containing the fifth vertex form an independent marked layer. The six two-sets not containing it form **three matching edges**, precisely the three cut coordinates above: each edge pairs the complementary halves of a two-versus-two partition. At each cut, its two endpoints attach in Petersen to the two marked vertices named by the opposite half. Thus the three cut axes and four named vertices reconstruct the entire Petersen graph, not merely its degree sequence. The [second Berggren orientation model](../05-knowledge/results/second_orientation_petersen_65_20261209/README.md) is a different realization of the same graph; neither realizes a new Fermat factor by itself.

## Square-sum parity check

In the [named square-sum path bank](../05-knowledge/results/square_sum_ports_20261023/README.md), only edges with an odd square sum switch parity, so their number modulo two records whether the two endpoints have opposite parity. The actual paths up to reversal give:
```
n    endpoints                 odd-square switches
15   (8,9)                     7
16   (8,16)                    8
17   (16,17)                   9
23   (2,18),(9,18),(18,22)       12,13,12
```
This is a separate two-state return: endpoint parity loses the number of paired crossings. Likewise the FCC or BCC period alone loses the common rank-one return. The underlying lattices, paths, and graph lifts are distinct, but the same rule is useful in each: retain the named switch data before reading its parity.

All the square-sum numbers in the table can be reproduced by recursively extending each endpoint through unused neighbors j with i+j square, then counting a completed path only when its first endpoint is smaller than its last.
