# Five marked triangles repair the full icosahedral Gram report

The [Petersen quotient certificate](https://github.com/eliottcassidy2000/math/blob/347ac1e9ffbcff780c408925eda04d87334f29f6/research/petersen-pentagon-xor-platonic-dual.md) gives the six-label hemi-icosahedron. This note retains the orientation double cover, i.e. the ordinary icosahedron. The relevant number of supplementary face readings becomes four at the residue-field level, but five over the integers.

## Full sphere

Use labels 0,1, then u_i=2+i and l_i=7+i for i mod 5. For each i=0,...,4 append these four faces in order:
`(0,u_i,u_{i+1}), (1,l_i,l_{i+1}), (u_i,u_{i+1},l_i), (u_i,l_{i-1},l_i)`.
Let F be their 20x12 unsigned incidence matrix and G=F^t F=5I+2A, with A the adjacency matrix of the icosahedron. The cube/tetrahedral XOR lesson holds exactly: G=I mod 2.

The integral row lattice of F is precisely L={v in Z^12 : sum v_i=0 mod 3}. Every face has sum three. Subtracting the faces across a shared edge gives a difference of their opposite vertices; these differences generate the whole zero-sum lattice, because the opposite-vertex graph contains the spanning tree
`07,08,09,0-10,0-11,76,74,82,85,93,61`.
Adjoining any one face generates L. This is the full ternary defect, unchanged from the quotient. It is not just a rank statement in one residue field.

## Four versus five, and the divided read

Number G rows 0,...,11. If the four faces with indices 0,1,2,3 are appended as rows 12,...,15, the mixed report recovers exactly the direct face readings over every prime field. At p=3, G has rank 7, direct rank is 11, and the selected four repair all four missing directions. At p=5, those ranks are 8 and 12, and the very same four repair all four missing directions. At other primes G is invertible: det G=455625=3^6*5^4.

Yet *no* four extra integer rows from L can repair G over the integers: the finite group L/row(G) has order 3^5*5^4 and its quotient mod 3 has dimension five. In particular row(G) has a five-dimensional cokernel in L/3L. Concretely use coordinates (v_0,...,v_10,sum(v)/3), which give an integral isomorphism L→Z^12. Reduction of the G rows in these coordinates has rank seven; hence the dimension of L/3L modulo G is five. The plain vanishing-mod-3 relation is precisely what the divided sum keeps.

Adding face 5 as a fifth marked row repairs every integral defect. Here are reproducible determinant certificates for the 17x12 mixed row matrix. Row indices and determinants:
```
0 1 2 3 4 5 6 7 8 9 10 11     455625
0 1 2 3 4 5 6 12 13 14 15 16    -240
0 1 2 3 4 5 7 8 12 13 14 15      864
```
Their gcd is 3; all rows belong to L, which already has index 3. For the four-face claim, an 11x11 minor mod 3 has determinant -160 (rows 0,1,4,5,2,3,6,12,14,13,15; first 11 columns). The 864 certificate is already present with four appended faces. Ranks of G mod 3,5 follow by row reduction of the given face list. Thus depth-one recovery and genuine integral recovery have provably different sharp costs.

The synthesis with the prior divided overlap trace is literal: do arithmetic in the target lattice before reducing, and keep the divided coordinate only at the exceptional prime. No consequence for Fermat-prime finiteness or a global arithmetic comparison follows.
