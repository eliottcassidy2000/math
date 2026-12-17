# The equal-stride omission law from one honeycomb zigzag

This proves the [equal-stride result](https://github.com/eliottcassidy2000/math/blob/f1629e41d4e550841c508bcb5daade306e475076/research/paley-seven-noise-gluing-affine-orbit-and-three-cycle-law.md) without enumerating read banks. Use the [Paley triangular torus](https://github.com/eliottcassidy2000/math/blob/c90123fb7c75ec8fd8d5b587148c28de41e372c6/research/first-42-three-flat-tiling-quotients-and-Paley-flags.md), with e₁,e₂ at 60°, residue a+3b, and a deck lattice similar to the triangular lattice at scale √7.

## Essential hexagons are one affine orbit

Let A_x be the triangle (x,x+e₁,x+e₂), B_x the triangle (x+e₁,x+e₂,x+e₁+e₂). The dual honeycomb neighbors of A_x are B_(x−u) for u=0,e₁,e₂. A two-edge move is x→x−u+v, with u,v in that same triple. For an essential dual hexagon the net translation of three such pairs is a nonzero deck vector of length at most 3. The only possibilities are the six shortest deck vectors (squared lengths in the deck lattice are 7 times triangular norm values). Rotate so the vector is −3e₁+e₂.

Every one of the three two-edge moves must have first coordinate −1, so u=e₁ every time, with v=0 twice and v=e₂ once. Thus the word is forced up to cyclic rotation, and its unique exceptional position marks a starting A-face. Starting at A₀ with the exceptional pair gives the six crossed primal edges
```
03, 23, 25, 24, 14, 13.
```
All six faces visited are distinct: the A anchors are 0,2,1 and the B anchors are −1,1,0 modulo 7, separately. Translations supply seven hexagons per direction up to reversal, and rotation gives three unoriented directions. This is both a count (21) and a short structural construction.

## Two unread edges

The dual is bipartite and has girth six; an essential cycle longer than six has length at least eight, so two omissions do not lower its observed weight below five. By the [weighted winding distance](https://github.com/eliottcassidy2000/math/blob/e0705d8b6ee8c034606aa6cffe588f5f9c103ed1/research/paley-seven-sparse-physical-edge-sharp-period-noise-banks.md), a pair is safe at distance five exactly when it lies in no essential hexagon. Normalize one edge to 01 by an affine map. There are only six hexagons through 01: take the single zigzag above and affinely send each of its six edges to 01. Accounting for the two possible endpoint orders gives the following distinct sets, whose union omits exactly 06 and 12 among the other edges:
```
01 02 03 15 16 26
01 03 05 23 25 45
01 13 15 34 36 56
01 03 15 23 35 56
01 05 13 14 24 45
01 04 05 13 34 46
```

Hence 01 can be paired only with 06 or 12, exactly the two equal-stride extensions, one at each end. Unnormalizing gives {b−a,b} and {b,b+a}. Every fixed nonzero stride up to sign gives a seven-cycle on the corresponding edge names, so there are three disjoint seven-cycles of valid omissions. The rule comes from the shortest deck vectors and an ordered lifting constraint, not the extrema of the bank census.
