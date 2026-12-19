# Cyclic sheet tournaments at twice an odd prime: only two skew ranks

The [dyadic rank spectrum](./hardy-frobenius-orbit-tournament-dyadic-rank-spectrum.md) has independently switchable Fourier layers. A packet of size 2p for an odd prime p behaves differently: **only ranks p−1 and 2p−2 are possible**, rather than all even ranks between them. For p=3 only rank p−1 occurs. Here the only ties are antipodal; ranks are over characteristic zero.

More generally for odd m, identify Z/(2m) with C₂×C_m. Translation-invariance means the skew matrix is specified by its row function f(ε,j). Antisymmetry in the second coordinate is f(ε,−j)=−f(ε,j), because the first coordinate is its own negative. The two values at j=0 are zero: diagonal at ε=0 and antipodal tie at ε=1. For j≠0 each f(ε,j) is +1 or −1.

Split the Fourier modes by the two characters on C₂. Their skew row functions on C_m are
```
u(j) = (f(0,j)+f(1,j))/2,
v(j) = (f(0,j)−f(1,j))/2.
```
They have complementary support on the nonzero difference pairs {j,−j}. At each such pair choose which row gets the nonzero value and choose its sign. Conversely every such choice is allowed and reconstructs f. The two block operators carry an irrelevant factor 2, so the rank of the original matrix is the sum of their two skew ranks. This reduces twice-odd composite packets to two complementary sparse cyclic sign rows.

When m=p is prime, each row has zero constant Fourier mode. If a row is nonzero, it cannot vanish at any nonzero-frequency mode: its polynomial of degree at most p−1 would then be a rational multiple of 1+X+⋯+X^(p−1), whose coefficient sum can vanish only for the zero multiple. Hence each block has rank either 0 or p−1. They cannot both be zero. For a fixed labeled cyclic order there are 2^(p−1) orientations in total and 2^((p+1)/2) of rank p−1 (send every difference pair to the same block, then sign it independently). All remaining orientations have rank 2p−2.

| Sheets | Possible rank | Number of labeled cyclic rows |
|---|---|---|
| 6 | 2 | 4 |
| 10 | 4, 8 | 8, 8 |
| 14 | 6, 12 | 16, 48 |
| 22 | 10, 20 | 64, 960 |

The table counts labeled rows, not isomorphism classes. This describes graph data of the [Frobenius sheet packet](./absolute-shtuka-return-eigenorbit-packets-spectral-repair.md), not the underlying descended lattice or the integral repair index. For a truly odd tournament packet, the full skew rank n−1 does not even require cyclic symmetry: modulo 2 any tournament skew matrix reduces to J+I with a one-dimensional kernel, and odd skew matrices over characteristic zero have determinant zero.
