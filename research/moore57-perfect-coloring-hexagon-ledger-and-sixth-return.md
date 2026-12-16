# The perfect Moore-57 coloring has a two-parameter hexagon ledger

Continue the [pentagon ledger and paired induced spectra](https://github.com/eliottcassidy2000/math/blob/d26e0e4fbad2e05b6a97ba48f641859f459fb1b0/research/moore57-perfect-coloring-pentagon-ledger-and-spectral-pairing.md). Assume a hypothetical Moore-57 graph with the specified perfect coloring of sizes 1650 and 1600, induced degrees 25 and 24. Write H for the number of pentagons in the larger color and R,S for the hexagon counts in the two colors. Then
```
R−S = 7,823,200 − 5H.
```
All thirteen dihedral types of hexagons depend only on H and R. This is a genuine sixth-return test for a candidate equality coloring; it does not bound H alone or rule out the coloring.

## A unique extension of a four-edge path

Every nonbacktracking four-edge path in this graph is simple, since the girth is five. If the endpoints are adjacent, it closes a pentagon. If they are nonadjacent, their unique common neighbor closes a hexagon; it cannot be interior to the path, since such a connection would make a triangle or four-cycle. Write L_k(w) for the directed, based k-cycle count for the particular color word w. For any five-bit word w,
```
L₆(w0)+L₆(w1) = paths₄(w) − L₅(w).
```
The path count is obtained by the quotient row sums, subtracting a single neighbor whenever an extension would immediately backtrack. Rotate a word to place a chosen 1 at the optional position and replace it by 0, changing the sign of its unknown count. Starting from L₆(000000)=12R gives the table. Columns a,b,c mean L₆(w)=a+bH+cR. To get the unbased unoriented cycle count multiply by the orbit size and divide by 12.

| Representative | Orbit size | a | b | c |
|---|---:|---:|---:|---:|
| 000000 | 1 | 0 | 0 | 12 |
| 000001 | 6 | 570240000 | -10 | -12 |
| 000011 | 6 | 166320000 | 20 | 12 |
| 000101 | 6 | 419760000 | 20 | 12 |
| 000111 | 6 | 586080000 | -30 | -12 |
| 001001 | 3 | 462000000 | 20 | 12 |
| 001011 | 12 | 871200000 | -30 | -12 |
| 001111 | 6 | 118800000 | 40 | 12 |
| 010101 | 2 | 1237843200 | -30 | -12 |
| 010111 | 6 | 351964800 | 40 | 12 |
| 011011 | 3 | 391248000 | 40 | 12 |
| 011111 | 6 | 546163200 | -50 | -12 |
| 111111 | 1 | -93878400 | 60 | 12 |

In particular L₆(111111)/12 = R+5H−7,823,200. The coefficient relating R and S also comes from adjacency rather than path completion, as follows.

## Independent centered sixth-return check

After deleting constants and the forced 130 and 80 copies of eigenvalue 7, the paired nonconstant eigenvalues agree under x↦−1−x. Thus for the two induced adjacencies,
```
tr(2A₀+I)^6 − tr(2A₁+I)^6 = 51^6−49^6+50·15^6.
```
All traces through four come from degree and girth; trace five is ten times the pentagon count. In a d-regular graph of girth at least five the length-six noncycle returns have only backtracks and number 5d³−6d²+2d per initial vertex (the five Dyck walk types). A simple hexagon adds twelve returns. Substitution in the centered sixth trace gives the same difference R−S, with no unknown lower moments.

For replay, initialize the constants by L₅(00000)=10H, L₆(000000)=12R. For a word having a 1, rotate after that position to get the shortened word w, and use L₅(w1)=paths₃(w)−L₅(w0) or L₆(w1)=paths₄(w)−L₅(w)−L₆(w0), respectively. The path recurrence multiplies n_(w₀) by Q_(wᵢ₋₁,wᵢ) minus [wᵢ=wᵢ₋₂] for i≥2. This ties an integer cycle ledger to the folded spectral test while keeping the named color types. All results are conditional on the graph and the coloring.
