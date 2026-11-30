# The 1024-cell fringe: Latin trades that survive reciprocal probes

**Proved:** the identity \(105^2-10^4-1=1024\) can be made into an exact Latin-square completion problem. On a specific labelled order-105 product square, freeze the \(100\times100\) core and one corner cell. Forty of the small blocks can then be changed independently. Simultaneous forward and inverse-row probes reduce each block's freedom to a translation, and full associative coherence kills even those translations. This models the difference between testing single Latin rows and jointly testing their transports; it is not a construction of a Moore graph.

This uses the [105 atlas](../105_research_atlas_20261018f.md), the [nested CRT coordinates](../digit_125_nested_105_20261018q.md), the [eight-sheet obstruction](../cusp105_cube_moore57_eight_sheet_20261130/README.md) and the [reciprocal sheet seam](../moore_latin_chart_seams_and_repair_distance_20261128/README.md). The arithmetic split can also be read as
\[
 (105-100)(105+100)-1=5(205)-1
 =2\cdot100\cdot5+(5^2-1)=10^3+3\cdot2^3=2^{10}.
\]
Here \(3\cdot2^3=24\) is literally the unpinned \(5\times5\) corner, not a 24-dimensional register. The other 1000 cells are two reciprocal flanks. The number 1024 is a number of cells, not a number of independently editable bits.

## 1. Make the arithmetic into a completion space

Use row, column and symbol alphabets \(\mathbb Z/21\times\mathbb F_5\). The reference square is \(((i,x),(j,y))\mapsto(i+j,x+y)\). Take the first block row and first block column at \(i=0\) or \(j=0\). Freeze all cells with \(i,j\ne0\), and pin the cell \(((0,0),(0,0))\) to \((0,0)\).

For an outside column \((j,y)\) with \(j\ne0\), the frozen rows already use every symbol except the five with quotient coordinate \(j\). Its fringe-side block must therefore use those five symbols. The symmetric argument on every outside row forces the other flank to use its corresponding coset, and the corner must use the zero coset. Consequently the 1024 cells are partitioned into 40 independent unrestricted Latin squares of order 5 and one Latin square of order 5 pinned at a cell. Each small row and column sees disjoint symbol cosets in different blocks, so this constraint is also sufficient. With \(L_5=161280\) there are
\[
 L_5^{41}/5
\]
labelled completions. The replay enumerates \(L_5\); see also [McKay and Wanless](https://users.monash.edu.au/~iwanless/papers/LS11AC.pdf). Though the core is a square array, it is not a Latin subsquare: exactly 500 of those frozen cells have quotient symbol zero, five in each of the 100 rows and columns, from pairs \(i+j=0\).

## 2. Read it forward and backward

Test orthogonality of the varying square \(L\) with each fixed companion \(M_t\) defined by \((i+2j,x+ty)\), \(t=2,3,4\). Orthogonality tests \(L\) separately against each \(M_t\), not the companions against each other. The two output quotient coordinates \((i+j,i+2j)\) recover \((i,j)\), so this exactly factors into the small tests that each block be orthogonal to \(x+ty\). If two cells carry the same varying symbol, their difference cannot be in a row or column direction or in any of the three probed directions. Only the direction \(x+y=\text{constant}\) remains. Thus each block must be
\[
 L_{ij}(x,y)=h_{ij}(x+y)
\]
with \(h_{ij}\) a permutation of the five symbols. This leaves \(120^{41}/5\) completions.

Two forward probes, \(t=2,3\), leave just two directions. A set with every pairwise difference on one of two directions must be collinear: three noncollinear points would give three distinct directions. Its five sites form an entire line, and lines of different directions intersect and cannot carry distinct symbols on their whole lines. Thus each such square is a symbol permutation of \(x+y\) or \(x+4y\). The replay gives the intermediate inventories below, including an exact finite result for the first probe. Minimum distance is the number of changed cells in a single nontrivial, unpinned block relative to \(x+y\).

| Number of forward probes | Unpinned small completions | Pinned corner completions | Minimum changed cells in a block |
|---:|---:|---:|---:|
| 0 | 161280 | 32256 | 8 |
| 1 | 360 | 72 | 10 |
| 2 | 240 | 48 | 10 |
| 3 | 120 | 24 | 10 |

Now insist on compatible tests from the other side of the same physical contacts. Define \(R\) by **inverting all rows** of \(L\); in the block with row quotient \(i\) and symbol quotient \(k=i+j\), its sheet entry is \(h_{ij}^{-1}(z)-x\). It is a Latin square (the cells are the same triples in the order row, symbol, column). Use reverse companions with outputs \((k+i,z+tx)\), \(t=1,2,3\). The companion quotient and reverse quotient \(k-i\) jointly recover \(k,i\) since 2 is a unit mod 21. The direction argument therefore requests reverse blocks of the form \(g(z-x)\). At \(x=0\) this forces \(g=h^{-1}\); at general \(x\) it forces \(h^{-1}(z-x)=h^{-1}(z)-x\). In other words:
\[
 L_{ij}(x,y)=x+y+c_{ij}.
\]
There are exactly **\(5^{40}\)** jointly probed completions: the pinned corner has \(c_{00}=0\) and the other forty shifts are arbitrary. An altered block now moves all 25 entries, not just a pair of slots. The distance enumerator relative to the reference square is \((1+4u^{25})^{40}\). This reconstruction retains a forward row and an actual inverse row, not an abstract transpose of colors.

## 3. What a third composition can see, and where this applies to Moore

The reciprocal-probed completions are operations \((i,x)*(j,y)=(i+j,x+y+c(i,j))\). A triple composition is associative exactly if
\[
 c(i,j)+c(i+j,k)=c(j,k)+c(i,j+k).
\]
Since the core has \(c(i,j)=0\) for \(i,j\ne0\), take \(j=-i\ne0,\ k\ne0,\ j+k\ne0\) to get \(c(0,k)=0\); use \(k=-j\ne0,\ i\ne0,\ i+j\ne0\) to get \(c(i,0)=0\). The pin already fixed \(c(0,0)\). Thus associativity forces the original square. This is an exact illustration of how individually valid reciprocal rows can leave many trades invisible until a three-term composition probe. Associativity is **not** the Moore pair-composition test.

The directional proof generalizes to a sheet field \(\mathbb F_q\) over an odd cyclic quotient: the \(q-2\) admissible forward pencils and \(q-2\) reverse pencils force exactly the sheet translations, block by block. In particular on \(56=7\cdot8\) the same template uses \(\mathbb F_8\) and six probes in each direction. Every surviving physical matching then commutes with the common additive sheet translations, regardless of its chosen phase. If imposed on an entire normalized Moore root chart this stays inside the already excluded eight-sheet model: the nontrivial character blocks have zero trace and dimension \(57\cdot7=399\), incompatible with a spectrum consisting only of \(7,-8\). Thus moving phases alone cannot repair such a chart. At least one strip must escape this common translation symmetry, while still meeting the exact reciprocal and pair-composition tests. No claim is made that arbitrary Moore charts have product coordinates or that the order-105 probes are required by the graph.

Run node verify.js for the exhaustive order-5 inventory, the row-inverse translation filter, and a full order-105 forward/reverse example with nonzero independent shifts.
