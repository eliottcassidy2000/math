# Three more contacts at each unfinished site of the Petersen packet

**FINITE-EXACT.** There is a 650-site graph of girth five with 5,135 edges on the ten prescribed Petersen addresses, keeping all 4,550 edges of the inherited construction. Its four previously complete addresses still have degree 17. Every site in the other six addresses now has degree 15. Each of the three previously empty address pairs carries a 3-regular bipartite graph. This fills 585 of their 975 prescribed edges. [Earlier quotient and 4,550-edge packet](../moore57_petersen_packet_tournament50_20261130/README.md) · [Exact constructor and replay](panel.py)

Number the ten two-subsets of \(\{0,1,2,3,4\}\) lexicographically and put \(x\in\mathbb Z/65\) at each address. Keep the old internal pentagons and all twelve completed interfaces. Write \((i,j)\) for each of the three remaining address pairs and let \((a,b)\) be its pair of multipliers.

| \((i,j)\) | \((a,b)\) |
|---|---|
| \((4,9)\) | \((4,11)\) |
| \((5,8)\) | \((4,11)\) |
| \((6,7)\) | \((1,1)\) |

For each of the following seed pairs and each \(0\le k<13\), join \((i,a(x+5k))\) to \((j,b(y+5k))\).

```
(0,50) (4,59) (2,42) (0,58) (1,17) (1,1) (4,32) (2,13)
(3,29) (2,60) (3,41) (3,11) (0,38) (1,9) (4,5)
```

Each coordinate of the 15 seeds uses every residue modulo five three times. Their distinct residue-pair and difference records give 15 distinct orbits of size 13. The resulting degrees on both shores are exactly three. The multipliers transport the allowed same-fiber differences of the third interface to those of the first two and preserve the internal pentagon step 26 up to sign. The verifier separately checks all 210,925 unordered pairs of actual graph vertices. Its tested inequality \(1_{uv\in E}+|N(u)\cap N(v)|\le1\) excludes every triangle and square. The old pentagons witness girth exactly five. This construction uses a subgroup of order 13 on each individual seam; a joint translation on the whole packet is a separate compatibility requirement.

**FINITE-EXACT boundary.** Every one of the 12,090 unused site pairs on these three seams already has distance at most three. Adding even one edge there creates a triangle or a square. Extending this particular graph toward degree 17 therefore requires replacing existing contacts. This is inclusion-maximality inside the prescribed packet, with no assertion that 5,135 is the largest attainable number of edges.

## Why the two coordinate scales matter

A more uniform construction puts just two matchings \(y=2x+s\) on each empty pair, with offsets \(s\in\{0,2\},\{0,2\},\{0,11\}\), respectively. This gives 4,940 edges and degrees 14 and 17. It, too, has no permissible single extra edge on the prescribed seams. In the old core a whole union of common-slope affine matchings \(y=ax+s\), with \(a\) a unit, cannot have three offsets on any one of these three interfaces. The new cubic construction replaces the 65-element translation orbits with 13-element orbits.

For the finite common-slope test let \(M_i\) be the ten available unsigned differences at the unfinished address \(i\), after removing the internal differences \(26,2\cdot26\) and the differences of its already supplied five-point neighborhoods. Normalize one offset to zero by translating its coordinate. If \(D\) is the remaining list of offsets including zero, its unsigned pair differences must be unique and must lie in \(M_j\cap aM_i\). The two-contact square with one internal edge in each address excludes the differences \(26\pm26a\), including zero, up to sign. The verifier finds 160 surviving normalized slope/pair candidates and zero triples for each interface. Any longer list would contain a triple. The successful cubic seam patterns are finite nonuniform completions of three of the five required incident contacts.

There is also an obstruction independent of cyclic coordinates. In *any* full lift of the inherited quotient, chart a 65-site address \(X\) arbitrarily as \([5]\times[13]\). Its three Petersen-neighbor addresses supply 195 five-element neighborhoods in \(X\). Two distinct neighborhoods meet in at most one site, since two common sites form a square. At most three five-sets can fit in a single 13-site row because four have union at least \(4\cdot5-\binom42=14\). At most one can fit in a five-site column. Thus **at least 167 of the 195 neighborhoods vary in both coordinates**. For one completed 65-by-65 interface alone, the same proof gives at least 37 out of 65 on either shore. The 195 blocks also cover 1,950 distinct unordered pairs. At most \(5\binom{13}2+13\binom52=520\) of those agree in either coordinate, so at least 1,430 pairs differ in both.

In particular a full regular interface cannot be the tensor product of regular bipartite interfaces on 5 and 13 labels. The degrees would multiply to the prime five, so one factor would be a matching and every neighborhood would stay in one row or column. The product is effective for naming the sites and for constructing subsets of contacts. The constraints above concern the actual site edges. The full packet and the 3,250-site graph remain open.
