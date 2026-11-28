# The 1024 carry gives a five-tetrahedral unit move

2026-11-28. The earlier [Collatz radix identity](../decimal_1024_extensions_20261116/EXACT.md) writes the arrow \(3\mapsto10\) as \(2^{10}=10^3+3\cdot2^3\). The same identity gives a signed tetrahedral replacement, which extends to an explicit two-parameter family of consecutive sums of five positive tetrahedral numbers. **Eleven members** match literal one-arc Chan–Pak pairs in the inherited short-guard chart through lower height \(366251535277\). Neither Pollock nor Chan–Pak is settled.

## 1. The mechanism is equal linear and cubic moments, not just a shared 3

Divide the decimal identity by \(2^3\). Since \(128=4^3+4^3\), it becomes \(4^3+4^3+(-5)^3=3\). The *linear* sum \(4+4-5\) is also 3. Thus \((4,4,-5)\) and \((1,1,1)\) have equal linear and cubic moments and quadratic moments 57 and 3. If \(F(x)=(x^3-x)/6=\binom{x+1}{3}\), the signed tetrahedral identity at zero is \(2F(4)=F(5)\); under translation it has the exact shear
\[
F(t+4)+F(t+4)+F(t-5)-3F(t+1)=27t.
\]
The initial signed tuple is not itself a positive Pollock tuple. The two moment equalities ensure that the translation of the difference has only the linear term, and large translation makes every coordinate positive.

Indeed these are the only unordered integer triples with sum 3 and cube sum 3. The pair sums have sum 6 and product 8, by \(s^3-\sum_i x_i^3=3(x+y)(y+z)(z+x)\). The only all-positive factor triple with these data is \((2,2,2)\). For two negative factors of magnitudes \(a,b\), the product is \(ab(6+a+b)=8\), forcing \(a=b=1\); the pair sums are \((8,-1,-1)\). Inverting gives precisely the two triples. This is the moment fiber selected by the decimal identity.

The attached [Alpöge–Bhargava–Shnidman paper](https://arxiv.org/abs/2210.10730) uses binary cubic orbits, local conditions and Selmer group averages to prove positive proportions of both solvable and nonsolvable rational two-cube targets. It concerns \(x^3+y^3=N\) over \(\mathbb Q\), not five nonnegative tetrahedral coordinates. The useful shared idea is to keep the invariant fiber **and** its actual lifts. Here we use an elementary integer moment fiber and an explicit exact lift; the rank statistics are not a counting theorem for Pollock representations or for tournament heights.

## 2. Two mirror operations make a square, and the fifth index pays it

The inherited [parity cube](../pollock_chanpak_literal_parity_cube_20261126/README.md) takes \((c-1,c+1,c+1,c+1)\) to \((c+2,c,c,c)\), preserving the linear and quadratic moments and increasing their \(F\)-sum by 1. For repeated index \(x\), the two reflected replacements by \(x+d,x+d,x-2d\) and \(x-d,x-d,x+2d\) add \(3xd^2-d^3\) and \(3xd^2+d^3\), respectively. This follows by expanding \(F\); the offset sum is zero and the quadratic increment is \(6d^2\) for either replacement. The decimal template is \(d=3\) on \(x=t+1\).

Use the second replacement on the lower triple based at \(x=c+1\), and the first on the upper triple based at \(x=c\). This changes the gap by \(-d^2(2d+3)\). A motion of the fifth index by two contributes \(F(z+2)-F(z)=(z+1)^2\). Thus the original unit change is restored **if and only if** \(2d+3\) is a square and \(z+1=d\sqrt{2d+3}\), for positive \(d,z\). The rational square test here is an integer square test since a rational square root of an integer is integral. Put \(r\ge3\) odd, \(d=(r^2-3)/2\), \(z=dr-1\), and \(c\ge2d+2\). We have proved the exact positive five-index move
\[
(c-1,c+1-d,c+1-d,c+1+2d,z)
\ \longrightarrow\
(c+2,c+d,c+d,c-2d,z+2).
\]
All indices are at least 2. The first four still have equal linear and quadratic moments but do not provide a unit move on their own. This is a way around the **fixed fifth index** restriction of the earlier four-active Walsh chart, not a counterexample to its rigidity theorem. At \(r=3,d=3\) the fifth index moves \(8\mapsto10\), with exact cost \(F(10)-F(8)=81=27+54\). Here 8 is the cube scale \(2^3\) in the original identity and 10 is its Collatz destination from 3; the fifth-index move is not itself an arrow \(8\mapsto10\) of the Collatz map.

The structured family is sparse on its own. Through \(H=1+2\sum F\le X\), positivity forces \(c=O(X^{1/3})\) and \(r=O(X^{1/9})\) by the fifth entry, so there are \(O(X^{4/9})\) parameter pairs. The win is an exact template and a direct intersection test, not a density estimate toward proving Pollock.

## 3. Eleven absolute matches with literal one-arc tournament pairs

Use the [existing short-guard height](../pollock_chanpak_first_non_cubic_overlaps_20261127/README.md):
\[
H(v)=1662v-58q(v)+427,\quad
q(2v)=q(v),\quad q(2v+1)=q(v)+\lceil v/2\rceil .
\]
The binary word of \(v\) begins 1010. The six-site masks are 177 and 181, differing in one arc. The two Pollock sums \(N,N+1\) match the two tournament counts \(2N+1,2N+3\). The scan exhausts this parameter family and this tournament chart only, through the indicated **lower** height cutoff. There are 75,743 parameter pairs to try; the bound \(q(v)\le v\) gives \(v\le228336368\), and traversing the subtree of prefix 1010 implements the recurrence exactly.

| \(r\) | \(c\) | \(v\) | Lower \(H\) |
|---:|---:|---:|---:|
| 9 | 939 | 684494 | 1128669267 |
| 13 | 1444 | 2743267 | 4497202331 |
| 3 | 2983 | 21637255 | 35409427341 |
| 21 | 1430 | 22459879 | 36738866543 |
| 23 | 949 | 45709694 | 75313869241 |
| 23 | 1144 | 45941704 | 76252311941 |
| 23 | 3614 | 84510439 | 138241235041 |
| 19 | 4687 | 91860478 | 151343161501 |
| 17 | 5886 | 169373067 | 277474350479 |
| 9 | 5943 | 171290383 | 280009038555 |
| 23 | 5461 | 178654893 | 293252424057 |

The first match uses the explicit five-index lists \((938,901,901,1018,350)\) and \((941,978,978,861,352)\) and a 30-vertex pair. The original \(r=3\) template gives the third match, on 35 vertices.

The independent path counter from the earlier replay can be sped up at large orders. Split at the apex; write \(j\) for the first prefix vertex after the apex and \(i\) for the last before it. Once these extrema are fixed, each intermediate prefix position between \(j\) and \(i\) may be on either side, giving \(2^{i-j-1}\) choices for \(i>j\). For \(i=j-1\) there is one choice, and no other \(i<j\) is possible (use \(i=-1\) for the empty pre-apex prefix). Also handle the all-pre-apex prefix separately. The guard DP then only depends on the same endpoint flags, with no use of the scalar \(q(v)\) formula. This certifies both literal counts independently for all eleven witnesses.

Run g++ -O3 -std=c++17 scan.cpp -o /tmp/pollock-scan and /tmp/pollock-scan for the exhaustive finite intersection. Run node path-replay.js to check both tetrahedral sums and both actual counts of each row.
