# A rational candidate for the ordinary Collatz section maximum

The maximizing affine orbits at widths 9 through 13 all contain the restriction of **one rational 2-adic input map**,
$$
                     G(x)=(x-2)/9.
$$
Precomposing with binary complement gives the same section energy using $-(x+3)/9$. The positive representative has $9a=1$, $9b=-2$; the negative has $9a=-1$, $3b=-1$. Reduction by the proven sixteen affine symmetries gives exactly $(57,14),(57,142),(455,341),(455,341)$ at widths 9–12. At width 13 it gives $(455,1365)$, the unique maximizing orbit in the completed census of all 2,097,152 representatives. Widths seven and eight had different optimizers. This identifies an actual rational input section beyond a coincidence of adjacent finite residues. [Search and orbit definition](SECTION-SEARCH.md)

**Frozen forecast before testing its descendants.** Among the four lifts of this orbit at width 14 and the sixteen lifts at width 15, I predict the true rational continuation is the unique highest-energy orbit at each width. I predict its energy remains above 1.4 times ordinary $Q$ through widths 14–17 and exceeds 1.5 times ordinary $Q$ by width 17. Enumerating all descendants of this one width-13 orbit does not settle the globally maximizing orbit at any of these larger widths.

The denominator has a concrete stopping interpretation. For an input of the form $(x+b)/3^r$ write $x=2z+e$. Its next output parity is $e+b\bmod2$. An even step sends the remaining input to $(z+(e+b)/2)/3^r$; an odd step sends it to $(z+(e+b+3^{r-1})/2)/3^{r-1}$. Starting at $(r,b)=(2,-2)$, stop at the second odd output. For Haar input the waiting time is negative binomial with two successes, since odd-denominator input and the parity code are Haar preserving. At that time the unused raw tail $z$ supplies the ordinary section $Q(z+1)$ with probability $7/8$ and $Q(z+2)$ with probability $1/8$. Indeed the even/odd successors of $(2,-2)$ are $(2,-1),(1,1)$. The successors of $(2,-1)$ are $(2,0),(1,1)$ when listed by output parity. From $(2,0)$ the first odd reaches $(1,2)$, where the next bit has equal chances of entering $(1,1)$ or stopping at offset 2. State $(1,1)$ always stops at offset 1. Thus the offset-2 branch requires three independent half-probability choices. This exact single-corner bias alone gives no maximality proof for a four-corner statistic.

## All width-13 descendants through width 17

**FINITE-EXACT.** The rational map is the unique winning symmetry orbit at *every* tested width inside the descendants of its width-13 orbit. All four ratios exceed 1.4, and the ratio first exceeds 1.5 in this table at width 16. Both forecast uniqueness tests and both ratio tests succeed. The widths beyond 13 here concern the specified descendants only.

| Width | Descendant orbits | Rational representative | Winning numerator | Native numerator | Ratio |
|---:|---:|---:|---:|---:|---:|
| 14 | 4 | (3641,910) | 16,070,322,880 | 10,957,744,576 | 1.46657 |
| 15 | 16 | (3641,910) | 71,381,504,192 | 47,702,023,616 | 1.49640 |
| 16 | 64 | (3641,9102) | 314,446,524,352 | 206,311,185,856 | 1.52414 |
| 17 | 256 | (29127,21845) | 1,375,067,096,768 | 887,583,009,728 | 1.54923 |

From the repository root:

    c++ -O3 -std=c++17 05-knowledge/results/nim39_fraction_dynamics_20261210/section_search.cpp -o /tmp/nim39-selected
    python3 -B 05-knowledge/results/nim39_fraction_dynamics_20261210/rational_section.py /tmp/nim39-selected

**Frozen single-section forecast.** For the rational section by itself write $e_h=E_h^{\rm count}/4^h$. The successive increments at widths 14–17 are $6.4802,6.6126,6.7336,6.8266$. Before running widths 18–21, I predict $6.95<e_{21}-e_{20}<7.26$ and a width-21 rational/native count ratio strictly between 1.60 and 1.66. A ratio on a specified rational section says nothing by itself about global maximality or the infinite limiting slope.

**FINITE-EXACT, single-section holdout.** At widths 18–21 the rational counts are $5{,}973{,}453{,}711{,}040$, $25{,}796{,}415{,}855{,}296$, $110{,}829{,}796{,}780{,}480$ and $474{,}034{,}627{,}257{,}536$. The last increment is $6.98388251649\ldots$ and the last rational/native ratio is $1.62583520836\ldots$, both within their frozen intervals. For each width place the representative printed by `rational_section.rational(h)` in a two-integer request file and run the same evaluator with `--selected h requests.txt`; at width 21 the representative is `233017 58254`. These are single-section counts.

## Optimizing the last increment and comparing a 27-denominator rival

**FINITE-EXACT.** Let $C_h$ be the full raw count and $E_h=C_h/4^h$. Maximizing $E_h-E_{h-1}$ over *all* affine parameter orbits, with the parent of each candidate obtained by reduction, gives the rational orbit uniquely at every tested width from **8 through 12**. At eight its unrestricted cumulative count already loses to another orbit. Thus successive and cumulative maximization have different starting boundaries. The full cumulative census still ends at 13.

| $h$ | All symmetry representatives | Winning representative $(a,b)$ | Maximum $4^h(E_h-E_{h-1})$ |
|---:|---:|---:|---:|
| 8 | 2,048 | (57,14) | 315,584 |
| 9 | 8,192 | (57,14) | 1,391,296 |
| 10 | 32,768 | (57,142) | 6,063,296 |
| 11 | 131,072 | (455,341) | 25,539,520 |
| 12 | 524,288 | (455,341) | 104,989,376 |

From this directory, use the compiled section evaluator above with `--rise 8 12`. The orbit enumeration uses the same sixteen symmetries as the full census. A second parent-by-parent evaluation of selected sections checked the complete enumeration through eleven.

The strongest fixed-block rival in this session is $G_3=(x-14)/27$. Its advantage on the $8191\times8191$ positive edit block persists at every width from sixteen. On the **unrestricted** same-width comparison, $G_2$ continues to beat it. The normalized lead narrows across these three widths. [Fixed-block proof](AFFINE-CHALLENGERS.md)

| Width | Raw $Q\circ G_2$ | Raw $Q\circ G_3$ | Difference after dividing by $4^h$ |
|---:|---:|---:|---:|
| 21 | 474,034,627,257,536 | 456,543,201,187,328 | 3.97708983 |
| 22 | 2,019,499,523,421,376 | 1,950,303,441,240,064 | 3.93334188 |
| 23 | 8,572,926,828,966,080 | 8,299,901,175,776,768 | 3.87992789 |

At width 23 the runner here actually wins valuation shells $1,6,7,\ldots,17,19,20,21$. The denominator-nine ratio to the native count is $1.6552351060\ldots$. These are two specified sections. To reproduce, compile `sibling_strata.cpp` as in [the native census](RANDOM-TREE.md). Run `/tmp/cc-sibling-strata H 3 8 --affine A B` for each row and section, with $A=s^{-1}\bmod2^H$ and $B=-Az\bmod2^H$ for $(s,z)=(9,2),(27,14)$. At width 23 these pairs $(A,B)$ are $(6524473,3728270)$ and $(4971027,5903094)$.
