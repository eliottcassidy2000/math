# Exact phase inventory of ternary palettes from the direction matroid

This extends [Nemenyi's two-direction phase inventory](https://github.com/eliottcassidy2000/math/blob/8853ce24750841f4160d99d00daeb84b799fd015/05-knowledge/results/nemenyi_erdos151_edgeless_seam_exact_phase_palette_inventory_20261212.md). A palette is labeled; we count it once, not as a translation orbit. The phase index is the index of its full translation stabilizer.

## No mixed direction triples: the full inventory

Let m selected projective directions D span V=F3^r, r≥1. Assume no triangle uses three distinct directions. Thus all triangle constraints sit on pure lines. A line has three one-red choices and three two-red choices. Write [a b]_3 for the Gaussian binomial, zero outside 0≤b≤a. Let d(S) be the rank of a sublist S. The number of k-dimensional permissible period subspaces is
```
N_k(D)=sum_{S⊆D} (-1)^|S| [r-d(S), k-d(S)]_3.
```
Indeed a period subspace cannot contain a selected direction: translation by that direction cycles the edges of a pure line. Inclusion–exclusion counts subspaces containing none of those lines. For each such K, the orbit on pure lines of any direction is free: a translating vector fixes a pure line precisely when it lies in that direction. There are m·3^(r−k−1) line orbits of size 3^k.

Mark each doubled triangle with z (equivalently, one excess red above the pure minimum). The weighted incidence count for legal palettes and a named period of dimension k is
```
F_k(z)=N_k(D) [3(1+z^(3^k))]^(m·3^(r−k−1)),   0≤k≤r−1.
```
Then the exact-stabilizer polynomials E_l(z), with phase index 3^(r−l), satisfy
```
F_k(z)=sum_{l≥k} [l k]_3 E_l(z).
```
Descending subtraction determines every E_l with no overcount. The rationale is that a palette with full l-dimensional stabilizer occurs once for every k-space in that stabilizer. Thus the entire weighted phase inventory depends only on the direction matroid. Equivalently the red-count generating polynomial is obtained by shifting the exponent by the minimum m·3^(r−1). Setting z=0 counts minimum palettes, z=1 all palettes.

For the Cartesian board D a basis, substitute d(S)=|S|. At r=2 the 729 minimum palettes split as 18 at index three and 711 at index nine. At r=3 the minimum inventory is **108** at index three, **196,398** at index nine, and **3^27−196,506** at index 27. At general basis rank r the index-three count is 2^(r−1)·3^r minimum, and 2^(r−1)·6^r legal.

## Sharp probability of any nontrivial period in the basis case

Choose a minimum palette uniformly (b=3 choices per line), or a legal palette uniformly (b=6). For dimension-one periods the incidence count is M b^(r·3^(r−2)), where M=(3^r−1)/2−r, the number of noncoordinate projective points. Two distinct permissible period lines span a 2-space; if permissible, their joint fixed inventory is b^(r·3^(r−3)), and otherwise it is zero. The union bound and the two-term Bonferroni inequality show that the probability of any nontrivial period is asymptotic to
```
 M b^(-2r·3^(r−2)).
```
The relative difference from the leading term is at most (M−1)/2 · b^(-2r·3^(r−3)), for r≥3. In particular the first stabilizer layer, rather than a distribution spread across many dimensions, captures essentially the entire periodic mass.

## Mixed direction triples: an exact first phase layer still survives

For arbitrary D, the number of hyperplanes avoiding D is chi_M(3)/2, with chi_M(t)=sum_{S⊆D}(-1)^|S|t^(r-d(S)); this follows directly by counting nonvanishing linear forms and dividing by the two forms with the same kernel. The [fixed-phase hexagon theorem](https://github.com/eliottcassidy2000/math/blob/3140382b12bedbc0701ed1fe753551e1e2d8adf4/05-knowledge/results/shannon_erdos151_ternary_hexagon_palette_fourier_glue_20261212.md) gives the same weighted palette polynomial for every such kernel. The projective triples admitting a signed relation do not depend on the choice of usable h: orient each direction so h=1 and its three signs necessarily become equal. The direction interaction graph and its triple-degree weights are consequently unchanged.

No palette can have phase index below three, so all these fixed-hyperplane palettes have exact index three. Hence the index-three polynomial is the product of the matroid factor chi_M(3)/2 and the weighted reflexive-hexagon homomorphism polynomial of the mixed-direction graph, with weight unit 3^(r−1). In particular the exact-one count at index three is (chi_M(3)/2)·3^c, where c counts the components of the mixed-direction graph. The matroid factor answers whether there is a phase; the hexagon factor answers how much coloring freedom survives in that phase.
