# Exact fixed mixed-precision bank classification on the shifted Mondrian suffix path

Combine [Euler's path distance proof](https://github.com/eliottcassidy2000/math/blob/10870ec47ee118a6089c320241c99829b001a7d8/research/mondrian-24-shifted-chart-path-proof-and-three-optimal-banks.md) with the [mixed-precision Pareto calculation](https://github.com/eliottcassidy2000/math/blob/2f2c740d7d90faa837d89c199e57ecc3b534d69d/research/mondrian-24-shifted-chart-mixed-precision-pareto.md). Here is a search-free derivation and full classification of the **fixed fault-tolerant Pareto banks**, treating the physical tile labels as distinct.

Let chart k=0 be unchanged; charts k=1,2,3,4 have an unknown nonzero shift. Put C={9,11,13}. A binary query reads support (changed or not); an exact query also reads the shift magnitude when the tile changes. Each query reads a tile once. At a common magnitude the support difference between adjacent charts is, in order,
```
D0 = {8} ∪ C
D1 = {6,7,8}
D2 = {4,5,6}
D3 = {2,3,4}.
```
Any two amplitudes within the same chart differ only at **exact** queries on its changed labels. The four changed supports have intersection C. If two distinct charts already disagree at a label at equal magnitude, they cannot agree there at unequal magnitudes, because one width change is zero and the other is not. Thus fixed distance tests reduce to support differences between charts and exact multiplicities within charts.

## One flagged erasure: six (5,5) banks and twelve (6,2) banks

A five-label bank must hit each D at least twice, giving eight incidences. Only the three bridge labels 8,6,4 can be counted twice. Thus all three bridges are used and the two remaining labels must complete the end cuts: choose c in C and y in {2,3}. Every chart then has exactly two chosen changed labels: its unique singleton among {8,6,4,y} and the common c. They must **both** be exact for a same-chart change of magnitude to survive any erasure. This gives six banks with five exact labels; the pairwise support distance is two.

Two exact labels are a universal lower bound and, if only two, both must lie in C. With six labels take those two exact copies c,d and four other labels. To hit D1,D2,D3 twice requires six incidences over four labels; both bridges 6 and 4 are forced. The other two are x in {7,8} and y in {2,3}. If x=8 the four nonzero chart signatures restricted to the four binary labels are the four singletons. If x=7 they are zero and three distinct two-sets sharing x. Both cases have inter-chart distance at least two, with the original separated by the two common exact copies. These are exactly twelve (6,2) banks and show there is no missing intermediate Pareto point.

## One wrong report: three (9,4) banks and one (10,3) bank

Distance three on D1,D2,D3 forces all labels 2 through 8. Distance three on D0 then forces at least two elements of C. With nine labels the changed support in chart 1 is {8,c,d}, so all three must be exact. With only one further exact label, it must be 7: the intersection of the changed supports of charts 2,3,4 outside C is exactly {7}. Thus each common pair c,d gives one nine-read bank with exact {7,8,c,d}. For ten total labels and only three exact, all three exact labels must be common, hence precisely C. Every bank so described attains distance three between all charts, even at different magnitudes: deleting a single element of C reduces only distances from chart 0, and the smallest remaining nonzero support there is chart 1 with three changes. Comparing pairs among the four nonzero charts, adjacent differences have size three and nonadjacent support differences have size at least three by the displayed support patterns. Three exact is necessary on each chart, so these are the only Pareto points.

Archive transfers: [paired-axis common forests](https://github.com/eliottcassidy2000/math/blob/f87f25f0793063659dfacd23d5cc5ba448048069/research/mondrian-24-common-forest-certificates-and-twenty-four-mechanisms.md) also price an overlap by a small separator; [authentication](https://github.com/eliottcassidy2000/math/blob/db6f960239af6b3c71ef2b012a12d71644161bce/research/mondrian-24-authenticated-sites-one-error-one-erasure.md) shows why individual physically distinct labels may matter despite sharing a report pattern; [Krawtchouk calibrated shell mixtures](https://github.com/eliottcassidy2000/math/blob/88cbe1843dea87f0823c19cb847c71eb3886b4bf/research/krawtchouk-blind-free-two-three-mixture-and-sharp-pell-gain.md) likewise separate recovering a scalar from identifying a structural mark.
