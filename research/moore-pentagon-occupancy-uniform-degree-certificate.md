# A uniform proof of the integer-degree pentagon-occupancy certificate

[Euler's endpoint-charge bound](https://github.com/eliottcassidy2000/math/blob/87166b479c96505316047a2dd455b1ae567df10f/research/moore-ferrers-pentagon-occupancy-integer-degree-screen.md) verified the edge certificate through degree 57. It in fact holds for all positive integers d≤e and j≥1, without an enumeration. The equality cases are exactly (d,e)=(j,j),(j,j+1),(j+1,j+1).

Put S=3j²−j and I=−j(2j−1)(j+1). The claimed slack is
```
2(d−1)(e−1) + [d≤j<e](e−d) − 2S − I/d − I/e.
```
If both degrees are at most j, subtract the equality expression at (j,j). The slack is
```
2(d−j)(e−j) + sum_{x=d,e} (x−j)[2(j−1)−(2j−1)(j+1)/x].
```
The first term is nonnegative, and the bracket is strictly negative for x≤j. If both degrees are at least j+1, subtract the equality expression at (j+1,j+1). The slack is
```
2(d−j−1)(e−j−1) + sum_{x=d,e} (x−j−1)[2j−j(2j−1)/x],
```
again nonnegative, with strictly positive bracket.

In the remaining case write a=j−d, b=e−j−1 and T=2j−1. Subtract equality at (j,j+1) to get
```
T[a(a+1)/d + b(b+1)/e] − 2ab.
```
If de≤T², the two square terms alone, by AM–GM, cover 2ab. Otherwise e>T²/d≥jT/(2d−1), where the last inequality follows from (3j−2)d≥2j−1. Then T(1−j/e)≥2a, so the b term alone covers 2ab, because (b+1)/e=1−j/e. The omitted linear terms and the first summand yield strictness unless a=b=0. This proves the claimed equality classification as well.

The certificate therefore works in any finite graph with no 3-, 4- or 6-cycle. In an equality case for the *edge summation* all nonisolated degrees belong to the pair j,j+1. The graph-level endpoint bound may still have slack from the local pentagon-capacity estimate; this proof does not reverse that inequality. The useful next step is to price departures from the two-degree support, rather than only taking the real average degree.
