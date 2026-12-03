# Pythagorean hypotenuses are the consecutive increments of the octahedral numbers

**PROVED.** For $O(k)=(2k^3+k)/3$, $k\ge1$, set $h_k=O(k+1)-O(k)$. Then
$$h_k=2k(k+1)+1,\qquad (h_k)^2-(h_k-1)^2=(2k+1)^2.$$
Thus the primitive triples with an odd leg and one unit between the other leg and the hypotenuse are **exactly** $(2k+1,h_k-1,h_k)$. Primitivity follows from $\gcd(2k+1,2k(k+1))=1$. Conversely $t^2=2h-1$ gives $t=2k+1$ and recovers $k$. The upper-triangular tournament edge budget for this odd leg begins at $\binom{2k+1}{2}$. The smaller leg $h_k-1$ is $k$ above it, at the center of the $2k+1$-integer budget interval.

| Odd leg $t$ | Budget begins | Consecutive octahedral values | Consecutive legs | Moore degree candidate $(h_k+1)/2$ |
|---:|---:|---:|---|---:|
| 7 | 21 | 19, 44 | 24, 25 | 13 |
| 11 | 55 | 85, 146 | 60, 61 | 31 |
| 15 | 105 | 231, 344 | 112, 113 | 57 |
| 17 | 136 | 344, 489 | 144, 145 | 73 |
| 19 | 171 | 489, 670 | 180, 181 | 91 |
| 21 | 210 | 670, 891 | 220, 221 | 111 |

The candidate degree for an integer step is $d=k(k+1)+1$. For a diameter-two Moore graph of this degree the other adjacency eigenvalues would be $(-1\pm t)/2$. Their multiplicities being integral requires $t\mid d(d-2)$. Substituting $4d=t^2+3$ and multiplying by 16 gives $t\mid15$. Among positive step indices only $k=1,2,7$ survive this necessary test. The first two have the Petersen and Hoffman–Singleton graphs and the third is the degree-57 existence question. The degree-two pentagon belongs to the separate irrational-eigenvalue case. [Prior Moore spectral and triple proof](../moore_class_paths_and_odd_spectra_20261203/ARITHMETIC.md)

## One change of index in a seven-slot sum

Place $O(k)$ at Fano point $p$ and an auxiliary unit $O(1)=1$ at another point $q$. Increasing $k$ by one raises the total by $h_k$. Spending the auxiliary unit at the same time raises the total by $h_k-1$. The other five terms can be any octahedral numbers. This is a pair of actual changes of nonnegative seven-term representations. For the simultaneous change the seven *paired* line-sum differences are
$$-1,-1,0,0,h_k-1,h_k,h_k.$$
Two lines contain $q$ alone, two contain neither point, one contains both and two contain $p$ alone. The two largest readings identify $p$ by intersection and the two negative readings identify $q$. The sorted differences recover the step size and hence its unique index. This readout uses the same named line before and after the change. Balanced overlap between the two seven-sets of complementary Golay dodecads realizes exactly these seven readings in the 24-coordinate construction. [Dodecad intersection decoder](GOLAY.md)

## When one of the consecutive legs actually requires six or seven terms

**FINITE-EXACT.** Among all $22,360$ steps with $k\ge1$ and $h_k\le10^9$, only six have either consecutive leg requiring more than five positive octahedral numbers. The even legs are $60,1104,3612,4704$, at odd legs $11,47,85,97$. The hypotenuses are $61,181,265$, at odd legs $11,19,23$. Every entry here has minimum six except 61, whose minimum is seven. The unique pair with both members above budget five is therefore $(60,61)$ from $(11,60,61)$. Their shortest sums are respectively $3\cdot19+3\cdot1$ and $3\cdot19+4\cdot1$.

For the pairs in the question the minimum positive term counts are $(4,2)$ at $(24,25)$, $(5,5)$ at $(144,145)$, $(3,4)$ at $(176,177)$, $(5,6)$ at $(180,181)$, $(4,5)$ at $(210,211)$ and $(4,5)$ at $(220,221)$. These measurements give the exact positive costs of the entries. The number 7 itself needs only $6+1$ and 21 needs only $19+1+1$. Both numbers are forbidden as tournament path counts.

The checker uses the established complete list of five-term misses through $10^9$, independently computes the positive minima through its largest entry, then checks every eligible step. If one assumes that same list is globally complete, the six-step classification extends to infinity. Run **python3 -B octa_steps.py** here. [Range certificate](../pollock_graph_cancellation_and_billion_seed_20261203/README.md) · [Checker](octa_steps.py)
