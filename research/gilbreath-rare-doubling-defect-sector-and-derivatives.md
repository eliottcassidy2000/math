# Flat rare-doubling defect on sectors, including every fixed derivative

For the nominal-root defect F_nom(s) of the [quantitative flatness note](https://github.com/eliottcassidy2000/math/blob/0abb372f126610aef63894441deba39ce93fd07b/research/cauchy-gilbreath-rare-doubling-flat-correction-quantitative.md), its real bound extends to every closed sector |arg s|≤θ<π/2. Write L=log(1/|s|). There is a sector-dependent constant C such that, for all sufficiently small nonzero s in the sector,
```
|F_nom(s)| ≤ exp(−L²/(2 log 2)+C L).
```
In addition, for each fixed derivative order j the same kind of bound holds for |F_nom^(j)(s)|, with C allowed to depend on j. This is a statement about the *nominal defect*, not a matching lower bound or a claim of complex root continuation.

Recall the defining factors, with j_h=2^h−1:
```
B_k(s)=∏_(h≤k) j_h(1−exp(−s))/(exp(j_h s)−1),
F_nom(s)=Σ_(k≥0) ((−2)^k/∏_(h≤k)j_h) B_k(s).
```
For Re s>0, the numerator satisfies |1−e^(−s)|≤|s| by its integral along the segment, and |e^(j_h s)−1|≥e^(j_h Re s)−1≥j_h Re s. Thus |B_k(s)|≤(sec θ)^k in the sector, and convergence on compact subsets of the right half-plane follows from the quadratic-exponential weight.

Cauchy's original order-N Taylor remainder argument on the disks |s|≤δ2^(−k) is unchanged. Outside half that disk, the previous bound by one is now replaced by (sec θ)^k. Combining the bound for B_k with the Cauchy coefficient bounds yields
```
|B_k(s)−Σ_(n<N)[s^n]B_k s^n|
 ≤ C₁ (sec θ)^k (C₂ 2^k |s|)^N.
```
Inside the disk this is the usual geometric tail; outside it, C₂ can absorb the geometric majorant and N. The Taylor coefficients still cancel formally, since they are the same coefficients as for real s and at any fixed order the k-sum is absolutely convergent. The remaining k-sum is bounded by a translated discrete Gaussian after completing the square. The extra factor (sec θ)^k shifts the center by a constant depending on θ, so for N nearest to L/log 2 it changes only the O_θ(L) term in the exponent. This proves the sector estimate.

For the derivative bound, enlarge θ slightly but keep it below π/2. A disk of radius ε|s| about a point of the original sector lies in the enlarged sector, and log(1/|z|)=L+O_ε(1) throughout that disk. Cauchy's derivative estimate costs the factor j!(ε|s|)^(-j), which is absorbed in O_{θ,j}(L). In particular the real defect extends smoothly as zero at the origin with all derivatives zero and this explicit common quadratic-log rate at each fixed derivative order.
