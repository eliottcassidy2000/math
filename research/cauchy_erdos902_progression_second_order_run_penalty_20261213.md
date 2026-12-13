# Erdős #902 circulants: the first correction to progression avoidance

[Euler's progression reduction](https://github.com/eliottcassidy2000/math/commit/bbf4222ed403446d5ab0c6970189597836567c9a) gives the exact exceptional-set failure probability as the probability P_L of no monochromatic run of length k in L=(p−1)/2 independent fair bits. Here is a uniform second-order refinement. Set a=2^(−k). For k sufficiently large and L≥1,
```
log P_L = −L a − (k−1/2)L a² + (k−2)a
          + O(L k² a³ + k² a² + (4/5)^L).
```
In particular in the critical regime L=Θ(k²/a), the correction to −L a is negative and asymptotic to −kL a². This concerns a progression target only, not arbitrary k-sets or the unrestricted tournament minimum.

**Derivation.** Include P_0=1. Converting compositions with parts 1 through k−1 to fair-tape probabilities gives
`F(w)=Σ P_L w^L = (2−w)/(1−w+a w^k)−1`.
On |w|=4/3, the term |a w^k|=(2/3)^k is smaller than |1−w|. By Rouché the denominator has just one root in the disk (counting multiplicity); the root is real, simple, and r=1+δ with δ=a(1+δ)^k. The real interval [1,1+2a] brackets it for large k. Subtracting its simple pole gives
`F(w)=C/(1−w/r)+E(w)`,
where `C=(1−δ)/(1−(k−1)δ)`. On |w|=4/3 both F and the subtracted pole are uniformly bounded for large k, hence E coefficients are O((3/4)^L). Therefore
`P_L=C r^(−L)+O((3/4)^L)`.
The relative error is O((4/5)^L) for k sufficiently large; for bounded L the logarithmic error follows by enlarging the absolute constant, since P_L=1 once k>L. Taylor expansion yields δ=a+k a²+O(k²a³), log r=a+(k−1/2)a²+O(k²a³), and log C=(k−2)a+O(k²a²).

**What is preserved.** The registered skew sign tape and its reverse complement are not independent observations. In the progression orbit the transfer is a literal language of runs. The comparison with the previous #151 marked reference is methodological only: there the mask remembers which comparisons enter a clause, here it remembers which candidate witnesses read the same tape. The two problems do not share a probability model.
