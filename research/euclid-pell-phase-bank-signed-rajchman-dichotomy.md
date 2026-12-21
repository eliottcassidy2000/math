# The signed bank detects atoms when the continuous remainder is Rajchman

Extend [Cauchy’s atomic phase-box argument](https://github.com/eliottcassidy2000/math/blob/e15cee3930e0e895b578fcff5439a3f32583feb5/research/cauchy-erdos367-signed-banks-atomic-transfer-bohr-rank.md) to a probability phase law λ whose nonatomic part has Fourier coefficients tending to zero (for example, it has an integrable density). The limiting marked Pell kernel P has |P̂(k)| comparable to (1+k²)^−1 at every nonzero frequency. Allow complex arm weights of total mass one, with no variation bound.

There is a dichotomy in this class:
- **Any atomic mass:** the best M-arm error is Θ_λ(M⁻²), even with complex weights.
- **No atomic mass:** equally spaced arms give o(M⁻²), so the optimal error is also o(M⁻²).

To prove the first claim, write λ=λ_at+λ_c and let α>0 be the atomic mass. Choose a head of H atoms with mass at least 7α/8. Fix K so that |λ̂_c(k)|≤α/8 for |k|≥K. Partition the H-dimensional phase cube into 12^H boxes of side 1/12. Among at most 2M·12^H integer candidates all lying on the grid of step K+1, find 2M in one box according to the H named atom phases. Every nonzero difference k between these candidates has |k|≥K and all its head atom angles have cosine at least cos(π/6). Thus
```
Re λ̂(k) ≥ cos(π/6)·7α/8 − α/8 − α/8 > α/2.
```
All retained differences have |k|=O_λ(M). Form the sparse moment matrix of the arm measure on those 2M indices. By [rank with holes](https://github.com/eliottcassidy2000/math/blob/fe1af5535ed63e863e1100552c6e5cc3022f0996/research/euclid-pell-post-gamma-signed-bank-rank-with-holes.md), its off-diagonal entries force at least half a unit of Fourier square mass over the retained differences. On this band the transfer |P̂(k)λ̂(k)| is bounded below by c_λ M⁻². Parseval then gives the claimed lower bound; the equally spaced upper uses only |λ̂|≤1.

In the nonatomic case the uniform bank leaves only multiples of M. The sum of their transferred coefficients is at most O(M⁻² sup_(|k|≥M)|λ̂(k)|)=o(M⁻²). This is an atomic/diffuse test for this class of mixed phase laws; no statement is made for general singular continuous remainders or for the unmarked Erdős #367 product.
