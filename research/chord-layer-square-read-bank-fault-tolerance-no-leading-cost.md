# A growing fault budget costs no leading term in the deep square-read bank

Fix an odd prime p and let m=p^e tend to infinity. The [clean square-read bank](./chord-layer-deep-square-read-bank-sharp-landau-constant.md) recovers gcd(m,j) on the marked offsets 0≤j≤(m−3)/2, with cost equal to the sum of the chosen moduli. With t wrong residues and s known erasures, assume 2t+s=o(log m/log log m). The optimal cost remains

    (2+o(1))(log m)^2/log log m.

The same leading constant is achievable with distinct prime moduli, with a single bank working even if the damaged reports are chosen after the input.

Indeed, a bank works if every two inputs with different labels disagree on more than b=2t+s reports. A conflict after erasing s entries and changing at most t in each of two possible transcripts would otherwise require at most 2t remaining discrepancies. For the upper bound take all primes through Y=(2+o(1))log m with enough positive slack that

    Σ_(q≤Y) log q > 2 log m + b log Y.

Such Y exists by the prime number theorem, since b log Y=o(log m). After discarding any b reports the product of the remaining primes exceeds m². Distinct integers j,k in the window have 0<|j²−k²|<m², so they cannot agree on all those remaining reports. This actually corrects the entire offset, not just its gcd label. Partial summation gives total modulus cost Σ_(q≤Y)q∼Y²/(2 log Y), proving the upper constant. The clean lower bound already proves the lower constant.

The mechanism differs from a fixed physical comparison graph: prime errors delete only logarithmically many units of the LCM register, and the primorial has enough room for slack without changing its leading cost. No claim of a sharp constant is made when b is of order log m/log log m or larger.
