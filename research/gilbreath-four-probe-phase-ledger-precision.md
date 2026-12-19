# A uniform precision bound for the four Taylor probes

Use the [four-probe detection and sign-independent ledger](https://github.com/eliottcassidy2000/math/blob/8c9009d691e83e385be10278e60723e382aed733/research/gilbreath-infinite-phase-ratio-sign-independent-rank-zero.md). Fix u=|ρ|∈(0,1). Work with the **native** factors 1+ρ^(2^j) z^(2^r), canceling numerator/denominator matches within each ratio before comparison. Suppose the two reduced native ledgers first differ at site r. Let L be the formal log of their ratio-of-ratios (constant term zero), and set
```
m_k = (−1)^k (2k+1) [z^((2k+1)2^r)] L,   k=0,1,2,3.
```
Then at least one of the four has absolute value at least
```
(1−u²)^3 u^(7·2^r) / 8 .
```
Thus calibrated coefficients with errors less than half this scale separate the two ledgers. These are coefficients of a synthetic analytic generating function; the bound does not assume access to a prime-entrance oracle or identify equality at a single parameter.

Proof. Lower factors cancel, and higher factors have degrees divisible by 2^(r+1). At site r there are at most four native factor occurrences in a ratio-of-ratios, with labels j≤r. Their odd moments have the form m_k=Σ_a c_a a (a²)^k, where the amplitudes a=u^(2^j) are positive and distinct after combining like labels, and c_a are nonzero signed integers. If the bias is negative, reverse the sign of the label-zero coefficient in this expression (only its odd moments are used). This preserves support. Write A for the largest remaining amplitude and let s≤4 be the support size. Use the polynomial P(X)=∏_(a<A)(X−a²), whose coefficient ℓ¹ norm is at most 2^(s−1). Applying its coefficients to the moment vector isolates c_A A P(A²). For each a<A, the sparse exponents give a≤A², so A²−a²≥(1−u²)A². Hence max |m_k| ≥ [(1−u²)^(s−1)/2^(s−1)] A^(2s−1). Finally A≥u^(2^r), and lowering the bound to s=4 proves the claim.

In the opposite direction, every one of these four moments is at most 4u^(2^r) for some first-disagreement examples: give both phases the common occupied prefix 0,…,r−1 and then let just one acquire bit r, comparing their ratio with the identity. This gives a single factor with amplitude u^(2^r). Thus exponential-in-2^r precision really is needed in the worst case if these four normalized coefficients are the only reads. The polynomial test avoids subtracting a single almost canceled leading moment and mistaking it for equality.
