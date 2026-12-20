# A sharp radix threshold for two stride-three boundary bits

The [stride-three signed cutoffs](littlewood-gilbreath-stride-three-weighted-cutoff.md) retain Q(i), Q(i+1) separately. Encode the pair on one marked rank phase by d_j = 1[Q(i+3j)=−1]+2·1[Q(i+3j+1)=−1], j≥0. The four levels 0,1,2,3 give an ordinary scalar linear combination of the two signed potentials after adding and rescaling constants. Suppose the cutoff digit d₀ is known and form the geometric weighted variation
```
T=(Σ_{j≥0} r^j(d_j−d_{j+1})),   0<r<1 .
```
Summation by parts gives d₀−T=(1−r)Σ_{j≥1} r^(j−1)d_j. Thus recovering the future pair means recovering digits in this radix expansion, not inferring separate signs from the sign of T.

For r<1/4, if the first differing future digit is in slot m≥1, the normalized values differ by at least (1−4r)r^(m−1). This is sharp: put a unit difference at slot m and choose opposite extreme tails. At r=1/4 the only collisions are a unit difference followed by opposite constant extremes forever. On *actual primes*, a sufficiently long consecutive string of primes equal to 1 mod 4 yields d_j=0 on every marked rank phase; [Shiu's strings theorem](https://doi.org/10.1112/S0024610799007863) supplies such runs arbitrarily late. Hence an eventually all-3 tail is impossible, and an exact scalar at r=1/4 still determines the entire future pair on each phase. This avoids assuming minus signs occur arbitrarily late on every phase.

For r>1/4, model-free injectivity fails. The set of normalized digit values is [0,3]: the four images (1−r)d+r[0,3] cover it, so every point has an expansion by iteration. The first-digit 0 and 1 images then have an interval of strict overlap. Each point of that interval has two expansions with different first digits. These unrestricted witnesses do not decide whether the scalar still separates actual prime tails above the threshold.

The binary special case from the same argument has threshold 1/2. These are exact-value statements, not a precision guarantee at the critical ratios and not a prime-magnitude test for Gilbreath.
