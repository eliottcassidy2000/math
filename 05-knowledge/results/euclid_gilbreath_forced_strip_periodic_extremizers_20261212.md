# Pascal deconvolution constructs periodic worst-case strip drives

The [dyadic constant-drive construction](https://github.com/eliottcassidy2000/math/commit/ea6edded7d33b78a25a3f29f084de1d4da3b78b3) has a non-dyadic version. For mutable width F let n=F-1 and put
\[
 K(F)=\max_{j:\,n_j=1}\{2^j-(n\bmod 2^j)-1\},
\]
with empty maximum zero. If the allowed maximum zero run is R>=K(F), the exact worst-case strip time of [Cauchy's bound](https://github.com/eliottcassidy2000/math/commit/558b8913caef49f59db45a31db870d4363f32727) is (M-1)(F+R), for every M>=2. This includes every R at dyadic F, and e.g. width 3 for every R>=1, width 5 for every R>=3, and width 7 for every R>=1.

Set T=F+R. Place height M at the leftmost site and initialize all other mutable sites to zero. Choose the temporal boundary drive to be the binary periodic repetition of a block of length T whose polynomial is z^R(1+z)^n over F2. Those mutable sites to the right remain binary. For a zero-initialized binary column with input generating series V(z), its own series is z V(z)/(1+z), by the update x(t+1)=x(t)+v(t). The immediate right neighbor of the height therefore has series
\[
 \left(\frac{z}{1+z}\right)^{F-1}
 \frac{z^R(1+z)^{F-1}}{1+z^T}
 =\frac{z^{T-1}}{1+z^T}.
\]
For F=1 the input itself is this series. Thus it sends a single 1 exactly at times T-1,2T-1,..., decrementing the left height only on those pulses, and the whole strip is binary for the first time at T(M-1).

To check the constraint, the block begins with R zeros and ends at a 1. The inner 1 positions after the initial zeros are precisely the submasks of n. When the submasks are listed in increasing order, a carry to a set bit j increments the position by 2^j-(n mod 2^j), and every set bit j is used as one of these carry targets. Hence the largest internal zero gap is K(F), proving legality. Necessity of R>=K(F) here is for this particular deconvolved pulse schedule, not a general nonattainment claim. If R<K(F), the construction still gives a lower bound by replacing F by any smaller F' with K(F')<=R and using the rightmost F' sites. None of these driven strip claims supplies a prime-data drive.
