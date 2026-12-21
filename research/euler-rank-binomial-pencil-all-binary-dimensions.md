# Every two-term Frobenius pencil fails the two-border test in dimension at least three

The [rank-six binomial obstruction](./hadamard-tower-rank-six-binomial-pencil-obstruction.md) applies to all even dimensions by the order-three argument. In fact a binary sum test on the border functions excludes every dimension n≥3, even when there is no cube root of unity.

Over K=F_(2^n), put M=2^n−1 and normalize the two-term pencil to α v^(2^a)x + β v^(2^c)x^(2^i), with both coefficients nonzero. Corank one for every nonzero v forces gcd(i,n)=1: the equation for a nonzero null vector has either zero or gcd(2^i−1,M) solutions. Hence its right kernel vector is γ v^k with k=(2^a−2^c)/(2^i−1) in Z/M. The left kernel vector for the trace pairing is (αγ)^(-1) v^(-2^a-k), because the image after rescaling is the image of y+y^(2^i), the trace-zero hyperplane.

For any binary bilinear border B(v,x), the condition B(v,γ v^k)=1 for all nonzero v forces k≡−2^j mod M for some j. Indeed write B(v,x)=Tr(x L(v)) for a binary linear map L(v)=Σ_j c_j v^(2^j). Sum the border outputs over K*. The sum is one because the number of inputs is odd. But the individual power sums inside the trace vanish unless 2^j+k=0 mod M. Therefore at least one such power is necessary. Applying this independently to the left border forces 2^a+k≡2^h mod M.

Together these imply 2^a≡2^j+2^h mod M. A sum of two distinct powers among 1,2,...,2^(n−1) is positive, strictly less than M for n≥3, and not a power of two. Thus j=h and a≡j+1 mod n. Substituting k=−2^j in its defining relation gives 2^c≡2^j+2^(i+j) mod M. Those two powers have different exponents mod n because i is nonzero. This is impossible by the same binary digit argument.

The proof only excludes this two-term field model, up to independent binary coordinate changes. It does not exclude pencils with more terms or arbitrary binary pencils, and does not decide whether seven probes exist at rank six.
