# Two-apex fault budget without scanning depth

The [distinct-pool fault formula](https://github.com/eliottcassidy2000/math/blob/94f69c1192701ea618b6b85b48baada2b8ee0b9d/research/gilbreath-two-apex-general-fault-distinct-pools.md) leaves a correction summed over the rows n=1,...,2^r. Write f(k)=0 for k>d, and f(k)=(k(d-k+1)-(dk mod 2))/2 otherwise. The entire correction is exactly

    f(4)+f(2^r+1)
    + sum_{0<=t<r, 0<=h<=r-t-1, t+h>0}
        binom(r-t-1,h) f(2^h(2^t+1)).

Proof: inside the r-bit cube (zero padded), t trailing ones must be preceded by a zero unless the word is all ones. The remaining r-t-1 slots carry h ones. The charge count is 2^h(2^t+1), including t=0. Remove the all-zero word, restore the all-ones word, and append n=2^r whose charge is 4. This is an exact count in the same independent-row model, not a new prime height assertion.

The sum needs O((1+log d)^2) terms independently of 2^r: zero contributions have 2^h(2^t+1)>d. At fixed d and r>log_2 d, the correction is a polynomial in r of degree at most floor(log_2 d)-1; the exact optimum is 3d·3^r/4 plus this polynomial and the explicit constant and linear parity terms from the original formula. In particular the leading fraction of fault overhead is d times the leading no-fault cost, with an explicit polynomial-size remainder. This does not extend to fault budgets growing with r without retaining the cutoff.

Independent integer replay compared the grouped correction with direct binary enumeration for all 1524 pairs 1<=r<=12, 2<=d<=128.
