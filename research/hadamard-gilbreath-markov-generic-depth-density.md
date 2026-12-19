# Most absolute depths have fair packets in the joint Markov model

This strengthens the [divisible-offset washout](https://github.com/eliottcassidy2000/math/blob/889ae18d6d9152df3696e7a98d9082e0cadd1ca6/research/euler-gilbreath-markov-positive-offset-washout.md): no alignment assumption on the depth or offset is needed. In each dyadic scale nearly every depth has the fair cooling constant, at an exponential rate in the scale index. Exceptional fixed offsets may still follow the [positive transfer law](./hadamard-gilbreath-joint-markov-positive-offsets.md) and [negative interpolation law](./hadamard-gilbreath-joint-markov-negative-offsets.md). This is a correlated random-tape comparison, not a prime result.

Let t be an arbitrary depth. Let R(t) be the sum over j>=1 of the probability of starting at the separator, making exactly t+j endpoint visits and exiting back to the separator without a ceiling, conditional on starting at the separator, divided by rho^t. Let C=(ur)(lv) and F=C/(2-rho). For any cutoff J>=1 and power of two M>=J put q=floor(t/M), and let d be the smaller of the binary Hamming weights of q and q+1. There are constants K_1,K_2>0 and eta,lambda in (0,1), depending just on the positive transition matrix, such that

    |R(t)-F| <= K_1 [rho^J + lambda^t + eta^max(0,ceil((2^d-2)/2))].

The q+1 test is essential to this proof: a Fourier combination may multiply the high block by 1+Y, not merely shift it.

## Single boundary-independent estimate

Fix j<=J. A nontrivial Fourier character of the j output bits uses a nonzero polynomial P of degree <j. With b=t mod M, write its Pascal support over F_2 as

    P(X)(1+X)^t = (1+X^M)^q [P(X)(1+X)^b].

The bracket has degree at most 2M-2. In some residue class modulo M its coefficients therefore form a nonzero polynomial in Y=X^M equal to 1, Y or 1+Y. The corresponding residue class in the product has exactly 2^weight(q) or 2^weight(q+1) sites, by the binary factorization of the binomial. Distinct residue classes cannot cancel. This proves the 2^d support lower bound even with unaligned low bits.

Discard the two run endpoints. At least half the remaining marked sites, rounded up, are nonadjacent. Condition on all other sites and on the excursion length. The selected sites then are independent, with their two possible values weighted by the two adjoining transitions. The absolute conditional bias is uniformly at most eta<1, by strict positivity of T. Hence the entire Fourier character is bounded by the displayed power of eta. Binary inversion bounds the difference of the no-ceiling packet probability from 2^(-j) by that same number. The normalized total mass of all run lengths is bounded; the discarded run lengths j>J cost O(rho^J). Finally, Perron expansion sums the fair packet benchmark: sum over j>=1 of 2^(-j) u T^(t+j-1) v / rho^t equals C/(2-rho)+O(lambda^t). These give the bound.

## Density with an explicit scale choice

For 2^k<=t<2^(k+1), take J=k and M the least power of two at least k. The prefix q is uniform over an interval of binary words with leading one and k-log2(M) free bits. For q+1 the interval just translates by one, with only one exceptional endpoint. The binomial lower tail at one third of the free bits is exponentially small in k: equivalently, sum_{i<=N/3} binom(N,i) / 2^N <= 2^(-N(1-H_2(1/3))). Outside an exponentially small fraction, d>= (k-log2 M)/3 rounded down. The eta term then decays doubly exponentially in k, up to a polynomial scale factor, and the rho^k term dominates. So for some positive constants a,b the exceptional fraction is O(exp(-a k)), and all other depths have |R(t)-F|=O(exp(-b k)). In particular every subsequence of such generic depths with matched n rho^t -> s has the same no-ceiling limit exp(-pi_* s [C/(1-rho)-F]), by the excursion argument.

The result distinguishes *where the dyadic anomalies can be detected* from *whether a positive or negative offset goes above or below the benchmark*. It does not replace the exact transfer matrices at exceptional depths.
