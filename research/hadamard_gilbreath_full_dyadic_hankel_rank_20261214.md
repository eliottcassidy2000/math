# One marked Gilbreath read requires a full dyadic clock

This is an exact finite-horizon statement for the cap-two iid model, not a claim about primes. It strengthens [the seminar's dyadic period theorem](https://github.com/eliottcassidy2000/math/commit/b41e23e5f524e286ca9b9f4b5fcbec93c56c6ec8) using [the marked-read atlas's rank-versus-visibility test](https://github.com/eliottcassidy2000/abstract-structures/blob/main/research/marked-read-frontiers.md).

Let s=2^r, P=2s, and condition on n initial zeros of the left edge of the absolute-difference array. For iid raw heights in {0,1,2}, put p=P(X odd), q=P(X=2 | X even). Provided 0<p,q<1 and q is rational and not 1/2, the single conditional event Y_(n+s)=2 has **Hankel rank P** as a function of n. In particular even an arbitrary signed linear-state clock for this one read needs P states, not merely a clock with an eigenvalue of order P. Exactly r+1 binary bits suffice for the conditional forecast through lag s, including its full joint law. This is a phase decoder for the zero-run problem, not an HMM for arbitrary observation histories.

## Unique maximum gives an integral certificate

By the all-even gate and divided Pascal XOR, this conditional probability is the positive n-independent factor (1-p)^(s+1)/2 times f(n)=1-lambda^K(n), where lambda=1-2q and

    K(n)=2^popcount(n mod s)+bit_r(n+s).

The unique maximum K=s+1 on n mod P occurs at n=s-1. Write lambda=A/B in lowest terms, with B>1. Scale by B^(s+1) and let w(n)=B^(s+1)-A^K(n) B^(s+1-K(n)). Modulo any prime ell dividing B, w is zero at every phase except s-1, where it is -A^(s+1), a unit. Thus the P-by-P Hankel matrix [w(i+j)] for 0<=i,j<P reduces to a unit times the permutation j=s-1-i mod P. Its determinant is a unit modulo ell. This proves the real rank lower bound, and periodicity gives the matching upper bound. Equivalently every root-of-unity Fourier mode is present: the periodic Hankel matrix is circulant after reversal. The proof handles either sign of lambda, and every prime factor of B, including 2.

For each lag t<=s, the Pascal submasks in the exact joint decoder only query the low r+1 bits of n+t. The same iid suffix, including the first odd position and divided even inputs before it, can be used for all lags; independent suffixes per lag would not preserve the joint law. Consequently storing n mod P and running that shared decoder is sufficient. A linear realization for all forecast events can use the P basis states of the cyclic permutation. For deterministic phase states the single largest-lag sequence already requires P distinct states, since identifying any two phases would identify their entire translated future. When q=1/2 the marked read is constant; if p is rational and biased, the same argument gives rank P for the parity read instead, with lambda=1-2p. For arbitrary real lambda, the determinant is a nonzero polynomial in lambda at each fixed r, so the full-rank conclusion holds outside a finite algebraic exceptional set at that r, and holds at every r for transcendental lambda.

No iid transfer to prime gaps is used. The exact deterministic gate and XOR remain valid on a certified cap-two prime cone, but the probability rank theorem is about the stated iid law. The reusable comparison is the unique highest mark: it makes an otherwise dense forecast matrix a permutation after integral reduction.

Replay: `node research/hadamard_gilbreath_full_dyadic_hankel_rank_20261214.cjs`. It checks 8,488 literal cap-two folds and 30 finite-field rank certificates.
