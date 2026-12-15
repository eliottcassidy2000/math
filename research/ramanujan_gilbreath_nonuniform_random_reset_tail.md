# Restricted random reflection resets: the width-two bank controls the exponential tail

In the [bounded ledger](https://github.com/eliottcassidy2000/math/blob/1f2d825a1b034113f7f0054d0f79344796e3f056/research/gilbreath-hole-ledger-bounded-reflection-register.md), take independent identically distributed positive centers supported on a fixed gcd-one alphabet in [1,A], with A>=2. This extends the [uniform full-alphabet baseline](https://github.com/eliottcassidy2000/each-problem/blob/47e5e11018d84efc28e7f0a3109157dd6403fc7c/gilbreath/random-bounded-register-parity-collapse.md). The gcd-one reset exists by the [restricted-center theorem](https://github.com/eliottcassidy2000/math/blob/75bfb36a16860bd5443a736f5d890d3e1138a3bf/research/weil-gilbreath-bounded-fold-address-gcd.md) or the [independent minimal-interval proof](https://github.com/eliottcassidy2000/math/blob/17815fcee8eaecadf9eaf3dbf30ff7a497626ad5/research/ramanujan_gilbreath_restricted_centers_gcd_reset.md).

Let T be first time the full interval's image has width one in address order. At each fixed time reversal does not change the law of the input word, so the tail probabilities are also those of first chronological parity reset. Let K_w be the substochastic matrix on intervals of width w, retaining only folds that preserve width. Then
```
lim Pr(T>n)^(1/n) = spectral radius(K_2).
```
Indeed the nonabsorbed transition matrix is block triangular by width. Every word preserving a width-w interval must act isometrically at every letter: its width can only decrease, and a center strict inside a real interval strictly contracts its width. Therefore it also preserves any one chosen width-two subinterval. Taking maxima of the row survival sums for words of length n yields ||K_w^n||_infty <= ||K_2^n||_infty. The finite-matrix spectral radius formula gives the upper exponential rate. Conversely, each width-two interval starts inside the full interval and stays inside its image after any word, so its survival rate is a lower bound. A finite reset word of positive probability gives spectral radius less than one, by independent disjoint blocks. Correlations in the centers, and actual prime rows, are not covered.

## Two adjacent centers at the high end

For equally likely centers A-1 and A the rate is exactly
```
cos(pi/(2A-1)) = 1 - pi^2/(2(2A-1)^2) + O(A^(-4)).
```
The width-two intervals have left endpoints j=0,...,A-2. The two surviving acts on j are the involutions j↦A-2-j and j↦A-3-j, the latter undefined (death) at j=A-2. Following the colored reflections produces the path A-2,0,A-3,1,A-4,2,...: at its initial end one half-step kills, and at its final end one half-step is a loop. With N=A-1 states numbered by i=1,...,N along that path, the eigenfunction sin(i*pi/(2N+1)) has the zero ghost value at i=0 and equal values at i=N,N+1. The interior recurrence has eigenvalue cos(pi/(2N+1)); strict positivity pins it as the Perron eigenvalue. For A=2 this is the one-state matrix [1/2]. A gcd-one alphabet with only two letters can therefore have a quadratic exponential time scale, despite the linear shortest word and the linear time scale for the uniform full alphabet.

For the isolated width-two stage the expected survival time from the reflecting end is N(N+1): the Poisson equation has solution m_i=i(2N+1-i) with m_0=0 and m_(N+1)=m_N. This is a statement about that starting interval, not an equality for the whole register's mean. Since the whole interval contains it pathwise, it is also an unconditional lower bound for the whole-register mean in the two-center example.
