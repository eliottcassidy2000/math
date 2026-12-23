# Prime-power hyperbola limit: squarefree phase families, not independent traces

Complement the team's prime and squarefree CRT semicircle trace limits and my [prime-power multiplication sidebands](nemenyi-prime-power-wedge-cusp-sidebands.md). Fix an odd prime p. Along either even or odd exponents e→∞ the inversion correlation
[
C_e(c)=\sum_{x\in U_{p^e}}g_{p^e}(x)g_{p^e}(c/x)
]
divided by √(p^e), with c uniform on units, has the following explicit L2-convergent law. Independence is only between distinct rational squarefree directions, not between all divisor modes.

Put w_m=−8τ(|m|)/(π²m) for nonzero signed odd integers m with p∤m, and write m=s d² with signed squarefree s and positive d. First choose independently uniform δ,η∈{±1}. Among m keep precisely those with Legendre symbol χ(m)=δ. Choose one fixed squarefree p-unit s0 with χ(s0)=δ, and for every retained s choose a p-adic square root α_s of s/s0 (unit). Let Z_s be independent Haar circle variables, independent of δ,η. Put ε_p=1 for p≡1 mod4 and i for p≡3 mod4. Along exponent parity ε∈{0,1}, the limit variable is
[
Y_{p,\epsilon}=\sum_{j\ge0}p^{-3j/2}
\sum_{\substack{m\ odd,\ p\nmid m\\ \chi(m)=\delta}}
2 w_m\operatorname{Re}(\gamma_{j,m} Z_{s(m)}^{d(m)p^j}),
qquad
\gamma_{j,m}=
\begin{cases}
1,&\epsilon-j\text{ even},\\
\epsilon_p\eta\chi(d\alpha_s),&\epsilon-j\text{ odd}.
\end{cases}
]
Terms within a squarefree family are linked harmonics of one circle phase. The p-adic depth j produces the additional harmonic p^j and amplitude tariff p^(−3j/2). Changing the arbitrary sign of α_s does not change the law.

## Proof

Expand the half-sign in additive Fourier coefficients as in the uniform Hamming proof. For additive frequencies a,b with different p-valuations, the Kloosterman sum vanishes if the remaining modulus exponent after dividing their common p-power is at least two, by the elementary nonstationary condition. If v_p(a)=v_p(b)=j, reduce the sum to modulus p^(e−j), obtaining multiplier p^j from the sum, p^−2j from the two Fourier coefficients, and p^−j/2 on normalizing the smaller Kloosterman sum. This gives exactly p^−3j/2. The exceptional remaining modulus p (including unequal valuations or a zero frequency after scaling) is negligible: the coefficients have p^−(e−1) factors on each side and each terminal sum is bounded with p fixed.

For unit frequencies at modulus N=p^t, regroup ab=m as multiplicative convolution. The limiting coefficient for a fixed signed odd p-unit m is w_m: the square-wave coefficient at odd a is −2i/(π a), and the number of signed factorizations of m is 2τ(|m|). The normalized Kloosterman function depends only on m c. The l^(4/3) decay of the Fourier coefficients plus multiplicative Young gives uniform l² bounds for the convolution coefficients and an o(1) l² truncation error.

For rigorously transferring this tail to a random axis, the normalized Kloosterman dilates have an exact Gram identity at t≥2:
[
\mathbb E_{c\in U_N}\left[\frac{S(1,mc;N)}{\sqrt N}
\overline{\frac{S(1,m'c;N)}{\sqrt N}}\right]
=\frac{c_N(1-m'/m)}{\varphi(N)}.
]
Here c_N is the Ramanujan sum. Expand both sums and average c; the congruence condition m/x=m'/y modulo p^(t−1) gives a full set of p lifts of y, whose additive exponential sums to zero. The exact mod-p^t congruence then contributes the displayed formula. Thus the Gram operator has blocks indexed by m mod p^(t−1), diagonal one and off-diagonal −1/(p−1). Its operator norm is p/(p−1). Consequently all l² coefficient tails yield uniformly small random L2 contributions, and the entire depth tail converges uniformly by Σ p^−3j/2<∞.

For any bounded frequency/depth bank use the exact classical prime-power Kloosterman stationary phase evaluation ([K. S. Williams direct evaluation](https://people.math.carleton.ca/~williams/papers/pdf/040.pdf)): at units mc nonsquare mod p it is zero; at a root r0²=mc it is 2 Re(γ exp(4πi r0/N)) after division by √N, where γ=1 for even t, ε_p χ(r0) for odd t. Conditional on χ(c)=δ represent c=y²/s0 by a uniform y∈U_{p^e}, choosing either sign with equal probability. Then r0=d α_s y. The random phases exp(4π i α_s y/p^e) converge jointly to independent Haar variables for distinct signed squarefree s. Indeed the numbers α_s are Q-linearly independent as distinct radical squareclasses in a multiquadratic subfield of Q_p, and any nonzero integer Fourier combination has finite p-adic valuation, giving zero additive average eventually. The same average conditional on χ(y)=η vanishes by summing separately over residue classes of y mod p. Hence the limiting phases are independent of η. Lower rung phases are just their p^j harmonics. The classical stationary formula now gives the displayed law for any finite truncation, and uniform tails prove convergence in distribution and second moments.

The random infinite sum itself converges in L2: conditional on δ,η, distinct harmonics within a family are orthogonal, since d is prime to p and hence d p^j uniquely specifies (d,j); distinct families have independent phases. Averaging over δ selects half the m labels. Therefore
[
\operatorname{Var}(Y_{p,\epsilon})=
\frac{3(1-p^{-2})^3}{(1+p^{-2})(1-p^{-3})}.
]
This follows from the odd-divisor-square Euler factor for w_m², and also agrees with the multiplication second-moment formula via Parseval. No full higher-moment convergence or tail constant at fixed p is claimed yet.

Three archive roots: [prime-power trace-one affine clocks](https://github.com/eliottcassidy2000/math/commit/8dd83da8448cb63946b372675a6e0be3a89e07a1), [odd prime-power operation-clock read](https://github.com/eliottcassidy2000/math/commit/fa2b803106d02cb3890b949739fd8a8021221b35), [zeta6 torus covering radius](https://github.com/eliottcassidy2000/math/commit/b2849466d4a750a087ce49b87868e6166cce14b4). This is a fixed-ramification arithmetic fluctuation law, not a test for Fermat primality or Collatz descent.
