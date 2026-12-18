# Best N individual characters: the sharp squared-error tail

Use the positive Fourier coefficients (a_j) of the [quadratic digit and parallel-twin sieve forecasts](https://github.com/eliottcassidy2000/abstract-structures/blob/bd53b148e0bba340bd3646343037a5a09b553067/abstract-concepts/five-phase-sieve-largest-fourier-coefficient-mass.md), with the same allowed primes and the constant coefficient 1. Write (a_j^\downarrow) for the decreasing sequence. With (A_Q=L(1,\chi_4)E_Q/2) and (A_T=E_T/4), in the notation of that paper,
```
quadratic:     a_j^↓ ~ A_Q/j,             sum_(j>N) (a_j^↓)^2 ~ A_Q²/N;
parallel twin: a_j^↓ ~ A_T log j/j,        sum_(j>N) (a_j^↓)^2 ~ A_T²(log N)^2/N.
```
Thus ranking arbitrary individual characters, rather than retaining complete reduced denominators, has the displayed sharp mean-square error by Parseval. These are forecast coefficients, not errors in actual prime estimates.

## A complex Tauberian step gives the counting function

Write (F(s)=\sum_j a_j^s). The starting Euler factorization is
```
F(s)=ζ(2s−1)^(I(s)/2) L(2s−1,χ₄)^(I(s)/2) E(s)  (quadratic);
F(s)=ζ(2s−1)^I(s) E(s)                        (parallel twins);
I(s)=∫_0^1 (2+2 cos(2πx))^s dx.
```
The factorization holds locally with analytic remainder across the line Re s=1 away from s=1. Indeed on complex compacts in Re s>3/4 the local mesh error is O(p^(−2 Re s)): the integrand has uniformly bounded variation there, including at its quadratic zero. Removing the linear Euler terms leaves errors O(p^(−2 Re s)+p^(2−4 Re s)), summable on those compacts. Use the classical zero-free line for zeta and the fixed character L-function to choose local branches. Finite omitted primes change only the analytic remainder. Near s=1 in the closed right half-plane, setting w=s−1 gives
```
F(1+w)=A w^(−κ) [1+O(|w| log(1/|w|))],
```
where κ=1 or 2 and A=A_Q or A_T. In particular the variable exponent creates logarithmic lower terms; it cannot simply be replaced by an exact pole.

Put λ_j=−log a_j, excluding the single constant coefficient when λ occurs in a denominator. For κ=1, apply the local-pseudofunction form of [Wiener–Ikehara](https://arxiv.org/abs/1604.05069) to the Laplace–Stieltjes transform F of the counting measure at λ_j. After subtracting A/(s−1), its boundary is locally integrable: the only singular bound is O(1+|log |s−1||). Local integrability gives local pseudofunction behavior. Therefore N(u)=#{j: λ_j≤u}~A e^u.

For κ=2, first use the transform
```
G(s)=sum_(λ_j>0) e^(−sλ_j)/λ_j = ∫_s^∞ (F(z)−1) dz.
```
The integral for real s>1 identifies the holomorphic transform. Off 1 it extends locally across the boundary by taking a local antiderivative of the continuation of F−1. At 1 subtract A/(s−1). Integrating the error O((1+|log |w||)/|w|) along a radial path and a bounded-angle arc leaves O(1+log²(1/|w|)), which is locally integrable and dominates radial boundary approach. Hence the same theorem gives B(u)=sum_(0<λ_j≤u)1/λ_j~A e^u. Partial summation then gives N(u)=uB(u)−∫_0^u B(v)dv+1~A u e^u.

The two formulas are N(u)~A e^u u^(κ−1). Monotone inversion, squeezing between (1±ε) times the proposed magnitude to allow tied coefficients, yields (a_j^\downarrow\sim A(\log j)^{κ−1}/j). Integral comparison gives the squared tails above. The real-axis transform asymptotic alone supplies the largest-N total mass but does not justify this sharper coefficient counting; the complex boundary control is the additional step.
