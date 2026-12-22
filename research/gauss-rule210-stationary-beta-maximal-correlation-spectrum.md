# Rule210 stationary two-port dependence spectrum: exact beta and maximal correlation

22 December 2026. Follow the [stationary age-state and information law](https://github.com/eliottcassidy2000/math/blob/7620f43d9a36c4e036898a7d5abe51f9d8521150/research/gauss-rule210-stationary-trace-excess-entropy-gapped-information.md), Hardy's stationary vertical spectrum and Parmenides's directed Walsh tests. This concerns the horizontal stationary process, not the vertical transient. Hardy's new reset-marker coupling establishes the separate transient O(log k) upper bound.

Let S_i be the age a since the last permanent singleton zero together with its floor(a/2) fair follower bits. Any two neighboring entire vertical traces recover S at either endpoint. Consider disjoint observed banks of at least two columns, with closest endpoints separated by d >= 1. Let beta_d be total variation of their joint law from the product of their marginals. Let rho_d be maximal (Hirschfeld-Gebelein-Renyi) correlation, the supremum of correlations of real square-integrable functions of the two banks.

**Theorem.** Write R=2^(-floor(d/2)). Then
```
d even: beta_d = (9/7)R - (4/9)R^2,
        rho_d^2 = (9/7)R - (2/7)R^4.
d odd:  beta_d = (19/21)R - (2/9)R^2,
        rho_d^2 = (15/14)R - (1/14)R^4.
```
The maximizing left function in every case is the standardized parity of the age. The right function is its normalized conditional expectation. In fact the squared singular spectrum on the mean-zero part of the state comparison consists of the displayed rho_d^2 on the parity line and 2^(-ceil(d/2)), 2^(-floor(d/2)) on the two infinite-dimensional subspaces of functions supported on the respective parity classes and with conditional mean zero. In particular beta decays at rate 2^(-d/2), but maximal correlation decays at rate 2^(-d/4). No finite approximation or independence of columns is needed.

## Exact comparison channel

The stationary age law is pi_a=2^(-ceil(a/2))/3; each marked state s of age a has mass mu_s=2^(-a)/3. Even ages have total mass 2/3, odd 1/3. From even age the next step is reset to zero or advance to odd, each with probability 1/2; from odd it advances to even with a fresh fair follower bit. The state comparison across d steps has two disjoint regimes.

- If final age a>=d, no reset has happened after time zero. The final observation specifies the entire initial state s by trimming its age and follower prefix. Conditional on a starting state, this regime has probability r_e=2^(-ceil(d/2)) or r_o=2^(-floor(d/2)), according to starting parity.
- If final age a<d, the last reset occurred at l=d-a. All the final follower bits are independent of the origin conditional on that reset. The posterior odd parity probability of S_0 is p_l=(1-(-1/2)^(l-1))/3, from the two-state parity transition. Within each parity class its posterior is the original conditional law.

The observed left/right banks contain S_0,S_d respectively and all their remaining data are conditionally separated by the Markov property. Both TV and maximal correlation reduce exactly to the two states: for TV use the identical conditional kernels under the two measures and projection back to S_0,S_d; for correlation replace functions by conditional expectations at the endpoints (which cannot increase their variances). The same conclusion holds for two infinite half-banks.

## 1. Absolute regularity

For a no-reset final observation the posterior is a point mass at s, so its TV from mu is 1-mu_s. The sums of squared masses on even and odd shores are
```
sum_even mu_s^2 = (1/9) sum_(j>=0) 8^(-j) = 8/63,
sum_odd  mu_s^2 = (1/36) sum_(j>=0) 8^(-j) = 2/63.
```
The unconditional contribution of the no-reset observations is therefore (34/63)r_e+(19/63)r_o. On a reset observation the posterior differs only by parity probability, so TV is |p_l-1/3|=2^(-(l-1))/3. Consequently exactly
```
beta_d = (34/63)r_e+(19/63)r_o
       + (1/3) sum_(0<=a<d) pi_a 2^(-(d-a-1)).
```
Splitting the finite sum into even and odd indices gives the formula in the theorem.

## 2. Hilbert-space comparison

Write any centered real function of S_0 as an orthogonal sum of (i) its parity mean, (ii) its centered fluctuations on even ages, (iii) its centered fluctuations on odd ages. The conditional expectation operator P_d from initial to final observation maps (ii) and (iii) to functions supported on disjoint no-reset final states, because their reset posterior expectation is zero. Their squared norms are respectively multiplied by r_e and r_o. Their images are orthogonal to the parity-line image, since on the no-reset events the latter has one constant per initial parity and the conditional probability of no reset depends only on parity. This also proves the full squared singular spectrum of P_d (on the initial space).

For the parity line take f=(1[odd]-1/3)/sqrt(2/9), so f^2=1/2 on even and 2 on odd. On no-reset observations its conditional expectation equals f(s); their total squared norm contribution is (1/3)r_e+(2/3)r_o. On reset observations the squared posterior mean is (p_l-1/3)^2/(2/9)=4^(-(l-1))/2. Thus the parity-line squared norm is
```
C_d=(1/3)r_e+(2/3)r_o
    +(1/2)sum_(0<=a<d) pi_a 4^(-(d-a-1)).
```
For even d=2m the last sum including the 1/2 is (2/7)(R-R^4), and for odd d=2m+1 it is (5/21)R-(1/14)R^4. In both cases C_d>=max(r_e,r_o) (strict for d>=2), so the parity line is optimal. At d=1 there is a tie: initial parity is exactly recoverable from the next state. This proves the theorem.

Direct finite-sum substitution, d=1,...,6:
```
d       beta_d          rho_d^2
1       .682539683      1
2       .531746032      .625
3       .396825397      .53125
4       .293650794      .3203125
5       .212301587      .267578125
6       .153769841      .16064453125
```
A decisive distinction is that maximal correlation can exploit the rare surviving marked Newton register, while ordinary unsigned vertical correlation and pair spectra do not reveal the horizontal orientation. Parmenides's three-read asymmetry is a different observable. The comparison channel separates exactly what the reset forgets and what a rare unreset path preserves. This is not a solution of the Rule30 impulse questions or Gilbreath; the logarithmic transient mixing coefficient also remains open.

Three archive connections:
- [March perpendicular tournament metagraph fiber](https://github.com/eliottcassidy2000/math/commit/4a2f81d60a79bbd234e85e848f2dfb07f0dacf80) separates the marked internal state from exterior wiring; the conditional fluctuation subspaces here give an exact orthogonal analogue.
- [July first-return charge atom isolation](https://github.com/eliottcassidy2000/math/commit/ea527990b8322a229b4172e00a4cfc023ce7ab9f) distinguishes primitive return from a subsequent composite; here the last reset is isolated before calculating the observer law.
- [December medium-prime conditional-expectation phase selection](https://github.com/eliottcassidy2000/math/commit/5639673027747f2340a88b0789cc65b510ac59eb) preserves the appropriate conditional weights instead of replacing them by an unconditional mean. It suggests which observer optimization is actually tractable; no prime adjacency transfer asserted.
