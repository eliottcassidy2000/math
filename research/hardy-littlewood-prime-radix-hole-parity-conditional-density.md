# The prime-radix joint hole has a parity-dependent density ratio

In the [four-column radix construction](https://github.com/eliottcassidy2000/math/blob/6e4f8d351f736d35b72d8fbfa2ec582da3c4e48a/research/hardy-littlewood-joint-digit-hole-at-two-actual-prime-radices.md), allow **any** positive integer R. Use 4R binary positions, exactly 2R ones, and the same CRT conditions on B,S,P,Q. Denote the distinct prime-mark events by A and B' respectively. The exact count among the binomial(4R,2R) words is
```
A:          Σ_(a=0)^R binom(R,a)^4
B':         binom(2R,R)^2
A and B':   0                           for odd R
            binom(R,R/2)^4              for even R.
```
Consequently, as R grows through even integers, the joint probability is asymptotic to **twice** the product of the individual probabilities. Through odd integers that ratio is exactly zero. The separate probabilities have the same asymptotics on either parity:
```
Pr(A)   ~ 2/(π R),
Pr(B')  ~ sqrt(2/(π R)).
```

## Proof

The first prime mark is equivalent to c₀=c₂ and c₁=c₃ because P>2R² and B²≡−1 mod P. These common counts sum to R; each choice of a gives four binomial factors, two at a and two at R−a. The second prime mark is equivalent to choosing exactly R positions of each parity, since Q>2R and B≡−1 mod Q. The two tests together force c_i=R/2 for all four columns. The fixed suffix preserves these equivalences and contributes no combinatorial weight.

Stirling gives binom(4R,2R)~16^R/sqrt(2πR), binom(2R,R)~4^R/sqrt(πR), and on even R, binom(R,R/2)^4~16^R·4/(π²R²). For the remaining sum use the uniform Stirling expansion on |a−R/2|≤sqrt(R)log R:
```
binom(R,a)^4 = (1+o(1)) 16^R · 4/(π²R²) · exp(−8(a−R/2)²/R).
```
The complement is negligible by the binomial Gaussian tail bound, and the Gaussian sum on either integer or half-integer lattice is asymptotic to sqrt(πR/8). Substitution gives the two marginal asymptotics and ratio 2 in the even case.

The original finite actual-twin witnesses illustrate odd R=1 only. These counts concern the full integer histogram fiber, not how many of its words are twin starts. They explain why replacing the two local tests by independent marginal counts can err in either direction, even in large balanced fibers.
