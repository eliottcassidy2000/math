# A shrinking mark depth changes the large-load partition

In the limiting marked-spine process take the mark depth to be t=b/x, with 0<b<∞ fixed, and condition on total side load S>x as x→∞. Put λ=π² and c=2λb. Then
```
Pr(S>x) ~ (4b+4λb²) exp(−λx)/x.
```
The decreasing side loads divided by S converge in ℓ¹ to a **finite** random partition of one. This differs from the infinite PD(0,2) partition at [fixed positive depth](https://github.com/eliottcassidy2000/abstract-structures/blob/27eb91f2aa1a0e4d35644331980e6102169ad2f8/research/project03-large-total-spine-poisson-dirichlet-law.md). The model is already in its marked-spine scaling limit; there is no claim of uniformity for finite discrete trees or of transfer to the arithmetic shtuka.

## The partition law

Write h(a)=2(1−e^(−ca))/a for a>0. Draw a positive integer n and n fractions a_i summing to one. In exchangeable order their joint law has the simplex density
```
(∏_(i=1)^n h(a_i)) / [n! (2c+c²)]
```
with respect to da_1···da_(n−1), then sort. For n=1 the formula gives an atom of mass 2(1−e^(−c))/(2c+c²) on the single-piece partition. This mass tends to one as b tends to zero. For any fixed b it is positive, so this cannot be PD(0,2).

## Proof

Use the independent spectral modes and write G for the j=0 total and W for the rest. The j=0 load is a sum of two independent variables, each equal to zero with probability z=(1−t)² and Exp(λ) otherwise. Consequently
```
Pr(G>x) = exp(−λx)[2z(1−z)+(1−z)²(1+λx)].
```
This gives the asserted leading term. Also W→0 even under the exponential tilt at λ: for any fixed η<9λ the sum of the log moment generating functions is O(t), using summability of the reciprocals of the higher eigenvalues. Choose η>2λ. The probability W>x/2 is then O(exp(−ηx/2)), negligible compared with Pr(G>x). For W≤x/2 the displayed exact formula bounds Pr(G>x−W)/Pr(G>x) by exp(λW). For each ε>0 the expectation of this bound on W>ε tends to zero (use the moment at η and W→0). On W≤ε the tail ratio is squeezed between 1 and exp(λε). Thus Pr(S>x)~Pr(G>x), and even the conditioned event S>x differs from G>x by relative probability o(1), since G≤S. Under G>x the higher-mode total is independent and tends to zero, so dropping those modes does not change the ranked limit in ℓ¹.

The first-mode jumps form a finite Poisson process. After dividing by x their intensity on a>0 is e^(−λxa) h_x(a) da with h_x(a)=2(1−e^(−c_x a))/a, where c_x=xλ[(1−b/x)^(−2)−1]→c. The total intensity is 2 log((1−b/x)^(−2))→0. The Poisson density for n jumps in exchangeable order carries the factor 1/n!. At sum s>1 the remaining exponential factor is e^(−λxs), common to all splittings. Integration over s>1 therefore takes the simplex density at s=1 and multiplies by e^(−λx)/(λx) to leading order. To justify interchanging n and the boundary limit, h_x is uniformly bounded by a constant B; the integrated simplex density at s is bounded by B^n s^(n−1)/(n−1)!, even before the 1/n! factor. The sum is bounded by B e^(Bs), integrable against the rescaled endpoint exponential for large x. This also gives tightness of the number of pieces and hence ℓ¹ convergence after normalization and sorting.

For an independent normalization check, the Laplace transform of h is 2 log(1+c/u). Summing the n-fold convolutions with factors 1/n! yields transform (1+c/u)² after including the n=0 atom. Away from zero its inverse is the density 2c+c²s; evaluating at s=1 gives the denominator above and recovers the same load-tail amplitude.

## Position mark

For each limiting piece of size fraction a, the original spine attachment depth R has a nontrivial coordinate V=xR in [0,b]. Conditional on the fractions these coordinates are independent and have density
```
2λa exp(−2λav) / (1−exp(−2λab)),  0≤v≤b.
```
Indeed the spatial factor in the first-mode rate is minus the r-derivative of exp(−λ y/(1−r)²), where y is the unscaled jump size. With y=xa and r=v/x, its normalized restriction to [0,b] gives the stated limit. Thus a partition records the loads but not their attachment coordinates; the latter must be kept separately, like the [mark in the endpoint local law](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md).
