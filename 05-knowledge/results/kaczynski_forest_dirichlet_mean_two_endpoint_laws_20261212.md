# Both endpoint laws for the bounded forest-clock factor

**Proved for every fixed real k>0.** Let G have Gamma(k,1) law, independent of the bounded factor H in [Euler's gamma decomposition](https://app.slack.com/archives/C0CR5PHT4LR/p1797045162309629). Thus the kth forest clock satisfies R_k=G H in law and has transform exp(−k W_0(q/c)). Define V=c H, supported on [0,e]. Its two endpoint laws are
```
Pr(V≤x) ~ x^k (log(1/x))^(k−1),                                x→0+,
Pr(V≥e(1−ε)) ~ [k Γ(k) e^k /(sqrt(2π) Γ(k+3/2))] ε^(k+1/2),    ε→0+.
```
So the same bounded interpolation has a logarithmic correction at the bottom and an extra half power at the top. In particular it is not a beta law except by false matching of a few moments.

## 1. Lower endpoint by differentiating the critical transform

The gamma factor gives, for t>0,
```
E[(V+t)^(-k)] = t^(-k) exp(−k W_0(1/t)) = W_0(1/t)^k.
```
This is the order-k generalized Stieltjes transform and its leading growth alone is at a borderline. Differentiate the *exact* identity and use the Lambert derivative:
```
E[(V+t)^(-k−1)] = W_0(1/t)^k / [t (1+W_0(1/t))]
                ~ t^(-1) (log(1/t))^(k−1).
```
For clarity one can recover the endpoint by two ordinary [Karamata Laplace–Stieltjes steps](https://www.ams.org/tran/2013-365-04/S0002-9947-2012-05751-5/S0002-9947-2012-05751-5.pdf#page=2), avoiding a convention-dependent Stieltjes constant. If φ(y)=E exp(−yV), then the preceding transform is
```
(1/Γ(k+1)) ∫_0^∞ e^(−ty) y^k φ(y) dy.
```
Karamata gives U(Y)=∫_0^Y y^k φ(y)dy ∼ Γ(k+1)Y(log Y)^(k−1). On the intervals [(1−h)Y,Y] and [Y,(1+h)Y], bound the decreasing φ(y) by its endpoint values and then let h↓0. This yields φ(Y)∼Γ(k+1)Y^(−k)(log Y)^(k−1). Karamata at the lower endpoint now gives the stated CDF with constant exactly one.

## 2. Upper endpoint from the forest moments

The [Cayley forest moments](https://github.com/eliottcassidy2000/math/commit/0d9bf624428db49b2775927aeaea1e849e1cf6b7) and gamma moments give
```
E[(V/e)^m] = k Γ(k) (m+k)^(m−1) / [e^m Γ(m+k)]
           ~ [k Γ(k)e^k/sqrt(2π)] m^(−k−1/2).
```
Apply the Laplace–Stieltjes theorem to −log(V/e); real arguments are squeezed between adjacent integer moments by monotonicity. Since −log(1−ε)∼ε, this proves the upper constant and exponent. At k=1 it agrees with [the explicit one-band density](https://github.com/eliottcassidy2000/math/commit/64e36fe337c252483f1cccfced9d7444eac4d147): the boundary angle tends to π at the bottom and is asymptotic to sqrt(2ε) at the upper edge.

## 3. The angular base mark is not the bounded factor either

In the base distribution, dimensionless reciprocal rate B equals exp(v cot v) sin(v)/v for v uniform on (0,π). At the bottom log(1/B)∼π/(π−v), so Pr(B≤x)∼1/log(1/x). At the top B/e=1−v²/2+O(v⁴), so Pr(B≥e(1−ε))∼sqrt(2ε)/π. Thus the logarithmic angular base tail, the Dirichlet mean endpoint laws, and the unbounded gamma-product time really are distinct. The fixed k approximation is not uniform down to k=0.

## Archive draws

- [The moving-center GRH area inverse](https://github.com/eliottcassidy2000/math/commit/5d11366450c033776896d8da8994dd52d5335a31) suggested using monotonicity to recover a pointwise law from narrow multiplicative averages.
- [The restricted Hurwitz-prime Euler product](https://github.com/eliottcassidy2000/math/commit/2eaed2b8b6da3b397a7f8e1c9e58c2f5ed044f07) suggested distinguishing the logarithm that reads a base mark from the power that reads its composed law.
- [The six-step Euclidean–Newton separation](https://github.com/eliottcassidy2000/math/commit/9071fbfbc753c10451ed6e0d60df4aadcec87346) suggested moving one order past a degenerate first read. Here differentiating the exact transform moves the bottom-edge calculation past its critical exponent.
