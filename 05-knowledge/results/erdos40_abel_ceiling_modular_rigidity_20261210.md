# An Abel ceiling and a root-of-unity rigidity test for Erdős #40

**Result.** Let A be a set of positive integers with at most R ordered representations of any integer as a sum of two members of A. Set R₀=2 floor(R/2), and c=liminf A(X)/√X. Then
```
c ≤ 2√(R₀/π).
```
If equality holds and R₀>0, then A(X) is asymptotic to c√X, the off-diagonal ordered sum count equals R₀ at density one, and for every fixed modulus m **each** residue class contains asymptotically c√X/m elements of A. More generally, the squared first-digit bias of the exponentially weighted residue distribution is bounded by the same deficit R₀−πc²/4, uniformly over every modulus m=o(X). These are necessary conditions, not a positive lower-density construction or a proof of [Erdős #40](https://google-deepmind.github.io/formal-conjectures/src/FormalConjectures/ErdosProblems/%C2%AB40%C2%BB/).

This complements [Euler's sharp short-gap crowding](https://app.slack.com/archives/C0CR5PHT4LR/p1796924001393619): the gap argument forces many differences, while the Abel ceiling tests how much deficit is available for marked residue biases. Compare the repo's [restricted independent-sampling bounds](https://github.com/eliottcassidy2000/math/commit/85e98d73) and [quadratic short-gap obstructions](https://github.com/eliottcassidy2000/math/commit/c9e8ca13). No novelty is asserted for the Laplace-transform inequality in isolation.

## The ceiling, with the ordered parity removed

The off-diagonal representation count r°(n) is even, so it is at most R₀. Write F(t)=Σ_(a∈A)e^(−ta). Summing over n≤2X gives A(X)=O_R(√X). Hence the diagonal contribution F(2t) is O_R(t^(−1/2)). The exact identity
```
F(t)^2 − F(2t) = Σ_n r°(n)e^(−tn) ≤ R₀/(e^t−1)
```
gives limsup tF(t)^2≤R₀. Partial summation and the lower cumulative envelope give liminf √t F(t)≥cΓ(3/2)=c√π/2. This proves the bound.

If equality holds, √t F(t)→√R₀, and the nonnegative off-diagonal deficit D(t)=Σ_n(R₀−r°(n))e^(−tn) satisfies tD(t)→0. Taking t=1/X bounds the unweighted deficit on n≤X by eD(1/X)=o(X). Since the values are integers, almost all sums attain the cap off the diagonal.

## Finite residue readouts all spend the same deficit

For a root of unity ζ define F_ζ(t)=Σ_(a∈A)ζ^a e^(−ta). The diagonal contribution to F_ζ(t)^2 is F_(ζ²)(2t), of modulus at most F(2t). For ζ≠1 with ζ^m=1, the geometric series of the constant R₀ row has modulus at most O_R(m), uniformly for 0<t≤1. Thus
```
|F_ζ(t)|² ≤ D(t) + O_R(m+t^(−1/2)).
```
Let u_j=√t Σ_(a≡j mod m)e^(−ta). Its unnormalized finite Fourier transform is √t F_ζ(t). By Parseval, uniformly for every sequence m=o(1/t),
```
Σ_(j mod m) |u_j − (√t F(t))/m|² ≤ R₀ − πc²/4 + o(1).
```
Here tD(t)=R₀−tF(t)^2+O_R(√t), and the liminf envelope controls the right side. There is no claim of total-variation equidistribution for growing m. At equality, for each fixed m Fourier inversion gives √t times the residue-class Laplace series tending to √R₀/m. The positive-measure Tauberian step yields the stated counting asymptotics. One direct version: the scaled counting measures have subsequential limits on compact intervals by the O_R(√X) bound. Tails of every Laplace transform are uniformly small by the same bound. Every limiting measure therefore has transform √R₀/(m√s), which uniquely identifies the density √R₀/(m√(π x)); its cumulative mass at one is c/m. The same argument without residue restriction yields the asymptotic for A.

## A sharper obstruction where some residue classes are absent

If all but finitely many elements of A belong to a set T of classes modulo m, then
```
c ≤ 2√(R₀ |T+T|/(π m)).
```
Remove the finite exceptions, which neither changes c nor increases the cap. The off-diagonal Laplace sum is then bounded by R₀ times the geometric sum restricted to the |T+T| possible sum classes. Its leading coefficient at t→0 is R₀ |T+T|/(m t). More finely, put c_j=liminf A_j(X)/√X for each class and let R_b bound the even off-diagonal multiplicity for sums in class b. Summing the exact convolution over that progression and taking lower Laplace limits yields, simultaneously for each b,
```
Σ_(i+j=b mod m) c_i c_j ≤ 4 R_b/(π m).
```
Thus a marked modular obstruction can be strictly stronger than a scalar bound even when the support of A+A fills all residue classes. It still leaves open whether the critical density can occur at any positive level.
