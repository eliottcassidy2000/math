# A sharp Fourier barrier for sparse-prime cyclic generator tests

**PROVED** as finite harmonic analysis; the prime consequence is
**conditional on Dirichlet GRH**. The
[generator sieve](dirichlet_grh_cyclic_artin_generator_sieve_20261210.md)
uses a lower Fourier test rather than the exact indicator. There is
an inherent linear cost in the number of distinct prime factors,
and a simple linear test nearly attains it when their reciprocal
sum is small.

Let G be finite abelian and C cyclic of order n>1 and index I.
Write k=ω(n), S=sum_(r|n and r prime) 1/r. Let f be any real
minorant of the generator indicator, with positive mean μ and
normalized Fourier algebra norm ||f||_A=sum |f̂(χ)|.
Then
```text
||f||_A / μ ≥ I(k+1).
```
When S<1 an explicit minorant has ratio
```text
I (k+1−2S)/(1−S).
```
For k=1 these coincide. For S=o(1) they agree in relative error
O(S), with no restriction on I or on how k grows.

## 1. Put a nearly unbiased measure entirely on bad elements

On C, average the k uniform subgroup measures on C^r over
prime divisors r of n, each with weight 1/k. The result ν_C is
supported on nongenerators. At a nontrivial character of C its
expectation equals 1/k if the character has prime order dividing n,
otherwise zero: the subgroup C^r annihilator has order r and
contains only the identity and the r-characters.

If I>1, let ν be the mixture of ν_C with the uniform measure on
G\C, with respective weights
```text
α = k/(Ik+I−1),  1−α.
```
It is still supported entirely on bad elements. For a nontrivial
character trivial on C the expectation is
α−(1−α)/(I−1)=−1/(Ik+I−1), because its mean on G is zero.
For a character nontrivial on C, the uniform measure on G\C
has mean zero too, so the expectation is either zero or α/k.
For I=1 just take ν=ν_C, giving the same maximum absolute
coefficient 1/(Ik+I−1). Since f≤0 on the support of ν,
Fourier inversion and the triangle inequality give
```text
0 ≥ E_ν f ≥ μ − (||f||_A−μ)/(Ik+I−1).
```
This proves the stated bound for **any** minorant, including
ones that are negative outside C or not symmetric in the
generator labels.

## 2. Linear lower test and the GRH consequence

Take f=1_C−sum_(r|n prime)1_(C^r). It is one at generators
and nonpositive at other elements of C, zero outside. Its mean is
(1−S)/I. On characters trivial on C its coefficient is the mean;
on characters restricting to a nontrivial order-r character
it is −1/(Ir); all remaining coefficients vanish.
There are I extensions per character of C. Thus the Fourier
norm is (1−S)+sum_r (r−1)/r=k+1−2S, as asserted.

In the same abelian cyclotomic realization of conductor modulus q
as the prior [smoothed explicit formula](https://github.com/eliottcassidy2000/math/commit/74ee4b1ccd3ed43e4bb064bf6346a495479646c8),
under Dirichlet GRH this minorant gives a prime generating C
in (x/2,x) once
```text
x ≫ I² ((k+1−2S)/(1−S))² log²(2q),  provided S<1.
```
In particular bounded-away-from-one S gives only a quadratic penalty
in k+1, compared with 4^k for the exact indicator. The finite
barrier concerns the ratio of the mean to a uniform Fourier
L¹ error budget. It is not a lower bound for the least prime
itself or for methods that use character cancellation beyond
that budget.
