# Oscillatory summation shortens the critical Pell bank logarithm

Extend [Hardy’s sampled Mellin calculation](./hardy-erdos367-uniform-bank-post-gamma-joint-window.md) for the uniform M-arm bank in the marked clock. Let h=-log r and a=pi²/log B. At the critical tube power kappa=1/2 the discrete upper bound improves from
`O(h^(3/2) M^(-1) [1+log(1/(hM))])`
to
```
O(h^(3/2) M^(-1) [1+log M]).
```
Use the smaller of these bounds where hM<=1/2. For 1/2<kappa<1, a parallel upper bound is
```
O(h^(kappa+1) M^(2kappa-2)).
```
This improves the absolute-tail bound O(h^(3/2)/M) when hM²→0. In both statements also include the unchanged Gamma contribution O(M^(kappa-3/2) exp(-aM)), negligible in the post-Gamma window of Hardy’s result. These estimates do not identify the exact critical minimax order.

## Retain the phase of Gamma, not just its magnitude

Write u=kappa+1 and t=2 pi k/log B for k>0. In Hardy's Poisson sum, for each nonzero dual integer m,
```
Gamma(u-it) (1+2 pi i m/h)^(-u+it)
```
is the product of a constant depending on m,h, a nonincreasing exponential in t after cancellation of exp(-pi t/2), a linear phase in t, and the shared oscillatory Gamma phase. More explicitly the modulus of the constant is at most C(h/|m|)^u, and the remaining exponential has form exp(-d_m t) with d_m=pi/2+arg(1+2 pi i m/h)>=0. The normalizer is bounded above and below by positive constants. The [complex Stirling expansion](https://dlmf.nist.gov/5.11.E3) makes the Gamma phase -t log t+t plus a constant, with a relative O(1/t) error after exponentiation and the main magnitude t^(u-1/2) exp(-pi t/2). Likewise the explicit rational transfer in the Cantor formula has a constant times k^(-2) plus O(k^(-3)). These two errors can be summed absolutely after retaining k=ell M: they cost O(h^u M^(kappa-5/2)), since kappa<1 and sum |m|^(-u) converges.

On a dyadic block L<=ell<2L the remaining phase, uniformly over observation phase and m, is
```
 -(2 pi M/log B) ell log ell + a linear function of ell.
```
Its second derivative has absolute value comparable to M/L. The standard second-derivative exponential-sum estimate, also on every subinterval of the block, gives O(sqrt(ML)+sqrt(L/M)). Use the trivial O(L) below L=M. The amplitude in ell is a constant times ell^(kappa-3/2) exp(-d_m (2 pi M/log B) ell), nonincreasing, so partial summation gives the block bound
```
C (h/|m|)^u M^(kappa-3/2)
  min(L^(kappa-1/2), sqrt(M) L^(kappa-1)).
```
No estimate depends on the observation phase. For kappa=1/2 the blocks below M contribute O(1+log M) and above M have a summable geometric decay. For 1/2<kappa<1 both tails are dominated by L near M, with sum O(M^(kappa-1/2)). Finally sum |m|^(-u), which converges. The negative bank frequencies are conjugates. This gives the stated uniform estimates.

The gain comes from retaining one shared phase after the dual sum is marked; taking absolute values first loses it. This is an upper bound in a joint limit of the post-coupling profiles, not an unrestricted Erdős #367 bound.
