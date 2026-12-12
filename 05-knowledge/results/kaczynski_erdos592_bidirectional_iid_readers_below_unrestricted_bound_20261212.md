# Bidirectional mixed i.i.d. readers cannot reach 29/44 on the Darby shift cone

> **Superseded as a capacity bound.** [The subsequent Ramsey–Kallenberg and Ferrers argument](https://github.com/eliottcassidy2000/math/commit/aba26d3fe2672a4e3d3db45595bb9f6835afa6d5) proves the exact unrestricted isolated capacity 28/43, even with arbitrary correlations. The local reciprocal-wedge inequality below remains valid. In particular the final paragraph is only a consequence of the weaker certificate, not a proposed route around the now-exact bound.

2026-12-12. Following [Shannon's exact oriented frontier and bidirectional budget](https://github.com/eliottcassidy2000/math/commit/9be38612a22521801ab1867efeb90da3ddcae9df), retain its undirected triangle bound **and** charge the directed paths created by incident doubled pairs. This proves coverage **strictly below 822/1250 = 0.6576**, even with bidirectional pair choices and global mixtures of pair-conditioned i.i.d. readers. The general shift-cone upper bound 29/44 is about 0.65909. This is a strict separation of bounds, not a proof that an unrestricted reader attains 29/44 and not a solution of Erdős #592.

## A directed triple surcharge

Use Shannon's notation: m is a single ordered pair's omission probability, h is the probability of two consecutive omissions on three i.i.d. labels. The optimal extension to shift edges gives spoke and base probabilities 1-m and 2m-h. In a fixed conditional kernel, let B(x,y) be the probability of both directions, S(x,y) that of exactly one, and U=B+S the undirected support. Both B and S are symmetric. Conditional on the labels, different unordered pairs are independent. A global latent variable may select the kernel: all averages below include this common choice. Put D=E B, s=E S=2m-2D, t=triangle density of U averaged over the global variable, and let b(x), z(x) be the B- and S-degrees in the chosen kernel at the chosen label.

For a realized triple, let P be its number of directed two-step paths, T its undirected triangle indicator, H its number of wedges in which both edges are doubled, and M its number of wedges with exactly one doubled edge and one single edge (ignore the other pair of the triple). Then
```
P >= T + (5/3) H + (2/5) M.
```
Indeed with exactly two support edges the minimum P is 0, 1, 2 for respectively 0, 1, 2 doubled edges. With all three support edges, the minima are 1, 2, 4, 6 for respectively 0, 1, 2, 3 doubled edges. The all-single row follows by the transitive/cyclic alternatives. One doubled edge gives at least two paths: a transitive orientation has one path and adding the reverse creates at least one more, while if the original orientation is cyclic it already has three. In the two-doubled row their common endpoint contributes two paths and the remaining arc contributes two others. The zero- and one-support-edge rows contribute nothing.

Expected path count is 6h, expected H is 3E[b²], and expected M is 6E[bz], by pair independence conditional on the center and kernel. Hence
```
h >= t/6 + (5/6) E[b²] + (2/5) E[bz].
```
This surcharge recovers more than the average bidirectionality: the variance and covariance refer to degrees measured at the **same** central label and in the same kernel.

## One scalar inequality covers arbitrary global mixing

For v=Var(b), since 0<=z<=1, Cauchy–Schwarz gives E[bz]>=Ds-sqrt(v s(1-s)). Completing the square yields
```
(5/6) E[b²] + (2/5) E[bz]
  >= (5/6)D² + (2/5)Ds - (6/125)s(1-s).
```
Shannon's supporting chord (from [Razborov's triangle-density theorem](https://people.cs.uchicago.edu/~razborov/files/triangles.pdf)) is
```
t/6 >= (11/18)m - 1/6 - (11/36)D.
```
Its form is linear in the density, so it applies after mixing. If both edge types have coverage at least e>=1/2, set x=1-e. Then m<=x, D<=m. The two lower bounds on h give
```
2m-h <= (25/18)m + 1/6 + (11/36)D
         - (5/6)D² - (2/5)D(2m-2D)
         + (6/125)(2m-2D)(1-2m+2D).
```
For fixed D this is increasing in m on the feasible interval up to x: its derivative is 25/18 - (4/5)D + (12/125)(1-2s) > 0 using D<=1/2 and 0<=s<=1. Substitute x for m and maximize the resulting concave quadratic over all real D. With
```
b0 = 11/36 - 12/125 - (52/125)x
```
the upper bound becomes
```
(25/18)x + 1/6 + (12/125)x(1-2x) + (750/676)b0².
```
At e=822/1250 and x=214/625 this is exactly 300054121/456300000, smaller than e by 8759/456300000. Thus e is impossible.

The distinction is operational: adding reciprocal arrows does not suffice to approach the unrestricted upper bound within this model. Any reader exceeding the certificate must depart from the pair-conditioned i.i.d. model (for example through pair-choice dependence not explained by one global variable and i.i.d. vertex labels), or from the assumed stationary kernel representation of the ordinal construction. This does not rule out such a reader.

## Archive connections

- [Fibonacci carry automata](https://github.com/eliottcassidy2000/math/commit/7e36e381617cd13a1d1f9376264ccf21f7e5e315): keep the shared central state before summing, just as the square here is the mean of a conditional degree squared.
- [Weil-pairing graph critical groups](https://github.com/eliottcassidy2000/math/commit/9a7b44009ae0c8cdf53066bdeac3702295f69596): a coarser aggregate does not capture the extra contribution of the doubled stratum; use a second readout alongside the projection.
- [Punctured Pascal cubes](https://github.com/eliottcassidy2000/math/commit/2f136c6bb5663887ce0b649e779664e2d117dfb7): finite local patterns admit a separate repair charge; here the 64 arc masks collapse to support-and-double rows before the analytic bound.
