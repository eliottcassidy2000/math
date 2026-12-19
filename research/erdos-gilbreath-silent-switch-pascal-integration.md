# The four-state silent switch obeys Pascal integration

The [four-state adjacency fence](https://github.com/eliottcassidy2000/abstract-structures/blob/b21a2bf0fdbba721d6c54aecd18e10d21688ddd2/concepts/local-update-global-read/gilbreath-silent-vertex-four-states-exact-adjacency-price.md) puts exact compositeness conditions on neither, either, and both of two omitted sites. This note compares all four integer tapes and gives a relation valid for any symmetric two-site insertion, independently of a primality realization.

## Symmetric insertion law

Suppose that inserting both candidate sites cuts one half-gap into (a,b,a), so the four possible local lists are
```
neither:    (2a+b)
first only: (a,a+b)
second only:(a+b,a)
both:       (a,b,a).
```
Let r be the number of fixed half-gaps before this patch and let R(z) be the generating polynomial of the fixed suffix parity word, starting at exponent zero. Use ε=a mod 2 and δ=b mod 2. Work over F₂, aligning each tape by its **own** initial index; indices after the patch shift when the number of selected sites changes. Let g_N,g_F,g_S,g_B be the input parity generating polynomials. If E=g_F+g_N and J=g_B+g_F, direct subtraction gives
```
E = z^r(1+z)[ε+δ+zR(z)],
J = z·E + δ z^(r+1)(1+z),
g_F+g_S = δ z^r(1+z).
```
For any input parity polynomial g, its wall parity series is the binomial transform
```
P(g)(z) = (1+z)^(-1) g(z/(1+z)).
```
This identity follows by summing binomial coefficients in each input column; parity agrees with integer absolute differences. It applies as a formal series, and the actual triangular wall uses only the depths below the corresponding tape length. If b is even, the two single selections have identical parity and
```
P(J) = z/(1+z) · P(E).
```
Thus the second insertion changes the wall by the strict running XOR of the change caused by the first. In particular, if a is odd, the first two effects begin exactly at depths r and r+1, regardless of the prefix and suffix. For an odd middle gap b the exact inhomogeneous correction from the formula above is δ z^(r+1)/(1+z)^(r+3). This gives an explicit distinction between two equal named positions and two interchangeable unmarked labels.

## The four frontier tapes

In the cap-ten instance the patch is 72—78—82—88 in ordinary offsets. Thus (a,b,a)=(3,2,3) in half-gap units and r=14. The first running-XOR wake starts at depth 14; the second starts at depth 15. The separate integer replay gives:
```
choice     number of gaps   integer apex   last depth with a height >1
neither    45               1              29
78 only    46               2              45
82 only    46               2              45
both       47               0              30
```
Here “last depth” is over the whole triangle, not just its left edge. Inserting both leaves a binary apex even though each single insertion leaves a hot apex. This is not deducible solely from the parity law: both hot single apices and the cooled doubly inserted apex are even. Also the neither case no longer satisfies the original cap ten, because it jumps directly from 72 to 88. The other three retain cap ten. There is no contradiction with the [47-gap binary theorem](https://github.com/eliottcassidy2000/math/blob/acb7d634bddd496bb7bb3165fc59187c35580106/research/gilbreath-cap-ten-sharp-binary-cutoff-47.md).

For exact replay take common offsets
```
0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292
```
insert the chosen slots, sort, halve the adjacent differences, and successively apply absolute neighboring differences. The running-XOR identity was also compared with the integer parity reads at every common depth of the four cases. The adjacency fences and these exact hypothetical triangles do not turn into actual consecutive-prime realizations without the additional joint primality assertion.
