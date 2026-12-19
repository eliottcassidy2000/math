# Corridor compression can cost arbitrarily many digits per lost seam

This amplifies [Hadamard's all-seams construction](https://github.com/eliottcassidy2000/math/blob/d6f749822fbda012044ec90b9d2308bf564c59b5/research/hadamard-heterogeneous-corridor-every-seam-forced.md) without introducing more primes or more pinned vertices. For integers h,r>=1 there is an h-edge path scoring alternately at 2 and 3, with two endpoint pins and capacity
```
N = O(h^4 · 3^(2r-2)),
```
that admits zero loss but where every allocation using at most K distinct cut masses has loss at least r ceil((h-K)/2). The prime scores are unweighted. The bound is not obtained by multiplying the objective coefficients.

Choose powers A=2^a and B=3^b with A>h·3^(r-1), A least such, and B>=A least such. Set U=AB/3^(r-1)-1, an integer since b>=r-1. Choose Q and R minimal powers of 2 and 3 respectively above U. Choose capacity by CRT so that N>U, N<=U+QR, N≡Q−A (mod Q), N≡R−B (mod R). Here U>=A,B and A=O(h3^(r-1)), B=O(h3^(r-1)), so U=O(h²3^(r-1)) and the displayed bound follows.

The pinned cut masses range in [1,U] and are nondecreasing. As in Hadamard's construction, binary unit masses are exactly the multiples of A in this interval, and ternary unit masses the multiples of B. More is true: writing
```
b2(x)=v_2 binom(N,x),        b3(x)=v_3 binom(N,x),
```
the forced low zero digits in N give
```
b2(x) >= max(0,a-v_2(x)),     b3(x) >= max(0,b-v_3(x)).
```
Indeed a first nonzero digit of x below a (respectively b) starts a borrow that must traverse all remaining low zeros. For a mass divisible by the relevant power the low digits are zero, the rest of the digits of x are dominated by the all-maximal block below Q or R, and there is no borrow. This uses only the digit comparison, not an equality for the loss on other masses.

If b2(x)+b3(x)<=r-1, the forced divisibility gives
```
x >= 2^(a-b2(x)) · 3^(b-b3(x)) >= AB/3^(r-1),
```
contrary to x<=U. Exponents in this implication are nonnegative because both base powers exceed the chosen r-scale. Thus every constant cut mass charges at least r across any one consecutive binary/ternary pair.

As before a zero solution chooses the next strict multiple of A or B, in alternation, starting from zero. Its last mass is at most hB<AB/3^(r-1), hence at most U. To compress into at most K masses, split the monotone allocation into constant runs. A run of length ell contains floor(ell/2) disjoint opposite-prime pairs and costs at least r floor(ell/2). Summing the ceiling bound proves the theorem; any mixture of compressed allocations inherits it by linearity.

In particular the finite, two-prime obstruction separates not only exact zeros from compression but any desired valuation tolerance. It is a marked corridor result, not a claim of optimal growth of the capacity. The mechanism complements [the paired row repair width](https://github.com/eliottcassidy2000/math/blob/67a9cc5c70c416bff7b9b35bb1a93a3c6f30cc3c/research/moonshine-balanced-two-row-entire-loss-graph-width.md) and [the one-cycle sparse wiring obstruction](https://github.com/eliottcassidy2000/math/blob/330c78fad82890eb3f2026e0e567236eaae27b73/research/moonshine-wired-open-leg-cycle-digit-dp-and-hexagon-obstruction.md): local coordinates remain available individually, while a common reduced read must pay their joint cost.
