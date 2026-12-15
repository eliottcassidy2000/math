# Separate projected quotients reconstruct the common Project 11 pivot

**PROVED for the source's two field-valued binary-form divisions.** This is a reconstruction of the selected auxiliary form from named output data, not a prime-independent selection or an absolute shtuka.

The [released consumer M34862.w483675](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M34862.lean#L96-L107) uses two separate quotients. The [source audit](https://github.com/eliottcassidy2000/math/blob/723f24d88ba00e0b98c1b2ab0f91e01cf25d8fe9/research/project11_two_axis_jet_interpolation_sharp_leading_height_20261215.md) correctly identifies their shared target, and names the first nonzero retained coefficient. There is also a shared *input*: h is selected once by hC at the start of w483675 and passed to both divisions. The two retained blocks reconstruct that h, even though the quotients cannot in general be glued to each other.

## Inverting the two shifted blocks

Dehomogenize at X=1. Put y=Y/X, z=y+1, g=2κ+1 and G=3κ+2. Write the common form as h=y^s z^t H(y), with H(0)H(−1) nonzero and deg H<=d=δ−s−t; δ is the named homogeneous degree of h. Each branch has a quotient with its own cap and arbitrary admissible tail. At y=0 keep only the coefficients of its quotient at degrees g−s through G−s−1, discarding the forced initial zeros. Call that shifted block A(y) modulo y^r, r=G−g. At z=0 use degrees g−t through G−t−1 of the *other* quotient, in powers of z; call the shifted block B(z) modulo z^r. If a reader uses the source's opposite chart coordinate −z, first change signs of odd Taylor degrees in the underlying quotient. Work in the stated common X=1 frame.

The two divisions of y^g z^g by h give exactly
```
H(y) A(y) = (1+y)^(g−t)   mod y^r,
H(z−1) B(z) = (z−1)^(g−s)  mod z^r.
```
Both A and B are units in their truncated rings. Thus each divided block yields the ordinary Taylor jet of H at its own axis by a triangular inversion; both inversions are bijections on unit jets. No identification of the two quotient variables is used. The nonzero start degrees also recover s and t if the two quotients are retained with their addresses.

The two recovered Taylor jets now *are* observations of one form. The ideals (y^r) and ((y+1)^r) are comaximal in the field polynomial ring. Their joint kernel consists of multiples of y^r(y+1)^r. Because r=κ+1 and δ<=g=2κ+1, the degree bound d is strictly below 2r. Hence there is at most one H, and existence follows from the source's shared h. Explicitly compute the CRT representative of degree <2r, check it has degree <=d, and multiply by the two known axis factors. A generic non-admitted packet of two blocks might fail that degree test.

## Sharp read budget for this interface

For known s,t and d, it suffices to keep a prefix of length a from A and length b from B with 0<=a,b<=r and a+b=d+1. Indeed the motions lost after the two truncated inversions are exactly the polynomial multiples of y^a(y+1)^b, truncated to degree d. With a+b<=d and a,b>=1, the two polynomials 1 and 1+y^a(y+1)^b have identical prescribed jets, both endpoint unit values, and different degree-<=d forms, in every characteristic. This proves necessity for two positive prefix lengths in this algebraic model. If one length is zero, the same dimension deficiency gives a pair of endpoint units over any field with more than two elements: use 1 and 1 plus c times the kernel polynomial for an admissible nonzero c, avoiding the at most one bad value at the unobserved endpoint (when both lengths are zero one may simply take distinct nonzero constants). This is a minimal linear prefix budget given marked degrees and common frame, not a theorem for arbitrary nonlinear compressed observations or the full class of upstream admitted witnesses. Even when the resulting h has dehomogenized degree less than δ, homogenizing back to degree δ is unique.

## What this says about normalization

The frame and scale of the two output blocks must be shared. With the target fixed, replacing h by λh and each first quotient by λ^(−1) times itself gives the same two division identities (with the same remainders). Membership in a field submodule is stable under that scaling. Thus the source's membership plus division statements cannot by themselves give a common integer scalar across primes. One can normalize the first nonzero pivot coefficient to 1 locally, but the other recovered coefficients, including the ratio of the two leading axis coefficients in their named frames, still need an actual height argument. Locating hC in w483675 is a source trace, not a claim that the distant producer lacks an additional normalization.

This is the surviving edge in the [signed Witt comparison](https://github.com/eliottcassidy2000/math/blob/10068d4f51f199996321bac12e013cf92f985ad8/research/witt-simultaneous-height-budgets-exact-marked-ray-criterion.md): couple values only after moving both to the *same* carrier. Here the common data are the two pivot jets, not the two quotient jets interpreted as one quotient. The [rational-address atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/witt-cross-auxiliary-prime-rational-addresses.md) then poses a separate question: what archimedean bound is available on this already identified packet? No Lean build or new Roth bound is claimed.
