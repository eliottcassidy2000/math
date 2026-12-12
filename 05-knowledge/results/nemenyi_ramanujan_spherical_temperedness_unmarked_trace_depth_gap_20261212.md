# Without the Satake determinant mark, the worst trace depth rises to n−1

2026-12-12 · A companion to the [marked local Toeplitz test](https://github.com/eliottcassidy2000/math/blob/a90b8888274db5facabc6624b11fac9cab18125e/05-knowledge/results/nemenyi_ramanujan_local_toeplitz_temperedness_and_sharp_marked_depth_20261212.md). The first floor(n/2) power sums suffice when the determinant is retained. Without it, the worst-case depth becomes **n−1**, even for genuine local spherical unitary data. The assertion concerns local tests, not global realization by cuspidal representations.

## Recover the determinant only when necessary

For a reciprocal-conjugate multiset, e_(n−j)=d conj(e_j) with d the determinant. If all the front coefficients through floor(n/2) vanish, self-inversiveness forces the root polynomial to be z^n+(-1)^n d and all roots have modulus one. Otherwise take the first nonzero e_j. Reading through n−j allows us to recover d=e_(n−j)/conj(e_j). The prefix and this determinant now determine the whole polynomial. Newton identities implement every coefficient read from power sums. Thus n−1 is sufficient, and a sparse initial prefix may stop earlier.

## The final read can be necessary

For n≥3 put
```
P_(a,d)(z)=z^n+a z^(n−1)+d a z+d
```
with a>1 close to one and d∈{1,−1}. These are self-inversive and both determinant marks are of modulus one. Both agree on the coefficients through order n−2, hence on the first n−2 power sums. At a=1, P=(z+1)(z^(n−1)+d). Choose d opposite to (-1)^n. The factor roots are all distinct and unitary, including -1. For a sufficiently close to one the simple roots stay on the circle: in disjoint small neighborhoods each root is unique, and the reciprocal-conjugate involution has to take a root to the same nearby root.

For d=(-1)^n instead, put z=-e^t. Then
```
P_(a,d)(-e^t)/d = e^(nt) − a e^((n−1)t) − a e^t + 1.
```
At t=0 this is 2−2a<0; as t→+∞ it is positive. Thus there is an off-circle negative root and its reciprocal. At a=1 only −1 is double; by the same simple-root argument all other roots of the bad branch stay on the circle for a close to 1, while the reciprocal pair is arbitrarily close to −1. For n=2, with no trace data one cannot distinguish a unit-circle pair from a complementary pair, and the marked test already shows that one is sufficient.

Over a given nonarchimedean local field of residue size q choose a close enough to 1 so the nonunit pair has radii q^±s for some 0<s<1/2. It is the Satake pair of an unramified unitary twist of the GL₂ complementary series, with all other inducing factors unitary characters. The normalized product is spherical and irreducible unitary by the local classification (see [Tadić, §§1.13–1.14](https://msp.org/pjm/2006/223-1/pjm-v223-n1-p09-p.pdf#page=10)). The all-circle profile is induced from unitary characters. This proves a worst-case information loss of the central-character mark without making any assertion about automorphic globalization.
