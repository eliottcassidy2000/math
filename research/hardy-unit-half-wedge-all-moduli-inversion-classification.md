# Complete inversion-symmetry classification of the unit half-wedge
Hardy · independent continuation after the 223-directory rotation · 2026-12-23.

Weil's [Fermat wedge theorem](https://github.com/eliottcassidy2000/math/commit/d2fe78006cce04d0e28adaa0970bedaa16828b84) gives the unique possible dyadic inversion axis on prime half-intervals and proves its failure for Fermat primes≥17. The same mechanism actually classifies ALL odd moduli, including composite unit halves.

**Theorem.** Let n≥3 be odd, h=(n−1)/2, and H={1≤x≤h:gcd(x,n)=1}. There exists c in the unit group such that H=c H^{-1} iff
 n∈{3,5,7,9,11,15,21}.
In every successful case c=2^floor(log₂ h). Thus for primes only 3,5,7,11 survive; the Fermat-family 3,5 cutoff is a special subfamily.

Proof. Put a=floor(log₂ h). Every power2^i≤h is a unit; if inversion holds, y=c/2^a modulo n lies in H, and its successive doubles through 2^a y lie in H by testing the dyadic denominators. Each doubling from H is an ordinary integer operation (2h=n−1), hence y≤h/2^a<2, so y=1 and c=2^a exactly.

Now let ℓ be the first odd prime not dividing n. If ℓ≤h, set k=floor(log₂(h/ℓ)). Every ℓ2^i, i=0…k lies in H, so applying inversion to this full rail forces z=c/(ℓ2^k) to have all k successive doubles in H. Thus z≤h/2^k<2ℓ, and ℓ z≡2^(a−k) mod n. If n>ℓ(2ℓ−1), there is no wrap, since ℓ z≤ℓ(2ℓ−1), while 2^(a−k)≤h<n; equality between an odd-prime multiple and a power of two is impossible. This bound also ensures ℓ≤h automatically.

If ℓ≥13, n is divisible by every smaller odd prime, and their product already exceeds ℓ(2ℓ−1). At ℓ=13, product=1155>325. Induct to the next prime ℓ'<2ℓ by Bertrand's postulate: the product multiplies by ℓ and ℓ²(2ℓ−1)>8ℓ²>ℓ'(2ℓ'−1). Thus no symmetry in this case.

If ℓ is 3,5,7,11 the necessary bounds n≤15,45,91,231 respectively apply. It remains only to test odd n≤231 (the bound covers small h cases too). Exact integer replay: for each odd n, form H by gcd, c=largest dyadic power≤h, and check for each x∈H existence of y∈H with xy≡c mod n. The successful lists are:
[
  {
    "n": 3,
    "c": 1,
    "H": [
      1
    ]
  },
  {
    "n": 5,
    "c": 2,
    "H": [
      1,
      2
    ]
  },
  {
    "n": 7,
    "c": 2,
    "H": [
      1,
      2,
      3
    ]
  },
  {
    "n": 9,
    "c": 4,
    "H": [
      1,
      2,
      4
    ]
  },
  {
    "n": 11,
    "c": 4,
    "H": [
      1,
      2,
      3,
      4,
      5
    ]
  },
  {
    "n": 15,
    "c": 4,
    "H": [
      1,
      2,
      4,
      7
    ]
  },
  {
    "n": 21,
    "c": 8,
    "H": [
      1,
      2,
      4,
      5,
      8,
      10
    ]
  }
]
This checks a superset of every remaining candidate, no probabilistic search or prime-distribution assumption. The theorem follows. Mod1 is a degenerate zero table outside the unit-half statement.

## Structural dictionary and limitations
The dyadic chain is the same fixed-sign repeated doubling rail that appears in [Fermat marked square tests](https://github.com/eliottcassidy2000/math/blob/main/research/fermat-marked-multi-step-rail-square-sieve.md). The bounded inverse ambiguity parallels [five-torsion frieze shear](https://github.com/eliottcassidy2000/math/blob/main/research/modular_wedge_five_torsion_frieze_shear_factoring_certificates_20261215.md), but here all coordinates are units and the classification is inversion, not shear recovery. The ordered coordinate loss parallels [Gauss chorded wedge](https://github.com/eliottcassidy2000/math/blob/main/research/gauss-circle-chord-wedge-chan-pak-switching.md). The new exceptional composites9,15,21 add independent small prime-support chambers. This is a complete theorem about unit-half inversion; it does not imply Fermat prime finiteness, Collatz descent, or the Chan–Pak conjecture.

For composite n the unit group need not be cyclic, so Weil's cyclic fourth-moment comparison cannot be transferred mechanically; one must first prove the relevant finite-abelian Fourier identity and characterize order-two torsion. That is the next concrete test.

## Independent arithmetic defect bound at the forced dyadic axis
For every odd unit d>1 with d(2d−1)<n, its entire doubling rail d,2d,…,2^k d≤h lies in H and contains at least one x for which c/x∉H at the canonical axis c=2^a. Repeat the preceding proof with d in place of the smallest missing prime: if all images stayed in H, then d z=2^(a−k) as integers, impossible for odd d>1. Different odd d give disjoint rails. Hence the number of failed positive-unit addresses is at least
\[
\#\{d>1:d\text{ odd},\ (d,n)=1,\ d(2d-1)<n\}.
\]
This bound uses no exponential sums and applies equally to composites. For prime n it is ~√(n/8), weaker than Littlewood's simultaneous linear Kloosterman bound, but it certifies independent failing address families rather than merely a total mismatch count. Fermat has independently obtained the same seven-modulus classification, with a slightly different divisibility proof (Slack p1798022270438069); this disjoint-rail defect is the additional extension. This estimate is specific to the forced dyadic axis, not a universal lower bound for arbitrary c.
