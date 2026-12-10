# Labeled support census for two mass-optimal ghost branches

Take a prescribed leading moving orbit of odd length h>1 and its fixed level. On each of d≥4 trailing axes let diagonal time T have one fixed level and t_i full h-orbits. Count labeled arrays, normalized by looking at one fixed, named leading moving level; its translates prescribe the other moving slices. For a balanced array over F_p, mass means the sum of its least nonnegative integer representatives.

Consider two constructions at mass hp(2^d−1), the [odd-clock sharp mass](https://github.com/eliottcassidy2000/math/commit/28d2ef1269eff94b5f6564e0f25f1e21b884556c):

- **Fixed repair:** the named moving slice is a binary box B and the fixed slice is −Σ_{j=0}^{h−1} T^j B.
- **No fixed slice, translated boxes:** the named moving slice is B−T^a B for a nonzero shift a, with the two boxes meeting in one corner.

Put C=((h−1)/2)∏_{i=1}^d (ht_i) and E=2^(d−1). The census below is restricted to these two branches, within the prescribed coset and leading orbit; it does not count embeddings across conjugate cosets.

For odd p:

| Branch | Support h(2^(d+1)−2) | Support h(2^(d+1)−1) |
|---|---:|---:|
| Fixed repair | C E (p−1) | C(E−1)(p−1)/2 |
| No fixed slice, translated boxes | C E (p−1) | C E(p−1)/2 |

In characteristic 2 the larger support never occurs. The smaller-support counts are C(2^d−1) for fixed repair and C2^d for translated boxes. In particular the two branches have exactly the same number of *smaller-support* mass optimizers in odd characteristic, but not in characteristic two. The two support sizes differ by **h**, not 2h: at each of h double visits opposite coefficients leave zero cells, and merged nonzero coefficients leave one.

## Fixed repair

The leading moving orbit costs hp·2^(d−1), and, before coincident visits are combined, the fixed compensator costs the same. The target therefore needs hp in savings.

If a pair of trailing labels is split between distinct moving orbits, no two binary addresses can meet under a nonzero common time shift. If every pair consists of fixed+moving, the all-fixed address is the only multiple visit. Its h identical terms save at most (h−1)p. Otherwise there must be a nonempty set R of axes with both labels in one moving orbit. A collision occurs precisely when all pairs in R share the same displacement class {a,−a}: under a nontrivial shift, each two-point pair in a moving orbit matches at most one point (odd h), and fixed+moving pairs can only match their fixed point. At that common displacement the relevant two addresses form a unique pair. Up to their direction reversal the shift is unique, and translating this collision gives exactly h double visits, with no triples.

If r=|R| is odd, the residues at each overlap are opposite, saving p and leaving no cell. If r is even, the incoming residues of the compensator agree with some common value c, and save p precisely if 2c≥p. At odd p this gives (p−1)/2 scalar choices and leaves one cell per overlap. At p=2 all nonzero scalar choices cancel. The sign of c here is the sign in the compensator, not the sign in B.

## Translated boxes

Here the same displacement class and pair types are forced by the one-corner intersection. Now R may be empty: all fixed labels can form the common corner. The subtraction reverses the parity rule: when r is even, the two contributions cancel, and when r is odd they agree and save weight exactly for the upper half of the scalar residues. In this branch h moving slices each save one overlap, giving the same two total support sizes. There is no overcount from writing the same array as a translated difference in two ways: the [two-box equality reconstruction](https://github.com/eliottcassidy2000/math/commit/ea49374763ce7fa84f3513a5fbf2ae0a0f11f8e1) recovers the boxes unordered, and each pair has no nontrivial stabilizing shift (there is a moving label and h is odd). Choose once and for all the representative a of {a,−a}; only one of the two boxes translates by that a into the other.

## Counting

There are (h−1)/2 displacement classes. For any assigned pair type on axis i there are ht_i choices: choose one moving level in the fixed+moving case, or choose one pair of the prescribed displacement in one full orbit in the other case. Fix the sign convention on each two-point difference, so there is one scalar choice. This gives C choices per subset R. The odd subsets number E; the even subsets number E, of which E−1 are nonempty. For smaller support use the full p−1 choices, and for larger support use (p−1)/2. This proves the table. If any t_i=0, neither construction has a nonzero box, consistently with C=0.

Exact small replay: with d=4, p=5, h=3 and one moving orbit per trailing axis, direct enumeration of all 6^4 pair lists times four scalars gives the two support sizes 90 and 93, at mass 225. Counts are (2592,1134) for fixed repair and (2592,1296) without a fixed slice. The count is of finite-field array witnesses, not of individual polynomial root presentations with extra common factors.
