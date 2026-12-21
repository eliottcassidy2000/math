# Exact simplex read budgets at every two-plane-deleted dyadic size

[Heraclitus's ten-name mixed-fault result](https://github.com/eliottcassidy2000/math/blob/6f591a53207f9a9eb62fda9327860b8314546cc5/research/heraclitus-nine-cube-two-lies-one-erasure-simplex-banks.md) extends to an infinite family with no rounding gap. For d≥4 take n=2^d−6 coordinate names on an odd slab, and require Hamming distance D=2^(d−1)−2. The exact fixed physical-read counts are **n+2 without unknown calibration, n+4 with it**. In particular the same budgets correct any mix of e wrong reports and s announced erasures with 2e+s≤D−1. The construction uses unrestricted even pools, not local pair queries or bounded-arity slopes.

## Code with every query even

Let X=2^d. Start with F₂^d, delete the three nonzero points of each of two coordinate two-planes on disjoint axes, and keep the remaining X−6 labels. Their XOR is zero, since the full space and each removed triple have XOR zero. The X−1 nonzero linear forms therefore all give even pools. They are nonconstant and physically distinct up to complement: X−6>X/2, so no affine hyperplane contains all retained labels. Any two different labels disagree on exactly X/2 of these forms. With unknown sign, compare the signed words and their complements.

For the unsigned bank, delete the three forms a,b,a+b for any independent a,b. Any two labels disagree on either zero or two of these, since the third difference bit is the XOR of the first two. The remaining X−4=n+2 reads meet D. For the signed bank, delete just one form. The ordinary distances are now X/2−1 and X/2, and the complementary distances are X/2−1 and X/2−2, respectively. The word and its own complement are farther apart. Thus X−2=n+4 reads suffice.

## Sharpness

Each even pool contributes w(n−w) to the sum of unordered name-pair distances. Since n≡2 mod 4 and w is even, this is at most (n²−4)/4. Thus the unsigned query count is at least
    ceil[binom(n,2) D / ((n²−4)/4)]
      = ceil[n(n−1)/(n−2)] = n+2.

For the signed bank, suppose q=n+3=2D+1 reads suffice. Then every ordinary distance is D or D+1, because the complementary distance also needs to be ≥D. D is even, so the pairs at distance D+1 are precisely the cut between even and odd word weights. If that cut has side sizes c,n−c, the total pair distance is
    binom(n,2)D + c(n−c).
Each column nevertheless contributes a multiple of eight: w and n−w are both even and one is divisible by four. For d≥4, n≡2 mod 8, n/2≡5 mod 8 and D≡6 mod 8, so the first term is 6 mod 8. The second is always 0,1, or 5 mod 8 (check c mod 8). It can never supply the missing 2. Any shorter valid code could be padded with an even-pool read to length n+3 while preserving distances on all signed states, so the exclusion also covers shorter budgets. Equivalently the lower-bound test allows repeated or constant padding and thus does not need to consume an unused physical site.

## Small explicit controls

| d | Names | Distance | Unsigned | Signed |
|---:|---:|---:|---:|---:|
| 4 | 10 | 6 | 12 | 14 |
| 5 | 26 | 14 | 28 | 30 |
| 6 | 58 | 30 | 60 | 62 |
| 7 | 122 | 62 | 124 | 126 |

The six removed names can also be the two zero-XOR triples in [the signed erasure roof](https://github.com/eliottcassidy2000/math/blob/5af497a7e2446b4bf4a6d542d9e060d50587a811/research/hardy-odd-slab-signed-erasure-even-read-roof.md). There the same deletion preserves an almost-full even-parity bank; here the simplex turns it into correction for distance about half the length. The bridge is the preserved coordinate XOR, not a geometric reversal or a prime-gap claim.
