# A two-boundary carry can be invisible in every named residue row

For the [two-boundary mixed carry](https://github.com/eliottcassidy2000/math/blob/1d24c73500ea3098d31014179d4c272f46493657/research/gilbreath_two_boundary_overlap_mixed_carry_actual_primes_20261214.md), fix the middle tape and the two pre-apex sign prefixes. Take two choices of each end seed exactly one period M apart, and sort the corresponding transported intervals. Suppose their starts differ by t, with 0<t<M (the strict interlacing case). Shift the first start to 0. The absolute final heights are exactly
```
     (t, M−t, M+t, t)
```
in the order (low,low),(high,low),(low,high),(high,high). Consequently all four apex residues are identical **if and only if** M is even and t=M/2. This is a strict two-sided split with four positive heights: three copies of M/2 and one of 3M/2, and mixed difference −M. For odd M the strict interlacing rectangle cannot be fully residue-silent at a single period on each end. In the degenerate non-strict equal-start case the output list is (0,M,M,0), and when intervals are disjoint the mixed difference is zero. This distinction requires the named integer finals or the coupled endpoint view, not the rowwise residues or squares.

There are actual consecutive-prime rectangles of the strict silent type:

## Modulus 6, depth 6

- 3674591, 3674597, 3674599, 3674603, 3674609, 3674617, 3674623, 3674639
- 2900039, 2900057, 2900059, 2900063, 2900069, 2900077, 2900083, 2900099
- 6098831, 6098837, 6098839, 6098843, 6098849, 6098857, 6098863, 6098891
- 13198019, 13198037, 13198039, 13198043, 13198049, 13198057, 13198063, 13198091

The transported intervals are [1,7] and [4,10], with heights (3, 3, 9, 3). If the left interval starts to the right, the high cell is transposed from the displayed general ordering. The prime labels match mod 12, all comparisons before the last match, and all half-gap rows **including the apex** match mod 6.

## Modulus 12, depth 4

- 13515511, 13515533, 13515539, 13515547, 13515553, 13515563
- 1443007, 1443053, 1443059, 1443067, 1443073, 1443083
- 1814431, 1814453, 1814459, 1814467, 1814473, 1814507
- 14116087, 14116133, 14116139, 14116147, 14116153, 14116187

The transported intervals are [7,19] and [1,13], with heights (6, 18, 6, 6). If the left interval starts to the right, the high cell is transposed from the displayed general ordering. The prime labels match mod 24, all comparisons before the last match, and all half-gap rows **including the apex** match mod 12.

The search fixed the exact middle tape, the two end residue classes, and both strict boundary prefixes on consecutive primes up to 16,000,000. Each printed span was subsequently checked by independent trial division and each residue and sign claim checked on the whole triangle. These are interior finite witnesses. They do not force or rule out a contact at the prime-2 boundary.

## Counting the general filtered rectangle

The [one-sided residue-interval filter](https://github.com/eliottcassidy2000/abstract-structures/blob/36d314c0cdb1fe2f1577bc0deb21de7f3b9fde10/cards/marked-ray-escape/gilbreath-shared-driver-residue-interval.md) can be run independently on the two sides whenever all earlier reads are separately imposed on the two boundaries and the inner tape is fixed. If the resulting left and right height sets are a+M[0,k] and b+M[0,l], the full multiplicity of the signed difference a−b+Mt is
```
    max(0, min(k,l+t) − max(0,t) + 1),    −l≤t≤k.
```
Each valid pair is one choice of i in [0,k] with j=i−t in [0,l]. The apex distribution merges the indices giving opposite signed values; a modular read simply intersects the positive and negative branches with at most two linear congruences on t. Hence one final read can be counted from four endpoints and two residues without expanding the Cartesian grid, even though one cannot replace the final join by additive per-end corrections. These multiplicities count *current legal height pairs*, not original seeds (earlier folds can merge several seeds) and not actual prime frequencies.
