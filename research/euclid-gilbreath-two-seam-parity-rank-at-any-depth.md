# Exact rank of the two-seam parity read at any depth

[Parmenides's power-of-two checkpoint](https://github.com/eliottcassidy2000/abstract-structures/blob/0e59d8a6942f24a96f5876beeb167cdebd6d35ac/abstract-concepts/gilbreath-nondyadic-seam-parity-decoder-after-horizon.md) shows that parity can outlast an isolated magnitude read. For **two seams**, including unequal block widths, one can find the *entire* rank schedule and the exact last recovery depth in time polylogarithmic in the tape length, without constructing a difference row.

Let the first folded row have length L, with seam addresses a<b and all other entries zero. Take s additional differences, 0≤s<L. The row at address i, 0≤i<L−s, has coefficient pair

    ( [a−i is a submask of s], [b−i is a submask of s] ).

Negative offsets are not submasks. This is Lucas's binary coefficient law. Seek rows of types 10,01,11. Rank is zero if none occurs; one if exactly one occurs; two if any two occur (any two distinct nonzero 2-bit vectors are independent). Thus the same test yields the observable ambiguity and specific output addresses that form a read bank.

## Digit calculation

To test type 10 or 11, put u=a−i, c=b−a. A feasible u must be a submask of s in the interval

    max(0,a−(L−s−1)) ≤ u ≤ a.

For 10 require that u+c is *not* a submask of s; for 11 require that it is. To test 01 use u=b−i in the analogous interval and examine u−c instead, with negative results declared outside the submask set. Choose the bits of u from low to high. At each bit retain just the carries for adding or subtracting c, the comparison flags for the two interval endpoints, and one flag recording a forbidden output bit of u±c. A comparison flag updates by retaining the sign of the highest unequal bit seen so far. Force chosen bits to lie in s; for each exact final type keep any witness u via a predecessor pointer. One spare high bit suffices to detect overflow or a final negative borrow. The number of states per bit is bounded independently of L.

Each rank test therefore takes O(log L) digit steps. Rank is nonincreasing with s, because the next observed row is obtained by another linear difference. Binary searches give the first rank drop and the first zero rank in O((log L)^2) digit steps.

## Symmetric three-block examples

For three equal non-dyadic widths b, reflection exchanges 10 and 01, so when rank is exactly one the observable is always the XOR of the two seam bits. These are exact horizons in **additional folds after the first seam row**:

| Common width | First rank one | First rank zero |
|---:|---:|---:|
| 6 | 14 | 16 |
| 10 | 26 | 28 |
| 12 | 28 | 32 |
| 18 | 50 | 52 |
| 20 | 52 | 56 |

Direct row replay gives these small certificates. For instance width 18 still allows both parity bits to be recovered through original depth 50, even though its isolated integer read horizon is 32. At original depth 51 only the joint XOR can be recovered. Thus losing a one-cell isolated magnitude test need not be close to losing separate parity information.

This is parity recovery under known seam locations. It neither establishes integer recovery after the isolated horizon nor certifies the long prime seed from those reads.
