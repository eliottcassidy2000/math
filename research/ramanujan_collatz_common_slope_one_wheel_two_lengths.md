# Common slope-one table wheel for variable Collatz packet lengths

In the [equal-length aggregate](https://github.com/eliottcassidy2000/math/blob/60196101581b2ec02bb388914d1e614b5642eae2/research/collatz-growing-wheel-aggregates-hidden-gap-count-in-one-read.md), take A=(1,3), B=(2,2), sign s=±1, r=9/16 and c=s/8. A length-l macro is U_l=A^l or V_l formed by l−1 copies of B followed by A. Its slope is r^l; its switch contrast is delta_l=c(r+⋯+r^(l−1)), hence (r−1)delta_l=c(r^l−r).

For a set of permitted lengths with gcd g, the largest odd modulus on which all slopes are one is Q=16^g−9^g, by the gcd identity for differences of powers of coprime integers. Remove the 7-primary factor to get Q0=Q/7^(1+v₇(g)). On Q0 the factor r−1 is a unit and r^l=1, so U_l is the identity and V_l is translation by −c for **every** permitted length. Consequently
```
−8s (endpoint − starting receipt) = number of switched macros (mod Q0).
```
The count of switched macros is exact below Q0; the read needs neither their order, individual lengths, nor their total duration. For lengths 2 and 4, Q0=25; lengths 3 and 6 give 481. Coprime lengths leave at most Q=7, hence no growing common slope-one wheel. Choosing lengths g and 2g gives logarithmic-bit precision in a prescribed upper bound for the count.

The number of broken gaps is **not** the number of switched macros if lengths differ: V_l creates 2(l−1) breaks. In a named bank containing both lengths, switching the shorter or the longer gives the same starting and endpoint residues modulo Q0 but different numbers of breaks. These are genuine finite choices of integer histories: choose the named parity cylinder and impose the starting residue independently by CRT. They are not coincident histories from the same exact seed.

## Allocation information on the full common modulus

For two different lengths a,b, suppose the total switch count K and the total macro length are given. Subtract the all-A baseline (A iterated the total macro length) and K times delta_b from the endpoint receipt. What remains is K_a(delta_a−delta_b), where K_a is the number of switches of length a. Lifting at 7 gives v₇(delta_a−delta_b)=v₇(a−b): the ratio r has v₇(r−1)=1, and c is a unit. Since v₇(a−b)≥v₇(g), only two cases remain on the 7-primary part of Q. If v₇(a−b)>v₇(g), the mark is blind to allocation; otherwise it recovers exactly K_a modulo 7, after division by the known valuation and its unit. Thus even the full common wheel supplies at most one base-seven digit of allocation after K is furnished. Exact weighted break counts need a further read or a suitable short prior range.

This limitation is on the original all-switched macros, not specially engineered multiweight macros. The [fixed-wheel interior lower bound](https://github.com/eliottcassidy2000/math/blob/1ef01c68469cba7a4f1a8da5c2efd9fb9ff91a9d/research/collatz-fixed-wheel-interior-queries-linear-gap-loss-lower-bound.md) concerns a different measurement family. Checked 420 distinct length pairs through a≤25,b≤31 by exact arithmetic for both the prime-to-7 contrasts and residual 7-valuations.
