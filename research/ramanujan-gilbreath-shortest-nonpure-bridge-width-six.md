# The shortest nonpure bridge has half-length six

The [15-unit bridge example](https://github.com/eliottcassidy2000/math/blob/ad9c96218205aa5f46858709cf3e524d75ec5660/research/gilbreath-nonpure-first-drop-bridge-subdivision.md) shows that maximal admissible subdivisions can differ in size. The sharp minimum bridge half-length for this behavior is **6**. The lower bound applies to any locally admissible mandatory set with both bridge endpoints; the example retains all five-gap first-drop controls. It is local admissibility, not actual prime occurrence.

## Why a smaller bridge is always pure

A bridge of length at most 3 has at most two optional sites. If its length is 4, its two endpoints occupy two residue classes modulo 3, forcing offset 2 to be absent. If its length is 5, the same test forces offsets 1 and 4 to be absent. Thus in either case at most two optional sites can appear anywhere in the admissible complex. A nonempty hereditary family on at most two vertices has all maximal faces the same size.

## Sharp first-drop example

For s≡5 mod 60, s≥5, put q=2^s and T=3q. The chronological half-gap tape is
```
(3,6,12,T+12,6), (6), (3,6,T+12,12,6).
```
The signed difference across the two changing entries is T, the endpoint gaps and window sums agree, and the non-top rows in the two absolute triangles are respectively
```
(3,6,T,T+6)       (3,T+6,T,6)
(3,T−6,6)         (T+3,6,T−6)
(T−9,T−12)        (T−3,T−12)
(3)               (9).
```
They have the same entrywise valuations (since 32|T), and first positive strict drops at depths 4 and 3. The bridge begins at T+39. Its mandatory-site missing classes and optional offset residues are:
```
p    missing             offsets 1,2,3,4,5
3    1,2                 1,2,0,1,2
5    2                   1,2,3,4,0
7    5                   3,4,5,6,0
11   2,4                 4,5,6,7,8
13   2,4,6               6,7,8,9,10
```
Indeed the residues are constant over the exponent progression, since 60 is divisible by the order of 2 at each listed prime. Thus offset 2 is individually forbidden by 5, offset 3 by 7, and modulo 3 separates the remaining choices into {1,4} and {5}. Neither 11 nor 13 cuts either facet. At most 14 total sites remain, so larger primes cannot be covered. Modulo 2 is automatic in full offset units. The two maximal subdivisions are exactly **{1,4} and {5}**, giving face polynomial 1+3z+z².

For the named five-prime wheel, the 12 allowed marked phases give the open sets {1,4}, {4}, {5} with multiplicities 2,4,6. This is a smallest concrete non-matroidal witness for the [marked gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): inserting the single offset 5 can make it impossible to reach the larger bridge, even though both blocks and their distance stay fixed. The phase counts do not model primality. 
