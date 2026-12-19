# All Chan–Pak congruence targets with only one odd steering pass

[Shannon's all-moduli construction](https://github.com/eliottcassidy2000/math/blob/a635faf4166590236d28d264c86433179a15b005/research/chan-pak-asymmetric-middle-all-moduli-congruence-surjectivity.md) builds one guarded odd steering word for every dyadic toggle. The dyadic bits can instead be set first with **no odd guard and no dependence on the odd modulus**. At the end, steer the odd residue once. The missing invariant is to keep the marked pair primitive at every odd prime instead of resetting it to (h,h) after each dyadic digit.

## A two-bit reset for k, not a reset to h

Use the established three-register operations
```
C:(h,k,e) → (h+2k,2h+2k−e,k),
D:(h,k,e) → (h,2k,0).
```
On e=0, the word CD has the update (h,k)→(h+2k,4h+4k), ending with e=0. Its determinant is −4, a unit at every odd prime. The D update is likewise invertible on the first two coordinates. With h odd and k even, the new k has exact valuation 2, regardless of the old valuation.

For the initial low three bits use the four primitive seeds BC, DDBC, DC, DBC from the preceding proof. Append D²CD: this leaves the low three bits of h alone, kills e and initializes ν₂(k)=2. For bit j≥3, append D^(j−3)CD **only if the bit needs toggling**. Immediately before C the valuation of k is j−1, so that update changes h by a number of exact valuation j. Lower bits are preserved and the output again has ν₂(k)=2, e=0. Each toggle costs j vertices. Every marked pair used after the seed remains primitive over *every* odd modulus, since all intervening maps on the pair have determinants powers of two up to sign.

Now write the modulus as 2^r M. Apply Shannon's odd steering once, beginning with its dyadic guard, and end in B to produce the strong witness. The guard does not need h to be a unit modulo M: it needs only the primitive pair, which was preserved. This covers all low precisions as well by choosing any low-three-bit extension of the desired odd class.

## Quantitative bound using binary shear compilation

One can bound the final strong witness size by
```
O(r² + (r+M) M² log(2M)).
```
For M=1 omit odd steering. Otherwise choose the guard length as the least positive multiple of ord_M(2) at least r, of length O(r+M). In the odd matrix group, D has order at most M, and A has order at most M²: at each odd p its order in GL₂(F_p) is at most p²−1 or p(p−1), depending on splitting and the Jordan form; a lift to p^a adds at most a factor p^(a−1), and the CRT order is at most the product of the individual orders. Thus inverse letters cost O(M²) forward letters, each of vertex cost O(r+M). The upper unit shear with parameter 9/8 is the fixed word of the previous proof. Since D^-1 U(t) D=U(2t) for an upper shear U(t), binary powering by conjugation produces any shear with parameter in 9·(Z/MZ) using O(log M) ordinary and inverse letters, rather than M repetitions. Transposition supplies lower shears by reversal. The bounded mod-9 search, the lower and upper shear, and final B now give the displayed bound.

This improves the modular construction only. It neither bounds the excess of H over a prescribed small integer representative nor proves Chan–Pak.
