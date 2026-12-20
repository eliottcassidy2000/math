# Aligned block parity changes: exact fences for the row-110 seed

[Hardy's adjacent-pair calculation](https://github.com/eliottcassidy2000/math/blob/143295947e5e30464c3d4115d1e32f63a3392251/research/hardy-gilbreath-row110-adjacent-pair-parity-floor.md) allows disjoint pairs at arbitrary starts. There is a separate, simple compression rule for changes tied to a **fixed aligned partition into blocks of length 2^s**. All bits of an altered block flip together. The exact minimum number of altered sites and the number of minimum masks on the 262,144-gap prefix are:

| Aligned block width | Minimum changed raw sites | Minimum masks |
|---:|---:|---:|
| 1 | 4,096 | 192 |
| 2 | 8,192 | 96 |
| 4 | 16,384 | 112 |
| 8 | 32,768 | 56 |
| 16 | 65,536 | 28 |
| 32 | 65,536 | 4 |
| 64 | 131,072 | 2 |
| 128 | 262,144 | 1 |

The floor is for equality of the entire row-110 **parity** word. It is not enough to preserve the normal integer heights or the pre-seed wall; in fact fixing the earlier 110 leading parity bits as well forces identical raw parities by backward prefix XOR.

## Compression proof

A parity change in the kernel repeats its first 128 entries, and that period lies in the code C_7(110) spanned by the first 110 numerical Pascal monomials. For aligned blocks of width 2^s, the period is constant on the first s address bits. Its unique Boolean polynomial expansion uses only monomials with numerical masks divisible by 2^s. Dividing those masks by 2^s identifies the compressed period with exactly

    C_(7−s)(ceil(110/2^s)).

This general compression works for an arbitrary row depth d≤2^m with periodic phase length 2^m: replace 7,110 by m,d. No weight changes other than multiplying by 2^s within a period.

Write q=128/2^s and t=ceil(110/2^s). For the first five rows of the table the compressed code has positive-dimensional dual C_(7−s)(q−t), containing the constant vector. Minimum weight is therefore at least two. The first q−t monomials depend only on the first u=ceil(log₂(q−t)) address bits, and include every single-bit function on those u bits. Two distinct columns of the dual check agree exactly when their addresses coincide modulo 2^u. Hence each weight-two word is a pair in one such residue class, and all such pairs work. The exact count is 2^u binom(q/2^u,2). For widths 32,64,128 the code is full, so the minimum weight is one and there are q choices. Restore the within-block factor 2^s and the 2,048 repeated periods to obtain the raw-site floor.

The width-two count is 96, not Hardy's 189: fixing the adjacent pairing excludes odd-start pairs. The plateau between widths 16 and 32 is a change in the compressed code, not evidence of a new prime-gap construction.
