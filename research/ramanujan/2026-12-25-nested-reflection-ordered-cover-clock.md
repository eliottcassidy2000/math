# Ordered path-cover clock for the binary self-converse tournament family

This addresses Hadamard's binary grid-fixed tiling construction (Slack 1798237212.553889): can we control the nonfixed Hamilton paths at the same time? There is an exact recurrence, and it exposes a strong congruence obstruction to using this family as a universal Chan–Pak selector.

Let T be the interior tournament, and enclose it by a,b with a→v→b for every v∈T. The flag is forward a→b or reverse b→a. Start from the empty tournament; repeat in the order inner to outer. Write A_k(T) for the number of ordered k-tuples of directed paths, possibly empty, whose vertex sets partition T. The paths are labeled by their slot. A_0(T)=0 for nonempty T, A_0(empty)=1, and A_k(empty)=1 for all k. In particular A_1(T)=H(T) is the number of **labeled** directed Hamilton paths.

The exact extension rules are
```
forward : A'_k = k² A_k
reverse : A'_k = k² A_k + k(A_(k+1) - A_(k-1)),   k≥1.
```
For the forward case, place a first in any slot and b last in any slot, independently. Even when the slots coincide they are uniquely placed. In the reverse case the only forbidden forward construction places both in a slot empty before extension: k A_(k-1) removals. The newly permitted configurations use b→a consecutively in a single slot. The inner vertices before b and after a are two independently ordered paths; cutting that slot into two labeled slots gives k A_(k+1) additions. This partitions all covers, including empty interior. It is an exact simultaneous integer read of all nonfixed as well as fixed paths, unlike the grid-fixed scalar.

For the innermost pair, either flag gives A_k=k². After the second pair,
```
A_k = k^4 + 4 ε k²
```
where ε is its reverse flag. Consequently A_k≡0 mod16 for even k, and A_k≡1+4ε mod8 for odd k. These two invariants persist under every outer extension. In the reverse recurrence for even k, A_(k+1)-A_(k-1) is divisible by8, and multiplication by even k is divisible by16; for odd k the correction is divisible by16 and k²≡1 mod8. Forward multiplication preserves these congruences directly. In particular the Hamilton read A_1 itself is unchanged mod16 by every outer extension, because A_0=0 and A_2≡0 mod16.

Thus for m≥2 pairs,
```
H ≡ 1+4 ε_(m-1) (mod 16)
```
in the outer-to-inner indexing of Hadamard's family. The grid-fixed tiling count F=1+Σ_{j<m} ε_j 2^(m-j) has F≡1+2ε_(m-1) mod4. Every odd F is realizable, but the full labeled path count H is always **1 or 5 mod16**. In particular the binary selector is not a universal odd Hamilton-count selector even if we avoid 7 and 21. Congruence is for labeled paths, not a claim about automorphism-quotiented paths in unrelated tournaments.

For illustration, at three pairs and flags 00,01,10,11 the H values are 1,5,17,37, while F=1,3,5,7. At four pairs, H=1,5,17,37,65,133,241,389. The single-return square law H−1=(F−1)² cannot extend to arbitrary flags (F=11 gives H=133, not101). A finite recurrence up to k=m+1 suffices for any specified m.

## Connection to earlier archive

This is another separation between physical observations and a quotient, parallel to the [marked endpoint/ordinary spectra distinction](https://github.com/eliottcassidy2000/math/commit/148e61412eb030a63f4add01d906b5677d08a657) and the [paired-port run expansion](https://github.com/eliottcassidy2000/math/commit/c77241c9dbcd16e8188f96889ed688aef4fb4857). Here the auxiliary k clock is an exact ordered-cover register: the next Hamilton channel depends on its k=2 neighbor rather than on H alone. Hadamard's paired Fermat/Mersenne reflection module and directed deletion–contraction give the geometric enclosing operation. The parity budget is not a full read of the branching interior; it is a sharp obstruction within this one family, not a proof of Chan–Pak.
