# Counting the optimal guard banks and the ambiguity of an erased address

Start with [Hadamard's minimum-total guard classification](./gilbreath-six-driver-all-minimal-total-guard-banks.md). Use ordered addresses modulo M=16·27·25·49=529200; each bank has ten named addresses. The exact count is the product of these independent local counts:

|prime|ordered local charts|
|---|---:|
|2|16 · (10!/4) · 2^8|
|3|9 · (10!/2) · 6 · 3^8|
|5|(10!/2^5) · 20^5|
|7|35 · (10!/2^3) · 42^3 · 7^4|

Choose the doubled classes first, assign named addresses to classes, then lift each singleton arbitrarily and each double injectively into the next digit. CRT combines each column independently. In particular there is no hidden label matching cost between the primes. The full affine group modulo M acts freely on the ordered banks: at every prime at least two entries differ by a unit, so an affine map fixing every entry has slope one and translation zero in each prime-power factor. For **unordered** banks the translation subgroup is still free. A stabilizing translation has order dividing ten; its order-two part would force all mod-8 multiplicities even, and its order-five part would force all mod-5 multiplicities divisible by five. Both contradict the local charts.

## One erased address is not a reconstructed boundary

Fix nine named columns from an optimal bank and erase one column's address. This is an erasure of a read address, **not** an erasure of its reported value. Each prime permits the following exact number of replacement addresses modulo its prime power:

|prime|erased address from a singleton|erased address from a double|
|---|---:|---:|
|2|2|4|
|3|3|18|
|5|never|4|
|7|7|30|

With a singleton erased the missing first-digit class must be restored, giving all next-digit lifts. At 2 a destroyed double can be moved to any of the four singleton classes that have parity opposite to the surviving double; the new lift must be its mate's complement. At 3 any of the nine classes can be doubled, with two choices for the new lift. At 7 any of the five singleton classes can be doubled, with six choices. At 5 the unique deficit has to be filled with a different next digit. The local choices multiply, giving **at least 168 and at most 8640** globally optimal replacements, both attained. In a uniformly chosen ordered bank with a fixed erased label, the choices at the four primes are independent, and the mean number of replacements is (14/5)·6·4·(104/5)=34944/25.

This prices reconstruction of the named guard *chart* in the arbitrary-integer-driver model. It does not weaken the existing guarantee when locations are known and values erased, nor show that a prime-driver tape cools.
