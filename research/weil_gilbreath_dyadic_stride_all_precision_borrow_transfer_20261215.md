# All-precision carry bank for dyadically skipped Gilbreath outputs

Combine the [exact contiguous borrow valuation](https://github.com/eliottcassidy2000/math/blob/67f0cd6a4458e6e1bed5a1952b52b14e414992e9/research/gilbreath_shared_carry_all_borrows_exact_saturation_and_block_decoder_20261215.md) with the [dyadic skipped-output mod-4 result](https://github.com/eliottcassidy2000/math/blob/36475cab44cd11c0de184b8786861f671b634b66/research/weil_gilbreath_mod4_dyadic_stride_and_pair_carry_banks_20261215.md). For any finite starts A, the physical site x in Pascal row u receives surcharge min over v=x−a∈[0,u], a∈A, of ν₂ binom(u,v). A site of surcharge b needs max(0,s−1−b) bits for result modulus 2^s. Denote by P_k(A;z) the histogram polynomial with coefficient at z^b equal to the number of finite-surcharge sites. This is a formal signed-fold address bank and not a bound on the signs.

## Exact two-polynomial transfer for a stride

Take A=a+2^h T and let K=k−h, with 0≤h≤k. Translation by a does not affect the histogram. Define L_h^0(z), L_h^1(z) by
```
(L_h^0,L_h^1) = (1,0) [[3,z],[1,3z]]^h.
```
For an individual Pascal row V on the reduced grid, write Q_V(T;z) for its surcharge histogram. Then the exact all-precision transfer is
```
P_k(A;z) = L_h^0(z) Σ_(0≤V<2^K) Q_V(T;z)
         + L_h^1(z) Σ_(0≤V<2^K−1) z^ν₂(V+1) Q_V(T;z).
```
In particular there is only one weighted reduced-width histogram in addition to the ordinary one.

Proof: write the row u=2^h U+a₀ and x=2^h w+r. Every offset v=x−2^h t on this site has the same low digits r. Subtracting r from a₀ contributes a fixed borrow count c and a fixed outgoing borrow e that enters the high block. When e=0 the high cost is ν₂ binom(U,w−t). When e=1 it is ν₂ binom(U−1,w−t)+ν₂(U), valid for U≥1 and offsets w−t≤U−1. This follows directly from the binary digit-sum formula with incoming borrow:
`pop(v_high)+pop(U−1−v_high)−pop(U)+1`.
Since c,e do not depend on the selected start t, taking the cheapest occurrence can be done in the high block without losing the low mark. From incoming bit 0 the possibilities for (row bit, offset bit) have multiplicities 3 with no outgoing borrow and 1 with a borrow; with incoming bit 1 they are 1 and 3. Each outgoing borrow costs one z. Summing produces the displayed matrix. At z^0 this recovers the prior factor 3^h exactly.

If T is a consecutive strip of width B≥2^K and K≥1, every Q_V is simply B+V concentrated at surcharge zero. The closed form in this case is
```
L_h^0(z) [2^K B + 2^(K−1)(2^K−1)]
+ L_h^1(z) [B+2^(K−1)−1] Σ_(t=0…K−1) 2^(K−t−1) z^t.
```
To see the second sum, indices U=V+1 with valuation t form a uniformly spaced family, mean 2^(K−1). At N=B=32, stride 2 gives histogram (1896,312,156,78,39), versus (1520,0,0,0,0) at stride 1. At modulus 16 the stride-2 bank has 2,364 sites and 6,468 correction bits. Exact transfer was checked against direct physical offset minimization in 490 cases at k≤7, including irregular T.

## Sharp saturation for any even-strided nonempty starts

If all starts share their parity and N=2^k≥2, the bank keeps adding addresses all the way to modulus **2^(k+1)**, no matter how many starts are taken. Use row u=2^(k−1) and site min(A)+1. Only the first start can reach that site, because all the other starts are at least two higher; its offset is 1. Thus the surcharge is k−1 exactly. No site can exceed k−1 for a row below 2^k. In particular at depth 32, stride 2 still buys new physical addresses at mod 64 even if width 32, while the consecutive strip reaches all physical sites already at mod 4. This is a strict fixed-address effect, not a return to a one-apex accounting.

Archive inputs: [Rule 90 clocks and arithmetic carries](https://github.com/eliottcassidy2000/abstract-structures/blob/75917d43bfa357263f5c021fe07c081862359a77/abstract-concepts/rule90-conjugate-clocks-and-arithmetic-carries.md) distinguished the address from the lifted value; the [all-precision contiguous two-polynomial calculation](https://github.com/eliottcassidy2000/math/blob/592711e6278608256dfbee2d1768069452e1707a/research/gilbreath_all_precision_carry_histogram_two_polynomials_20261215.md) distinguished the two incoming states; [the lattice of exact named Witt returns](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3c1c523b29273b7ebb38d8dbdf9bb4f97553a5fc/notes/marked-witt-unit-return-two-stride-incompatibility.md) warns against replacing measured shifts by freely reselected sections. The saturation result does not optimize all narrow strips or bound any statistic of actual prime gaps, and does not affect the unsolved prime-2 wall.
