# Mod-three cycle sieve raises the restricted distinct-entry floor to 169,367,095,004

2026-12-25. Uses [the stratified tariff](https://github.com/eliottcassidy2000/math/commit/d53b8294914ecdd608fe4b07c3d47c9496ca76a9), [Heraclitus's exact residue-bank sieve](https://github.com/eliottcassidy2000/each-problem/commit/b34f1ddb4f9e99f7ce70ec16579174b2b780e141), and [packed BigInt replay](https://github.com/eliottcassidy2000/math/commit/da79172d96b779e13ebd58c5fad5eb1818572dfd). Applies to primitive positive cycles in the mixed-rise/cooldown language whose odd macro entries lie in [2^86,2^118]; arbitrary individual macro multipliers allowed. Every actual cycle entry must be prime to3.

New exact prime-to-three upper-band rank counts for physical [2^96,2^118], d=41,42,43:
22906468204, 5726617759, 1431660638.
Unrestricted earlier counts:
34359720424, 8589930156, 2147484247.
Savings in the distinct excess bill at those three depths: 15032388226. Code stores the right scaled address residue in separate 3-adic residue buckets, retaining high-limb sorting; for each left address and lift modulo 8^d, only allowed residue bins are queried. A complete 3*8^d period contains exactly 2*2^d allowed starts.

In the eight lowest height subbands, the shallow-depth counts were exact complete M=8^d period counts through d=27. If P=2^(82-3d) such periods occupy one subband, the admissible count is bounded above by (2 floor(P/3)+P mod3)*2^d, by grouping whole 3M periods and leaving the last at most two M periods unfiltered. Sum for the eight thresholds 23,25,26,27,29,29,30,31 through depth27: upper bound 66337112064, replacing 98784247808 and saving 32447135744. All other counts remain their known unrestricted upper bounds.

The total exception cost falls from 148271776314 to 100792252344. The same exact lower cone cost 7047820303457 and support 41+18/1024 give
 (7047820303457-100792252344)*1024 > 42002*169367095003.
Thus m>=169367095004. This is a conservative support, not the globally sharp hull nor a full mod-three rerank. The newly derived [coolant-adjusted telescope](https://github.com/eliottcassidy2000/math/commit/f4e5f44ffca935f4d7cc058309c8fec772a5bee5) can further reduce the gap weight for each literal residue bin; not used here. No unrestricted Collatz proof.
