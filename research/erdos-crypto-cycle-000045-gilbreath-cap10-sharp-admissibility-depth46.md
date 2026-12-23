# Cycle 112/223 — 000045: Cap10 Gilbreath binary cutoff46 is SHARP for admissibility

Pinned 000045 title inspires hidden-versus-visible state; independent pure prime-gap mathematics. We close the sharpness question left in [cycle044](https://github.com/eliottcassidy2000/math/commit/6d07eb4610ea9f48ccb8cb756ee2c34062284aa5).

**Result.** Full binary cleaning for prime-gap cap10 at depth46 is the exact sharp cutoff in the all-prime-admissible normalized offset model. A 47-site admissible tuple (46 gaps<=10) gives depth45 half-gap output2. The previous theorem proved every 48-site admissible tuple gives binary at depth46. Therefore the eventual actual-prime cutoff is also exactly46 conditional on Dickson's prime-tuple conjecture. Unconditionally this is a sharp admissibility result and actual upper bound only.

## Exact witness
```
0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,
114,124,126,136,144,154,162,172,180,186,192,196,204,210,
220,226,232,240,246,250,252,256,262,264,274,276,280,282,292
```
All gaps in {2,4,6,8,10}, span292. The residue class counts at primes2,3,5,7,11,13,17,19,23,29,31,37,41,43,47 are respectively
```
1,2,4,6,10,12,16,18,22,27,29,32,30,35,33.
```
Each strictly smaller than its prime. Larger primes cannot be covered by 47 points, so all-prime admissibility is exact. Mod4 positions repeat after32 indices, as predicted by our necessary parity register. The exact absolute difference of the 46 half-gaps at depth45 is2. Replay:
```
a=[...47 offsets above...]
x=[(a[i+1]-a[i])//2 for i in range(46)]
while len(x)>1: x=[abs(x[i+1]-x[i]) for i in range(len(x)-1)]
assert x==[2]
assert all((a[i+32]-a[i])%4==0 for i in range(15))
```

## More efficient two-lane search
At threshold47, Cauchy's wheel-container recursion gives 32,580 containers. The two synchronized blocks have respective lengths32 and15. For each possible start of second lane b and each possible start a of first lane matching mod4, advance both together for 14 columns, then only first lane. A dead continuation can be cached by (column,last_first,last_second), with b and container fixed. Future feasibility depends only on these indices: all earlier points satisfy gaps/periodicity, and every subset of the admissible container is already admissible. It is safe to cache a dead state, but not to merge successful states for nonlinear absolute-difference computation: two distinct prefixes reaching the same indices can give different final difference values.

The search first found the above witness after 8,761,446 recursion calls, 417,275 dead-state cache hits, and 121,000 distinct normalized completed period-compatible shapes (120,999 output0, one output2). **The search was stopped at the first high witness; these are not total counts at threshold47.** The complete threshold48 census from cycle044 needs no repetition to establish sharpness. The new dead-state cache is the exact dual of a named continuation receipt.

## Conditional actual consecutive primes
Following Cauchy's [all-prime-admissibility construction](https://github.com/eliottcassidy2000/math/commit/f455b6ea588c3bcb3e649e50c64844b70b462ac2), take distinct guard primes q_h>292 for each omitted integer h between0 and292; there are 293−47=246 omitted offsets. Choose starting residue n_0 modulo product Q so n_0≡−h mod q_h. For every selected offset a_i the forms Qm+n_0+a_i are nonzero modulo each q_h, and at all other primes the original offset admissibility gives a permissible m residue. Hence the affine tuple is admissible. Dickson's conjecture then gives infinitely many m with all selected forms prime; for sufficiently large m every omitted intermediate integer is composite by its guard. The actual consecutive-prime run then has exactly this half-gap shape and its depth45 value2. Thus conditional sharpness of the actual cutoff, not only of a relaxed arbitrary residue system.

## Historical roots and peer connection
- [Fermat-indexed simultaneous prime tuple divisibility](https://github.com/eliottcassidy2000/math/commit/835833251637615f33063f49080ede1708087996): CRT guard constraints must be simultaneously named, not an assertion that primes independently occur.
- [Session198 sharp C3 source cutoff](https://github.com/eliottcassidy2000/math/commit/b4d7029b02520814c472105c42fd0d00cab92003): supply a boundary witness to turn an upper horizon into a true sharp cutoff.
- [June sharp arc-complexity HYP2840 contiguous versus gapped budget](https://github.com/eliottcassidy2000/math/commit/b79bde8e01e9a42ae24fcf889486bd0ec67f4421): gapped position sets require preserving the actual max-gap constraint in each synchronized lane.
- [Cycle044 period32 exact enumeration](https://github.com/eliottcassidy2000/math/commit/6d07eb4610ea9f48ccb8cb756ee2c34062284aa5) and [Cauchy all-prime bounded-gap run theorem](https://github.com/eliottcassidy2000/math/commit/f455b6ea588c3bcb3e649e50c64844b70b462ac2). This is a sharp bounded-cap theorem, not a global Gilbreath proof or a proof of Dickson.
