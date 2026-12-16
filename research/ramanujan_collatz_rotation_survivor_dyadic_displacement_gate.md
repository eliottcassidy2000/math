# Which cyclic ballot survivors recur at rotated cuts on the same Collatz orbit?

The [cyclic-rotation lower bound for the formal ballot sieve](https://github.com/eliottcassidy2000/math/blob/9b41d7163a0f384899711a434e35ca78da7e076e/research/collatz-two-ended-moving-barrier-removes-loglog.md) allows each rotation of a word to choose its own seed. Overlapping length-k windows on one given orbit do not have this freedom. The following exact gate distinguishes those two settings. It uses the [named affine return progression](https://github.com/eliottcassidy2000/math/blob/364127c874fbbcb11002bea878caf45359dde534/research/collatz-dynamic-ternary-endpoint-occupancy-logarithmic-gain.md) and complements the [same-word repeat spacing and variable-time collision examples](https://github.com/eliottcassidy2000/math/blob/44d55ffe521c4fa4a0449a4603efb00a26c7746e/research/heraclitus_collatz_marked_return_spacing_first_crossing_collisions_20261216.md).

**Rotation gate.** On either signed shortcut rail, let the observed length-k word at x be w. Let y=T^k(x), Δ=y−x, and for 0≤j≤k write w=uv with |u|=j. The length-k word actually observed at T^j(x) is vu if and only if 2^j divides Δ. In particular, on a nonrepeating orbit exactly min(k,v₂(Δ))+1 of the k+1 cuts pass (the j=k cut tests one full repeated copy). If both endpoints are in a height interval of length L, at most min(k,floor(log₂ L))+1 cuts pass for Δ≠0.

Proof: the first k−j letters at the later starting time are already the observed suffix v. Its remaining j letters are the prefix actually seen at y. These equal u exactly when x and y have the same length-j address, equivalently the same residue modulo 2^j by the shortcut cylinder bijection. If v₂(Δ)<k, the next address bit after those common bits is forced to disagree, not merely unknown. Formal rotations realized at unrelated shifts or on separate orbits are not ruled out.

## Extra charge in a named return bank

For a fixed w of odd count o, admissible seeds form one class x₀+2^k t. Their displacement is Δ₀+(3^o−2^k)t. The slope in t is odd, so a rotation by cut j passes on **one exact class modulo 2^j in t**, or one class modulo 2^(k+j) in the original starting height. The fraction of starts in that named progression passing the cut is 2^(−j). In simultaneous input, output and displacement windows of lengths L,R,D, the extra cut multiplies each of the three original spacings by 2^j. Thus that word contributes at most
```
1 + 2^(-j) min(L/2^k, R/3^o, D/abs(3^o−2^k)).
```
These are three views of the same thinning, not factors to be multiplied. If y also follows u, the rotated displacement is exactly (3^o_u/2^j)Δ, because both x and y propagate through the identical prefix affine map. When the prefix is above the ballot barrier, its bare multiplier is at least one, so a passing rotation cannot shrink a nonzero initial displacement.

## Scope

This gives an arithmetic exclusion for cyclically rotated survivors **on an overlapping fixed-orbit occurrence**, rather than a smaller count of abstract survivor words. It says nothing about visits of nonrotated survivors and does not eliminate the leading “one per word” term when the starting interval is already shorter than 2^k. To improve the full occupancy exponent, one still needs a reason indispensable candidate visits pair up as overlapping rotations or share a stricter carried residue. Exact replay: 476,000 cuts through k=14 across both rails.
