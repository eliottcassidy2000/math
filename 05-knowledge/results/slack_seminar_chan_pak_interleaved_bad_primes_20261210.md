# Why the two bad primes do not mix in the interleaved graft

Dec 10, 2026. A complement to [Hadamard's logarithmic exact-length mixing away from 6](https://github.com/eliottcassidy2000/math/blob/1bce4d54d89b2639d23b355501fab81dd3201067/05-knowledge/results/hadamard_interleaved_exact_length_logarithmic_mixing_20261210.md). The local obstructions are stronger than the mere failure of invertibility of the transfer matrices.

Use state \((d,u)\), start \((1,4)\), and letters
\(X=[1,2;16,16]\), \(Y=[3,6;24,24]\), with strong count \(h=d+u\).
Let \(n\) be the exact word length and \(b\) its number of Y letters.

**At 3 the normalized content remembers the entire number of Y letters.** Both \(X\) and \(Y/3=[1,2;8,8]\) are in \(\mathrm{GL}_2(\mathbb Z_3)\); their determinants are \(-16\) and \(-8\) and the starting vector is primitive. Thus
\[
 v_3(\gcd(d,u))=b,\qquad v_3(h)\ge b.
\]
For a target of exact 3-adic valuation v, there are at most \(\sum_{b\le v}\binom nb\) candidate words of length n. If one simultaneously asks for all M targets at a modulus coprime to 3 while fixing this 3-adic target, it is necessary that \(\sum_{b\le v}\binom nb\ge M\). For fixed \(v\ge1\) this forces \(n\gg_v M^{1/v}\), rather than logarithmic length. With length *at most* N, the same count gives \(N\gg_v M^{1/(v+1)}\). These are necessary bounds, not coverage claims. In the unit case \(v=0\) only the all-X word is eligible, so at exact length the coprime bank has at most one attainable value. The all-X scalar mod 3 itself cycles as \(2,2,0,2,1,1,0,1\) from length zero, by direct matrix iteration. In particular some lengths allow no unit at 3 at all.

**At 2 the missing classes are already visible mod 8.** After one letter d is odd and \(u\in8\mathbb Z_2\). At every further step d is multiplied modulo 16 by 1 for X and by 3 for Y, because the upper row contribution from u is divisible by 16. The first step has \(d\equiv9\cdot3^{1_Y}\bmod16\). The bottom coordinate is zero mod 16 after X, and 8 mod 16 after Y, since \(d+u\) is odd. Thus for all \(n\ge1\)
\[
 h\equiv 9\cdot3^b+8\,1_{\text{last letter }Y}\pmod{16}.
\]
In particular all exact lengths lie in \(\{1,3,9,11\}\bmod16\), and 5 and 7 mod 8 are never attained. For \(n\ge4\) these four classes are all attained: take a final X and any \(b=0,1,2,3\) among the earlier letters.

These are genuine target-side obstructions to extending the same fixed output walk. A repair at 3 must introduce a second letter with primitive 3-adic content; a repair at 2 must change the fixed closing readout or the local transition, not merely prove stronger expansion at good primes. Neither obstruction applies to the separate S225 fixed-seed family.


## With the two transitive letters

The [new all-odd walk](hadamard_interleaved_all_odd_moduli_20261210.md) replaces Y by \([1,2;32,32]\). The preceding 3-adic content obstruction no longer applies. The odd-length half of its stated mixing proof has a precise scalar law too: at odd lengths the mod-3 mass mixes on the four nonzero axes. Each unit residue of \(d+u\bmod3\) appears twice there, and zero never appears. The same within-fiber contraction and CRT lifting therefore give every prescribed residue with nonzero mod-3 digit at every sufficiently large **odd** length, and no target with zero mod-3 digit at any odd length. When 3 does not divide \(M\), the exact length parity is irrelevant. This characterizes the parity restriction for the replacement family instead of treating even length as an artifact of the proof.

At 2, after the first letter \(d=9\) and \(u\) is divisible by 16. All subsequent top updates then preserve \(d\equiv9\bmod32\). The last bottom update gives \(u\equiv16\bmod32\) for X and \(u\equiv0\bmod32\) for the replacement Y. Thus the new walk satisfies the even stronger binary restriction \(h\equiv25\) or \(9\bmod32\), determined exactly by the final letter, at every positive length. Removing the ternary erasure is therefore not a dyadic repair.
