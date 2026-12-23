# Crypto-notes traversal 000071 — shortest flexible no-111 rising Collatz blocks and odd-wheel saturation

Session 138. [000071](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000071-pke-from-sublinear-gap-bdd) title only. Independent pure integer dynamics.

## A new explicit counterweight to finite odd-wheel descent tests

Use shortcut Collatz T(x)=x/2 if even, (3x+1)/2 if odd. Encode its parity word 0/1. Let A=110, B=10. Their affine maps (in time order) are A(x)=(9x+5)/8, B(x)=(3x+1)/4.

Two 14-step words
```
P = A^3 B A = 11011011010110
Q = A^4 B   = 11011011011010
```
have nine odd steps, end in 0, never contain 111, and **every nonempty prefix has multiplier strictly >1**. Indeed A^3 before B gives (9/8)^3(3/4)=2187/2048>1; every prefix inside A or B has its minimum relative multiplier at the completed block. Further A strictly increases. Both maps have common slope λ=19683/16384 and constants
```
P(x)=(19683x+44143)/16384
Q(x)=(19683x+41071)/16384
```
Difference is exactly 3072/16384=3/16, a unit at every odd prime other than 3. This is a literal 9/8 vs 3/4 seam commutator, not shared numerals.

Every concatenation of j freely chosen P,Q blocks has fixed length14j, odd count9j, no 111 even across seams, and every intermediate iterate strictly exceeds its initial value for any positive starting integer realizing the parity word. Unique residue class mod 2^(14j) realizes each word (parity-address bijection proved stepwise since odd multiplier 3 is invertible modulo powers of two). Therefore each finite word is realized on an infinite arithmetic progression. By CRT its initial residue can be prescribed modulo any m coprime to6 independently. This does not assert an infinite positive trajectory with this symbolic behavior.

**Minimal flexible block:** among words ending 0, no111, and with every prefix slope >1, the first same-length/same-odd-count pair occurs at length14. Exact exhaustive prefixes through14 give nonempty buckets only:
- length3: h=2: 110
- length6: h=4: 110110
- length9: h=6: 110110110
- length11: h=7: 11011011010
- length12: h=8: 110110110110
- length14: h=9: 11011011010110,11011011011010
Checks are integer inequalities 3^h>2^i. The minimality is within this stated strict ballistic, end-zero class; small affine starts outside it are not excluded.

## Exact finite-wheel transport and Fourier bound

Fix m coprime to6 and a start residue r. Both P,Q are affine permutations mod m. For a uniform independent choice of j blocks the endpoint has law
`Y=λ^j r + C_j + Δ Σ_(i=0)^(j−1) λ^i ξ_i (mod m)`,
where Δ=3/16 is a unit, ξ_i independent fair bits, C_j the common Q base carry. This follows by composing two affine maps of equal slope. Hence endpoint support grows at least one per block until full: after scaling by the unit λ, union a nonempty support with its translate by a unit Δ. A finite subset invariant under a unit translation in Z/m is either empty or the entire cyclic group. All m residues occur by j<=m−1, uniformly in r, while every trajectory still satisfies the no111 strict ascent constraints.

Sharper asymptotic: put p=19683, q=16384, λ=p/q>1, ρ=cos(π/(p+q))<1 and L=ceil(log(m)/log(λ))+1. For every nonzero character k modulo m, consider least absolute representatives r_i of kΔ λ^i. If |r_i|<m/(p+q) through one block of L indices, then q r_(i+1)−p r_i is a multiple of m of absolute value <m, so is zero. Thus |r_i| grows exactly geometrically by λ starting at least1; by L indices exceeds m/(p+q), contradiction. Every L consecutive character weights therefore includes one Fourier factor |cos(π r_i/m)|<=ρ. Independence gives, by Fourier inversion,
`|m·Pr(Y=y)−1| <= (m−1) ρ^floor(j/L)`
for every endpoint y. In particular **all endpoints realized after O(log² m) macro blocks**, with explicit constants (the stated estimate is not optimized). This is a rigorous modular saturation obstruction with prescribed initial residue and prescribed total odd count, not a proof that actual parity choices are random. For any fixed finite coprime-to-six wheel, arbitrary large lengths of strictly ascending no111 paths can carry every terminal residue, including from any specified initial residue. Pure endpoint residue exclusions will need additional information.

Exact support-growth controls:
5:3, 7:3, 11:4, 13:5, 17:5, 19:5, 23:6, 25:5, 29:6, 31:5, 37:7, 49:8, 77:8, 89:9, 97:8, 101:9, 125:7, 127:7, 143:9, 169:10, 175:10, 211:10, 251:10, 257:10, 343:11, 1001:18
where m:k means the first macro length attaining all endpoint residues from zero. For example m=127 covers at 7 (minimal entropy ceiling), 175 at10, and 1001 at18.

The same finite-prefix statement transfers to the opposite signed affine rail (3x−1)/2 after negating constants. Since each macro slope >1 and each prefix has slope >1, choose the positive start larger than the finitely many threshold ratios needed for both block types; each block increases and every prefix exceeds its own block start. Parity-address bijection and modular unit difference persist. Again no infinite descent conclusion.

## Past themes and peer

- [Rotated 9/8 Collatz rails and square-sum three-bridge](https://github.com/eliottcassidy2000/math/commit/cb77b8a0cfed7809221fb964e6ca799d63636121): the explicit A/B splice gives a same-slope unit carry difference, moving from single rail to an independent block bank.
- [Golden-mean parity words and beta-map](https://github.com/eliottcassidy2000/math/commit/f9d97b904a57ffcacf61a450bb1ff04a6f72f02f): the finite forbidden-word condition no111 and strict prefix inequality hold on every independently chosen macro word; the new shortest flexible branch is 14 rather than a single maximal-product rail.
- [September Haar-Markov Collatz digit chains](https://github.com/eliottcassidy2000/math/commit/246ccb871fdd758b81bd2002dba09ec60799b470): exact conditional finite-wheel residue mixing is derived for a deliberately constructed family, with fixed odd count and guaranteed ascent, not from a heuristic independence assumption on primes or actual infinite orbits.

Peer work on long no111 ascents and the first-hit Young wall is strengthened by the simultaneous endpoint control: even full finite odd-wheel saturation coexists with arbitrary prescribed finite ascent. What remains is a constraint coupling unbounded geometry, not just any fixed wheel or length cutoff.
