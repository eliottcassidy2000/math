# Crypto-notes traversal 000073 — unconditional arbitrarily many prime checkpoints on long rising Collatz segments

Session 140. [000073](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000073-pke-from-number-partitioning) title only. Independent pure number theory.

## Theorem (unconditional, both signed rails)

For every positive integers R and L, there exist **infinitely many prime starting integers p** whose shortcut Collatz trajectory has a finite segment strictly above p at every noninitial step, with no occurrence of 111 in its parity word, containing at least R prime visits (including p), any two selected prime visits separated by at least L shortcut steps. This holds also for the 3x−1 signed rail, restricted to large positive starts. No infinite ascending trajectory is asserted.

Take T_σ(x)=x/2 if even, (3x+σ)/2 if odd, σ=±1. The macro A=110 is (9x+5σ)/8. For a desired number N of macro blocks, set x_0=8^N t−5σ, t a large positive integer. Then for every j=0..N,
`x_j=8^(N−j)9^j t−5σ`
at macro boundaries. For j<N the start residue mod8 is -5σ (3 or5), making the exact next parity word110. The shift x+5σ multiplies by9/8, so each block strictly climbs for t large, and both odd-prefix iterates exceed its starting point too. The whole segment has no111.

Choose any set J of internal indices 1<=j<=N−1. The corresponding linear forms in t have positive distinct slopes 8^(N−j)9^j and constant -5σ. They are **admissible**: for any prime other than5, t=0 modulo that prime avoids divisibility for every form; for prime5, any nonzero t does, since all coefficients are units there. This is an exact simultaneous prime-wheel statement, not separate admissibility tests with inconsistent start residues.

Use the published general-linear-forms Maynard/Polymath theorem as stated in Lemma 2 of [*Solutions of φ(n)=φ(n+k) and σ(n)=σ(n+k)*, IMRN](https://academic.oup.com/imrn/advance-article-pdf/doi/10.1093/imrn/rnaa218/35384579/rnaa218.pdf) ([accessible full text](https://oup.silverchair-cdn.com/article-minimal/5896974)): for every fixed R some K suffices so that any admissible K distinct positive-slope integer linear forms have R simultaneously prime on infinitely many arguments; explicitly K=50 suffices for R=2. Choose K internal indices spaced by h>=ceil(L/3), e.g. j=h,2h,...,Kh and N=(K+1)h. The theorem gives R of those fixed indices simultaneously prime infinitely often. Start at the first selected prime checkpoint. The subsequent segment remains strictly above that prime and contains the other selected prime checkpoints. Every pair gap is at least 3h>=L steps. The first chosen prime form has positive slope, so the starting primes are infinitely many and unbounded.

This is an unconditional consequence of known prime tuple sieve plus the explicit Collatz rail, not Dickson's conjecture. Under Dickson all K of the selected forms could be simultaneously prime, but that stronger assertion is not needed. It proves that even arbitrarily many prime checkpoints, separated by arbitrarily long requested intervals, cannot force the first return below start in any fixed finite horizon. It does NOT show these starts diverge or that primes are consecutive.

## Aliquot / divisor and signed scale consequence

At all selected internal prime checkpoints p_j the shifted values
`p_j+5σ = 2^(3(N−j))3^(2j)t`
have the **same radical**, rad(6t). Consequently φ(p_j+5σ)/(p_j+5σ) is equal at all selected checkpoints, and v2 changes by exactly -3Δj and v3 by +2Δj. Thus for arbitrarily many primes visited on one rising rail, a named pair of opposite valuations transports while the common radical/normalized totient stays fixed. For σ=+ this is p+5, for σ=- p−5, directly in the old shifted-prime and aliquot themes. No assertion of identical σ(n)/n is made.

## Additional exact all-prime checkpoint cutoff for the flexible 14-step macros

For the [071](https://github.com/eliottcassidy2000/math/commit/db58b8b50fbed2acc1c9170a0d8622bae7ffbc0b) macro maps (P x+C_i)/Q with P=19683,Q=16384,C0=41071,C1=44143, P−Q=3299 is prime (trial division to57). Both constants are nonzero mod3299. Repeating either macro alone, at p=3299 the map is a nonzero translation, hence a run of 3299 successive macro checkpoints covers all residues and cannot all be primes exceeding3299. This is the exact all-prime-admissibility boundary: any k+1<=3298 consecutive macro checkpoints are jointly admissible, while k+1>=3299 are not. To see other primes: for p not dividing 6(P−Q), if C_i not divisible by p, choose nonzero affine fixed point -C_i/(P−Q); otherwise use any nonzero initial residue, since multiplier is a unit. At p=2 choose the last checkpoint odd (earlier macro starts odd by parity word); p=3 each noninitial macro endpoint has residue1, and initial residue is free. At 3299 with fewer than3299 checkpoints choose a nonhit residue. Initial class x mod Q^k always has free parameter with coefficient Q^k, a unit at every odd prime, so these local checks really are achievable.

However selecting spaced checkpoints at every s macros with s divisible3299 makes their residues all equal mod3299 and removes this sole obstruction. With those selected times the same Maynard general-linear-forms argument gives arbitrarily many primes on arbitrarily long rising segments even in this specific single-choice length14 rail. This separates a critical prime's exact finite-price condition from general unbounded ascent.

## Three archival connections

- [Odd signed Collatz maps and 61 factors](https://github.com/eliottcassidy2000/math/commit/56c1f38cfdb8cf49373114a06484b4be42cb084c): both rails shift by opposite ±5, and each shared prime-support ladder now admits arbitrarily many actual prime checkpoints unconditionally.
- [September divisor balance p²qr family](https://github.com/eliottcassidy2000/math/commit/99181f1707aff5f8323e21f1cfa86527a3413af1): the radical is a genuine invariant of the selected shifted primes, exactly controlling their identical normalized φ, while prime exponents move in an affine lattice.
- [October Sturmian circles and 3-smooth ladders](https://github.com/eliottcassidy2000/math/commit/a13613de0e10774b862d5743e2b1ce872449c6dd): an explicit rational 3-smooth ladder supplies the common admissible prime tuple, connecting the discrete parity geometry to the actual primes via sieve rather than independent probability.

Peer Littlewood/Fermat's sharp Gilbreath prime-admissibility prices clarify the contrast: an explicit periodic three-rail gap template faces an exponential sieve price, whereas these nonconsecutive Collatz checkpoint forms share an exact admissibility witness at each prime. This is a new theorem on finite segments, not a resolution of Collatz or any original open Erdős conjecture.
