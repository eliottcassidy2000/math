# Large exact-amplitude Gilbreath tapes have a sawtooth cap

**Proved for the finite-wheel model.** Fix an odd squarefree prime wheel W≥3 and an exact absolute difference d>0 between consecutive positive half-gaps. Let H_W(d) be the least cap that permits indefinitely many vertices, all coprime to W. The original [exact-step graph](https://github.com/eliottcassidy2000/math/commit/d8c5c5f049c645f225c4e3c94630d001cce4a596) computes the small amplitudes 1 and 2. At large amplitude the answer is explicit and not monotone:

    H_W(d)=d+r_W(d) for d≥W,
    r_W(d) the positive representative in [1,W] of −d/2 mod W.

More broadly the formula holds whenever r_W(d)≤d; otherwise H_W(d)≥2d+1. For example H_W(W)=2W, yet H_W(W+1)=(3W+1)/2, an abrupt drop of (W−1)/2 when the exact amplitude increases by one. On the wheel through 17, these adjacent caps are 510510 and 382883. This cannot be read off from the two small-amplitude values by a scale law.

## Exactly two available half-gaps

All gaps lie in one residue class mod d. A cap B≤2d permits at most two positive gap values in that class. Any nontrivial tape then alternates a,a+d, with 1≤a≤B−d. The two residue lanes each advance by S=2(2a+d) after two gaps. If any p|W does not divide S, each lane hits zero at p, ruling out indefinite survival. If every p|W divides S, there are at most two excluded start residues per odd prime and the CRT simultaneously avoids them. So a two-value survivor exists exactly when a=r_W(d) is within the allowed range. The sawtooth follows.

Forced divisors reduce even the many-level case. For R=gcd(W,d), every indefinitely surviving tape has all its gaps divisible by R: at a prime p|R the gaps all share one residue, so any nonzero such residue makes the successive vertices an arithmetic progression covering p. Divide gaps by R and divide the point labels modulo W/R by the unit R. Conversely scaling back and choosing unit start residues modulo R restores an original wheel tape. This proves H_W(d)=R·H_(W/R)(d/R), with H_1(d)=d+1. The modulus reduction strips only primes actually dividing d, not all nonunit-looking gap classes.

## Exact finite phase budget on a two-value rail

Fix the first gap to be a, a specified wheel, and d. For p|W with p|S the two lanes can survive indefinitely at p. Otherwise put t=(2a)S^(−1) mod p and let Δ=1+2[−t]_p. Use index zero at the first vertex. After scaling by S, vertices at even index 2j have offset j and vertices at odd index 2j+1 have offset j+t. Along one 2p-cycle the forbidden points are one even and one odd, separated clockwise from the even zero to the odd zero by Δ. Changing the starting residue translates their positions by an even shift, so the exact number of admissible vertices **with the first gap still a** is
    max(Δ−2, 2p−Δ−1).
Indeed after an even zero the first possible even start is two positions later, and after an odd zero it is one position later. If the first gap is instead a+d, swap the starting parity and use max(Δ−1, 2p−Δ−2). Segments that fit each prime separately now fit simultaneously by CRT with the *same* starting parity, and a longer segment fails at a prime attaining the minimum. Thus the finite wheel ceiling is exactly the minimum of these local ceilings (or infinite if there is no nondividing place). This supplies the named phase, not just the number of starting residues; it complements the [alternating wheel phase moments](https://github.com/eliottcassidy2000/math/commit/0485115e7cb5f488e4af894c63f62aacbd47d2b6).

For example a=1,d=1 has step S=6. At p=5 it permits seven candidate vertices starting with gap 1, but eight starting with gap 2; the same length eight also survives the wheel through 5 when started in the correct phase. All ceilings are on wheel tapes, hence necessary upper bounds for actual prime blocks whose primes exceed the filtering primes. Infinite tapes are not infinite prime bands. The four-phase branch instead has two independent middle marks and its own [square-root primorial construction](https://github.com/eliottcassidy2000/math/commit/822badb871430fe08e943d041bdb5f82d3008482).
