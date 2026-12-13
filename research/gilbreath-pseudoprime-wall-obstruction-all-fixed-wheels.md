# Fixed prime wheels, PNT scale and Shiu strings still cannot force a binary wall

**Proved synthetic obstruction.** There is an increasing odd integer tape q_i with all of the following:
1. (q_i\sim i\log i), and (q_{i+1}-q_i=(1+o(1))\log i).
2. For every fixed prime p, all sufficiently late q_i are coprime to p (so every fixed prime wheel eventually passes on the same tape).
3. The color word (c_i=(q_i-1)/2\bmod2) has arbitrarily long strings of both colors.
4. In every fixed Gilbreath half-gap column there are infinitely many heights **at least 3**, including along each aligned terminal dyadic phase. Thus no column becomes a genuinely binary wall.

This sharpens the warning in [the fixed-column impulse analysis](https://github.com/eliottcassidy2000/math/commit/4405e388f228938b04bca7a6baa590ab06d9fe9b). The tape is not an actual prime sequence and is not claimed to have Shiu strings at every modulus. It shows that the mod-four string property, even with all fixed wheel tests and the correct asymptotic size of gaps, is insufficient by itself.

## CRT without disrupting the scale

Choose any binary color sequence c with arbitrarily long strings of both colors, for example alternating runs of lengths 1,2,3,… . Fix q_0 odd, coprime to 3 and 1+2c_0 modulo 4. At every step insist that the half-gap h_i is a multiple of 3, and enforce its parity (h_i\equiv c_i+c_{i+1}\pmod2). This keeps q_i fixed in its nonzero class mod 3 and realizes the desired colors.

Let the active odd wheel W_i be the increasing product of 3 and finitely many further odd primes, tending to include every fixed prime with (W_i=o(\log i)). For instance use stage thresholds at least \(\exp(W_i^2)\). In addition to the previous constraints, for each active prime p>3 prescribe (q_i+2h_i\equiv1\pmod p). This is a linear condition on h_i because 2 is invertible at p. It is valid even on the first step enabling p, when q_i might not yet be a unit there. All conditions specify one CRT class modulo 2W_i. Choose a positive h_i in it within O(W_i) of ((\log(i+2))/2) (the finitely many small i do not matter). This gives the gap asymptotic, hence the size asymptotic by summation, and each fixed wheel works from its activation onward. It even realizes asymptotically regular-size gaps rather than merely a Cramér-style upper envelope.

## Integer obstruction retained across all depths

Every original h_i is divisible by 3, and every later absolute difference is still divisible by 3. The correct parity identity on any fixed column (i) is (b_i(t)=T(c_i,c_{i+1},\ldots)(t+1)), where T is the binary Pascal transform. [The terminal-phase criterion](https://github.com/eliottcassidy2000/math/commit/4405e388f228938b04bca7a6baa590ab06d9fe9b) applies to this chosen color word: on every dyadic scale the terminal subsequence is nonperiodic, hence is odd infinitely often. A positive odd multiple of 3 is at least 3. No fixed column ever settles to binary.

If only a finite wheel is required, there is an even simpler bounded-gap version: take its odd product W, a starting unit, and half-gaps W or 2W according to the desired odd/even choice. After the first difference the array is W times the binary Pascal array. Use W≥3. Thus the obstruction occurs even with a fixed gap cap depending on the chosen wheel. It does not contradict sharp wheel cutoffs with a small fixed absolute cap, nor does it retain the full distribution of primes modulo 3 (the construction holds that class fixed). Any use of stronger arithmetic has to keep that distinction.


## Strengthening: one hidden prime defeats any finite suite of full residue statistics

For any odd prime ℓ the same construction can keep every half-gap divisible by ℓ while enforcing **both** of the following for **every modulus coprime to ℓ**: uniform frequencies among its reduced residue classes, and arbitrarily late strings of every prescribed length in every single reduced class. The pseudo-primes still satisfy both size asymptotics, eventually avoid every fixed prime (including ℓ), and are infinitely orange on every fixed wall. Thus any finite list of such complete modular statistics can be accommodated simply by choosing a hidden ℓ outside that list.

For the construction take nested moduli (M_s\mid M_{s+1}), coprime to ℓ, eventually divisible by every integer coprime to ℓ. Activate them slowly enough that (M_s=o(\log i)). Enumerate the units of each (M_s) in a way compatible with reducing the enumeration of (M_{s+1}): reduction on units is onto with equal fiber sizes, so list one lift per smaller unit in each of the successive blocks of length (φ(M_s)). Thus cycling through the list at index i automatically projects to the same cyclic index in every earlier modulus. Apart from an exceptional set of indices of density zero, prescribe the corresponding cyclic residue at the currently active (M_s).

To supply strings, enumerate requests (m,a,L) with m coprime to ℓ, a a unit, and L a length, repeating each infinitely often. After the active modulus contains m, override L consecutive indices with units reducing to a. Choose these intervals disjoint and so far apart that the number of overridden indices up to each new block endpoint divided by its starting index tends to zero. The overrides leave all individual and joint frequencies on every fixed coprime modulus unchanged, while giving exactly the requested strings. In particular the mod-4 color has the Shiu property.

Keep q_i in a single nonzero class modulo ℓ, and always prescribe a unit modulo the active (M_s). Choose the next q in that CRT class nearest (q_{i-1}+\log(i+2)), taking any positive suitable increment at the finitely many small indices. The correction is (O(\ell M_s)=o(\log i)), so both asymptotics persist. The numbers are odd once 2 is active, and their half-gaps are divisible by ℓ. The dyadic terminal tick argument gives infinitely many odd heights on every fixed wall; such heights are at least ℓ. Uniformity modulo ℓ itself necessarily fails, which precisely identifies the arithmetic information that is not reproduced.
