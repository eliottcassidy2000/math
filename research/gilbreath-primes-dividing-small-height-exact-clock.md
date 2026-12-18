# Peel the primes dividing the small Gilbreath height without losing the middle endpoint

This complements the [five-wheel charts for 5∤a](https://github.com/eliottcassidy2000/math/blob/55afd043d7a3bd4d272d5a32a9a65f07681f1b58/research/gilbreath-five-wheel-switch-invariant-and-one-way-drift.md). The hard cap-291 pairs have 5|a. In that branch a sufficiently long word does not need a five-state position register: the low heights are rigid modulo 5. The middle endpoint, however, cannot always be divided by 5 along with the block boundary.

## The exact small-height prime test

For a high alternating word let the folded pair have low x, high x+b and order e. At each transition x changes by ±a and e toggles; the physical origin advances by 4x+2b. Suppose p is an odd prime dividing a. Every low height has the same residue x modulo p. Thus regardless of the signed sequence of small moves, the entire endpoint tape mod p agrees with a rotation of the literal period-four gap tape (x,x,x+b,x+b). This also holds for partial pairs, by associating each first or last dangling gap with its original low residue and keeping the order mark.

Put t=2x+b mod p. If t≠0, apply the [zero-alternating exact next-prime law](https://github.com/eliottcassidy2000/math/blob/aa2832bf192eba434ce262700ee924775925106b/research/gilbreath-zero-alternating-plateau-exact-next-prime-phase-law.md) to that residue tape: shifting physical offsets gives four forbidden positions with gaps u,u,2p−u,2p−u, where u is the shorter representative of 4k+1 and k≡−x/(2t). No positivity or ratio hypothesis on the two literal gap representatives is needed for this modular computation. A p-avoiding window has at most p+|u−p|−2≤2p−3 half-gaps. In particular L≥2p−2 forces p|(2x+b). If t=0, every complete-pair origin is constant modulo p and the middle endpoint alternates between offsets −b and +b. For a word containing both complete-pair orders the number of allowed boundary-origin residues is therefore exactly p−1 if p|b and p−3 otherwise. The small prime 3 vetoes the second case rather than merely reducing the count.

## Simultaneous peeling and the missing endpoint mark

Let g be the product of the odd prime divisors p of a with 2p−2≤L. For a long word containing the two complete-pair orders, all wheel tests at these primes reduce exactly to

    2x+b = 0 mod g,
    number of starting boundary residues = ∏_{p|g} (p−|{0,b,−b} mod p|).

A zero factor kills the word. If inspecting actual primes instead, the same necessity holds when every endpoint is greater than all the peeled primes. All low heights now lie on a single progression x=x₀+gX, where 0≤x₀<g is the solution above. The signed step becomes ±a/g, and the pair advances in the divided coordinate become 4X+C, where C=(4x₀+2b)/g is integral.

For any prime q coprime to g, write the physical pair origin P=P₀+gY with P₀ a fixed representative modulo g, and use the inverse of g modulo q. Test the three endpoints at

    B,  B+2X+2(x₀+eb)/g,  B+4X+C,
    B = Y+P₀/g   (mod q).

Here the fractions in the middle endpoint are modular, not integer quotients. This is an exact smaller folded graph: after removing g, the boundary-origin shift is integral and the two middle offsets must retain the bit e. CRT restores any allowed starting boundary residue modulo g independently of the other primes. If g|b, then x₀=0 and the whole tape divides as in the familiar mod-three argument. If g∤b, only the boundary origins share that integer quotient; dropping the marked middle read would accept additional false words. Partial ends still use the original half-gap formula, with the same modular decoding.

## Cap-291 diagnostics

Both height pairs have a=15, and any word on their long frontier is far beyond the 5-wheel threshold of eight gaps. Thus g=15 and in both charts 3|b, 5∤b. For (15,159), x₀=3 and C=22; for (15,162), x₀=9 and C=24. The original low intervals at cap 291 are 1≤x≤132 and 1≤x≤129, respectively. They reduce to **nine** low-height states in each chart: x=3,18,…,123 or x=9,24,…,129. The normalized step is ±1. The old pair-origin wheel at 3 and 5 has precisely (3−1)(5−3)=4 marked boundary classes, independent of the remaining CRT masks.

This exposes the integrally coupled middle read in the [cap-291 packet computation](https://github.com/eliottcassidy2000/math/blob/1f2928dc7ad020f50782997337d1e1a316f5bd2e/research/gilbreath-cap291-packet-upper83.md). It is a structural reduction of the hard 5|a branch, not a logarithmic bound on that branch or a proof of the prime-2 wall.
