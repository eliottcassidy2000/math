# Exact cutoff for the width-13 mod-five span law

The [two-slope admissibility law](https://github.com/eliottcassidy2000/math/blob/52f5588b54dda9aa81c4d32a224a393ca96c7d61/research/gilbreath-mod-five-sharp-width-eventual-all-scale-span-law.md) is valid at every integer scale **s ≥ 16017**, and this threshold is optimal. At multiples of three the last exception is **6435**. The law fails at exactly **50** positive integer scales; at every nonexceptional scale its specified word is the unique minimizer. This concerns wheel admissibility, not consecutive-prime occurrence.

## Finite certificate of an infinite comparison

For s in residue r modulo L=15015, all wheel masks depend on r and m mod L. Write D=gcd(r,L). If a wheel prime divides s, the offsets at that prime run as an arithmetic progression with step 2m; fourteen offsets exhaust that prime unless m is zero modulo it. Thus any legal m is a positive multiple of D. Let a be the previously certified unique minimum-slope legal template (87 or 155), and let M be its least legal m at this residue. Every competing legal template b has T_b-T_a≥1. After canceling the common factor two in the spans, it can win or tie only if

    s(T_b-T_a) + 13m ≤ 13M.

In particular s≤13(M−D). This bounds the search separately on every residue. Enumerate only eligible m=D,2D,… up to the inequality, tightening the right side whenever a better span appears. Because fourteen offsets cannot cover any prime >13, no larger wheel is needed. The source gives unique minimum slopes: no unbounded tie remains after the inequality prunes the residue.

The [JavaScript replay](https://github.com/eliottcassidy2000/math/blob/4c7c338a370c7c41e5a7630537703337864645db/research/gilbreath-mod-five-sharp-width-exact-scale-cutoff.js) rebuilds all 1024 templates and all their wheel masks directly. It tests 812 candidate offsets after pruning, independently replays the last exceptions by an unrestricted bounded search over m and finds no ties with the selected minimum-slope word at any nonexceptional scale. The ten words attaining a true minimum on exceptional scales are 83, 170, 171, 211, 215, 683, 808, 812, 936 and 940.

## The decisive seam

At s=16016, word 87 uses translation 12012, whereas word 812 uses 3003. The seven-unit shape penalty of the latter is outweighed by its translation saving: spans 1305304 versus 1295294. At s=6435, word 171 gives 416130 rather than the eventual reading 433290.

This distinguishes two mechanisms: the persistent arithmetic slopes come from the shape, while the finite exceptional windows come from the cost of choosing one translation shared by all wheel primes. Neither mechanism places the resulting offsets on consecutive primes.
