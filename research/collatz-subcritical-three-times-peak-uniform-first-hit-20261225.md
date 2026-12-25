# Uniform first-hit time for physical peak strictly below three times the root

25 December 2026. Strengthens [the finite physical-window entropy bound](https://app.slack.com/archives/C0CR5PHT4LR/p1798235423147749) on the strict subcritical peak range K<3. It is an unconditional necessary bound for a genuine bounded-peak no-drop prefix, not a statement that arbitrary Collatz paths have peak less than 3x.

**Theorem.** For each fixed 1<K<3 there is a finite constant T_K such that every nonrepeating positive shortcut Collatz prefix staying in [x,Kx] has length at most T_K. In particular, whenever a first descent exists and the entire pre-drop peak is at most Kx, the first-drop time is bounded by T_K+1, uniformly in x. For all sufficiently large x an infinite prefix staying in this fixed band is impossible even without a nonrepetition assumption.

## From physical height to a forbidden rotation arc

In the pre-drop prefix itself, two successive zeros 00 are impossible: two halvings of a state ≤Kx<4x land below x. Three successive odds 111 are impossible: the resulting state is >=27x/8>Kx. Hence between consecutive even steps there are exactly one or two odd steps. After deleting an initial and terminal fragment of at most three steps each, the entire interior is a concatenation of blocks 10 and 110.

At a boundary immediately after a completed block, the actual state y lies in [x,Kx/2], because the last operation was a halving of a state in [x,Kx]. If K<2 there are no such internal boundaries at all. For K≥2 let
    w=ln(K/2),    A=ln(9/8),    B=ln(4/3),    L=A+B=ln(3/2).
Since K<3, w<L. The log of the normalized boundary state s=ln(y/x) lies in the fixed interval [0,w] on the circle R/LZ. A 10 macro acts by (3y+1)/4 and a 110 macro by (9y+5)/8. Accordingly
    s' = s−B+ε,  or  s'=s+A+ε,
where 0<ε≤5/(9x) in either case. Modulo L, both are the SAME rotation step A plus this small positive drift. No assumption about how the macro choices are made is required.

The rotation A/L is irrational: a rational relation between ln(9/8) and ln(3/2) would equate unequal powers of the independent primes 2,3. Put Δ=L−w>0. By density and compactness, choose a finite N=N(K) such that for every initial circle phase one of its first N unperturbed iterates lies in the middle half of the missing arc (w,L), at distance at least Δ/4 from its boundary. More explicitly, take a convergent q of A/L with rotation orbit mesh less than Δ/(2L); q consecutive unperturbed phases then suffice, and such a q exists by irrationality.

After j≤N physical macros the phase differs from its unperturbed rotation by at most 5N/(9x) in circle metric. If
    x > 20N/(9Δ),
the drift is less than Δ/4, so a physical phase must land in the forbidden arc by time N. Contradiction. Thus at large roots the number of complete pre-drop macros is uniformly below N, and the shortcut length is at most 3N+6.

For the finitely many smaller roots, a nonrepeating prefix can contain at most floor((K−1)x)+1 states in the interval; hence it has a uniform finite bound depending only on K. A prefix preceding an actual first descent cannot repeat, because repetition would put the deterministic orbit on a cycle forever and forbid a later first descent. Small periodic non-dropping prefixes are not excluded (for example the cycle through one when K≥2), which is why that qualifier is important.

## Threshold and dictionary

The physical upper limit three is special: the logarithmic boundary width reaches the entire circle exactly at K=3. The proof uses the *literal* last-halving height Kx/2, not merely the odd-step count/density. At equality the missing arc disappears and this argument gives no uniform bound. The entropy saving available there is a separate matter. The same rotating interval mechanism also explains why a bounded-slope abstract grammar can produce extremely long finite histories while the actual magnitudes force a larger peak.

Relevant archive lenses:
- [First-pulse cone repair](https://github.com/eliottcassidy2000/math/commit/4b49eee585217572460b94dc262d436401419e30): the physical peak is a boundary constraint, not a mean-drift estimate.
- [Cooling collar entropy](https://github.com/eliottcassidy2000/math/commit/5442aba1b05b926ef620517835007110de0b4dce): necessary asymptotic entropy of a whole orbit, stronger physical fixed-gap rotation here.
- [Unbounded one-halving paired joins](https://github.com/eliottcassidy2000/math/commit/00ab08fbcb74354fbfb390206b7bdee5fb63eaf2): those constructions control the final multiplier, not a physical peak below three. The theorem shows that arbitrarily long such ascents cannot uniformly obey a strict subcritical peak bound.

No unrestricted first-descent theorem follows; the unresolved paths can leave the band.
