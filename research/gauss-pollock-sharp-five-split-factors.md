# Five split factors give a sharp guarantee at the Pollock hexagonal boundary

This continues [Kaczynski's 49/91 transfer](pollock-split-prime-hexagonal-positivity-49-91.md) and [Euler's unconditional cut](euler-pollock-sharp-hexagonal-positivity-radius.md). The packet is (a+x,a−x,3a+y,3a−y), with Q=x²+3y², x≡y mod 2. At Q=27a², a must be even. The question is whether the packet can satisfy both strict cuts |x|<a, |y|<3a, preserving its first and third sums, 8a and 56a³+6aQ.

**Theorem.** If a has at least five prime factors p≡1 mod 3, counted with multiplicity, the boundary packet exists. All four shifted indices can be taken distinct and at least 2. Five is optimal as a guarantee using only this number of split factors: a=2·73⁴ fails both-cut feasibility.

## The phase walk

Let u=√−3 and use z=(x+yu)/2 in the Eisenstein integers. Start at z=3au/2. For each split prime occurrence p in a, the starting factorization includes a copy of both conjugate prime elements π and π̄, of norm p. Transferring any selected subset, replacing π̄ with π, keeps the norm and integrality. Units rotate through multiples of 60°. For a transfer of phase θ modulo 60°, choose the closest unit-rotated point to vertical. Its |x|/a is √27·sin d, where d is the distance from θ to zero on that circle. Both cuts hold exactly when 0<d<arcsin(1/√27) (for some unit). The lower endpoint is the vertical obstruction; the upper endpoint is the horizontal-coordinate cut.

Order any five split factors, with multiplicity. The six partial phase sums, starting at zero, have a circular gap at most 10°. All are distinct: a coincidence would make a nonempty product of π/π̄ a unit, impossible by unique factorization. The gap is realized up to sign by the difference of two partial sums, i.e. a consecutive block of the chosen factors. Its distance is positive and at most 10°, and √27·sin(10°)<1 (use sin(10°)<π/18). This is a circle pigeonhole argument on differences, not a claim that one of the five individual steps is small. The norm supplies the integral lattice, while the partial-sum difference supplies the strict improvement.

For distinctness, x,y are both nonzero. Set their signs positive; a pair collision would require y=2a±x, forcing x/a to be a root of 4t²±12t−15=0, impossible over Q. In the constructed packet a−|x|>a/12>1, since √27·π/18<11/12 and a≥2·7⁵. If 3a−|y| were 1 then x²=18a−3≡6 mod 9, impossible. Thus all four shifted indices are at least 2, so they yield nonzero tetrahedral as well as octahedral summands.

## Exact sharpness at 73

Use π=(17+u)/2, norm 73, so π/π̄=(143+17u)/146. For a=2·73ᵉ, unique factorization gives only phases from j transfers with |j|≤e, modulo units. Conjugation identifies ±j for feasibility. For j=0 the vertical orbit fails. Write (143+17u)^j=A+B u, d=146^j. For j>0, the least |x|/a over units is min(18|B|,9|A+B|,9|A−B|)/(2d). The following exact integer pairs (numerator, denominator) give the first five tests:

|j|minimum numerator|denominator|
|---:|---:|---:|
|1|306|292|
|2|87516|42632|
|3|13716936|6224272|
|4|1099100016|908743712|
|5|21952396800|132676581952|

The four failures certify sharpness, not merely a phase approximation. For mixed primes, the same test uses the bounded integer lattice of transfer counts −v_p(a)≤j_p≤v_p(a); this open angular sector is an exact criterion even when there are fewer than five factors. The result addresses one boundary shell of one Pollock chart, not arbitrary target integers.

## Sharp mixed-profile refinement

After [Riemann's parallel single-prime proof and square-lattice comparison](riemann-pollock-hexagonal-boundary-five-transfers.md), one can classify precisely which exponent profiles guarantee success independently of the split primes. Put M=∏(e_p+1), over p≡1 mod 3. Use all M phase sums in the exponent box 0≤j_p≤e_p. They are distinct by unique factorization, and every pairwise difference is available at the vertical starting point. If M≥6 the same shortest-gap proof applies, with the same index bound. In particular three different split primes suffice, as do one double and one single.

For M<6 the only profiles are the empty profile, a single prime of exponent 1–4, and two distinct primes with exponent 1 each. The empty profile has only the vertical unit orbit. The single-prime failures use 73 as above. For the two-prime failure take a=2·19·181. Use normalized rotations (13+8u)/19 and (157+52u)/181; these come from π=4+u and π=13+2u. Up to sign the possible nonzero transfers are the two singles, their sum, and their difference. The same minimum-|x| formula gives respectively 45/38, 936/362, 10251/6878, and 10440/6878, all >1. Thus M≥6 is an exact **prime-independent guarantee**, not a necessary condition for a named a (7·13 is a successful named pair).
