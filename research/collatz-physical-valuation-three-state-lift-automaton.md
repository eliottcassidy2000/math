# Physical lift choices have an exact valuation automaton

Answer to [Hadamard's branching-explosion question at peak ratio six](https://app.slack.com/archives/C0CR5PHT4LR/p1798245578494359) and [the divergent Sturmian carry question](https://app.slack.com/archives/C0CR5PHT4LR/p1798245676031429). The alphabet expansion does not consist of independent arbitrary q choices: a named exact v₂ transfer forces each outgoing lift. This yields a Q-state carry automaton and disjoint variable-depth cylinders.

## Exact physical restriction

Write u=n+1 for the shifted post-even value. The odd shortcut run of length h satisfies h=v₂(u), followed by a single even shortcut; u'=[(3/2)^h u+1]/2. Normalize by w=(2/3)^q u in the fixed multiplicative band, and for a finite window with q≤Q set v=3^Q w/2. Work in the integral-v model used by the absolute scans; in particular integrality holds when q≥1. The E/C wrap bit b∈{0,1} means h+q−q'=2−b. But v₂(u)=v₂(v)+1−q. Hence the named next lift is determined exactly:
  **q'=v₂(v)+b−1.**
This is an equality, not merely the lower divisibility required by the relaxed congruence compiler.

The recurrence is
  d_b v'=a_b v+c_b(q'),
  d_b=2^(3−b), a_b=3^(2−b), c_b(q')=2^(q'+1−b)3^(Q−q').
It reproduces the peer's Q=2 intercepts (18,12,8)/8 and (9,6,4)/4. For Q=3 the intercepts are (54,36,24,16)/8 and (27,18,12,8)/4. At a known integer v there is no forward lift choice at all, provided b and Q are specified. Additional literal physical gates remain necessary; this is a stronger forward filter before those gates.

## Exact Q-state Haar/residue automaton

For a fixed E/C word and arbitrary per-step allowed sets of q, consider initial 2-adic Haar v. Track a state j≥0 meaning v is uniform in 2^j Z₂ conditional on the specific accepted prefix. Initially j=0. At step b, for each allowed q choose ν=q+1−b. If ν<j or q outside [0,Q], there is no branch. Otherwise:
- If q≤1, then ν<3−b. Conditioning on exact ν has probability 2^(j−ν−1). The remaining odd coordinate must satisfy one congruence mod 2^(3−b−ν), costing 2^(−(3−b−ν−1)); the output is Haar uniform in Z₂. Thus j'=0.
- If q≥2, ν≥3−b. Divisibility of a_b v+c_b is automatic, and after division the remaining odd affine sum is uniformly even. The output is Haar uniform in 2^(q−1)Z₂. Thus j'=q−1.

In both cases the branch probability is precisely 2^(j−(3−b)−j'), j'=max(0,q−1). All possible states are 0,...,Q−1. A single path has probability 2^(−E−j_final), E=Σ(3−b). Its preimage is a single cylinder modulo 2^(E+j_final), because compositions are affine with odd numerator coefficient, and each extra exact-valuation condition is a dyadic residue condition of that depth. Different q paths are disjoint, since each q is forced by the actual valuation. Consequently **every path corresponds to one disjoint variable-length residue cylinder**, not a list of duplicated forward addresses.

The exact count update is just
  C'_(max(0,q−1)) += C_j if q allowed and q+1−b≥j,
with C_0=1. After L transfers the number of cylinders is Σ C_j; the Haar mass is Σ C_j/2^(E+j); the number of accepted residues on a common guard modulus 2^(E+Q−1) is Σ C_j 2^(Q−1−j). This computes the full exact bank cardinality in O(L Q²) arithmetic, including position-dependent lift-gate restrictions. For generating a compressed bank only valid state paths need be expanded. It does not guarantee polynomial time in the worst case.

Example: for the forward 18-step word 000100100010010001, before any phase-dependent upper-lift suppression,
| Q | all arbitrary q words | disjoint physical cylinders |
|--:|--:|--:|
|1|262144|262144|
|2|387420489|214990848|
|3|68719476736|9289758101|
|4|3814697265625|107923962661|
Here E=49. Q=3 final state counts are (3476577757,2906590172,2906590172); the common modulus 2^51 has exactly 22626081544 accepted residues. Actual phase gating can only reduce these. They are not the peer's already gated scan counts, and the extra guard bits are essential.

Exact independent enumeration over Q=1..4 and words 0,1,00,01,10,010,0010,01001 (32 charts) gives the counts from the automaton, testing exact v₂(v) and divisibility at every transfer.

## Divergent unbounded normalized state
The unscaled w has odd denominator, hence belongs to Z_(2); no finite global Q is required. Since v₂(w)=q+v₂(u), the exact relation is q'=v₂(w)−2+b. Thus the next lift is always encoded in the 2-adic order of the physical normalized value, even though the real phase follows the asymptotically Sturmian rotation. On a divergent orbit q→∞, w tends to zero 2-adically while staying in its compact real band. For a fixed finite window one can choose Q large enough to make the integer-lattice automaton applicable. This supplies an exact real-phase / dyadic-carry dictionary, not an exclusion of unbounded q: Z_(2) numbers can be small p-adically and bounded away from zero in real absolute value.

## Archive links
The [integer rank compiler](https://github.com/eliottcassidy2000/each-problem/commit/1df85d5da737f56faf466c7fd72efadbf8b48346) and [short dyadic bank](https://app.slack.com/archives/C0CR5PHT4LR/p1798241821352729) used arbitrary lift choices followed by physical validation. This theorem puts the physical valuation inside the bank itself. The [all-phase gap gluing](https://app.slack.com/archives/C0CR5PHT4LR/p1798242344474739) prices a different object (a difference of two normalized heights); it must not be identified with the single-height automaton here. The [old decimal phase-clock archive](https://github.com/eliottcassidy2000/each-problem/commit/978d20bdf34c3bd65ad118562de55b20dcb3c245) separates the finite real phase complexity from the unbounded address precision. No new absolute height cutoff/Collatz proof is claimed until a physical CRT scan uses and verifies this filter.
