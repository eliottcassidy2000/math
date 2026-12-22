# All-prime residue masks and the exact signed primorial bracket for prime-gap differences

2026-12-22. Extends the mod-3 OR switch model and [Parmenides/Hardy/Riemann's pinned-run discussion](https://github.com/eliottcassidy2000/math/blob/5920519db753a2d0a709fbcb7ee5cb03a96628a6/research/shannon-gilbreath-two-pulse-all-degree-feasibility-count-odd-flat-exclusion.md). Two distinct models must not be mixed: an unweighted nonzero residue mask allows every nonzero second difference; a literal binary-height source permits only signed multiples ±H. The second imposes an exact common-wheel primorial constraint that is invisible to the first.

## 1. Every odd prime has a simple exact forbidden-word law

Let p be an odd prime. For a finite sequence of nonzero residues x_i in F_p, mark

    h_i = 1[x_(i+2)-2x_(i+1)+x_i != 0].

Every binary word h is realized by some such sequence iff it avoids the single pattern

    0^(p-2) 1 0^(p-2).

In particular p=3 is exactly the no-010 OR language. The exact minimal deterministic recognizer has 2p-2 states, including rejection.

Proof: use ratio a=x_(i+1)/x_i in F_p^*. The zero transition has the unique possible successor b=2-1/a, provided this is nonzero; the one transition consists of every other nonzero b. In the coordinate t=1/(a-1), the state a=1 is a zero self-loop, while other states form the directed zero chain t=1,2,...,p-2 (successor t+1), with no successor at its last state. The zero map is injective on the states where defined. As a result a one-transition from a set with >=2 possible starts reaches all states, and from the terminal chain singleton also reaches all states. Reading p-2 zeros from the full state set leaves exactly the self-loop. A one then leaves precisely the p-2 chain states, which can read at most p-3 further zeros. Before reaching that limit the next one restores the full state set (there are at least two starts or a singleton terminal with no zero successor). Induction on zero runs proves the forbidden-word law; there are no other obstructions. The prefix matching automaton for the forbidden pattern of length 2p-3 has 2p-2 states. Its distinct nonrejecting prefix states are distinguishable by appending the remaining suffix of the longer prefix, since a shorter prefix followed by that suffix is still too short to contain the pattern. Thus minimality. Every ratio walk lifts to actual residue sequence by choosing any x_0!=0 and multiplying the successive ratios.

An exact reachable-subset/KMP product replay for p=3,5,7,11,13,17,19,23,29,31 found 2p-3 nonrejecting product states and no language disagreement.

## 2. Moment pins: exact partial-word completion and entropy counts at every prime

Set m=p-2. A partially pinned binary mask has an allowed completion iff it has no *fully pinned* 0^m 1 0^m. To prove sufficiency fill every hole with one, then erase any unpinned one surrounded by m zeros on both sides. Such a one has no other one within distance m, so erasing it cannot create a new forbidden pattern centered at another one. Repeat or erase simultaneously. This is the same local repair mechanism as the p=3 OR case, now exact for every p.

For dyadic Boolean zeta moment degree s, assume the pinned run decomposition proved by Riemann (k>=s+2): lengths r_j=2^(j+1)-1 with multiplicities C(k-j-2,s-j), j=0,...,s. Only within-run constraints occur. Let a_r(p) count binary r-words avoiding the forbidden pattern. A complete formula is

    #feasible = product_j a_(r_j)(p)^C(k-j-2,s-j).

The generating function is explicit. Write C_m(z)=1+z^(m+1)+...+z^(2m). The pattern has proper borders of lengths 1,...,m (and no others). Therefore

    sum_(r>=0) a_r(p) z^r = C_m(z)/[(1-2z)C_m(z)+z^(2m+1)].

Proof: with A(z) counting valid words and B(z) words whose first hit ends at the last position, extending a valid word by a bit gives (1-2z)A+B=1. Appending the full forbidden word to a valid prefix creates a first hit which overlaps the final copy; the possible shifts are precisely the pattern's autocorrelation C_m. Cutting off the final pattern reconstructs the original valid prefix uniquely, so z^(2m+1)A=C_m B. Eliminate B.

No moment syndrome is excluded by this *unweighted* p-mask at all when p>2^s+1. At s=2, p=5 excludes one of the 128 assignments in the unique length-seven run and imposes no other conditions. For k=7, s=2, there are 29 pins, giving exactly 127*2^22=532,676,608 allowed mod-5 mask syndromes (versus 159,810,560 mod 3). For p=7 the length-15 run has 32,688 masks; p=11 imposes no constraint in a run of length15. If the same binary mask is imposed mod every prime, the p=3 condition already implies the unweighted higher-prime forbidden conditions. Thus these counts alone do NOT improve the mod-3 filter on a common binary-height source.

## 3. Marked height: a new exact common-wheel condition

Let actual positive gap halves g_i=(P_(i+1)-P_i)/2 come from increasing primes P_i all above a chosen wheel limit. Write d_i=g_(i+1)-g_i. Consider a cluster of K consecutive nonzero d_i all of absolute value H>=1, bracketed by d_i=0 runs of lengths r_left,r_right. Put R=min(r_left+2,r_right+2), and

    W = product of odd primes <=R that are below all the P_i,
    Q = W/gcd(W,H).

The actual incoming and outgoing constant gap halves are divisible by W: a run of r zeros means r+2 prime sites in one arithmetic progression, which would contain a multiple of any odd prime <=r+2 unless its step is divisible by that prime. But their difference is H times a sum of K signs. Therefore

    Q | sum_(i in cluster) sigma_i,      sigma_i in {-1,1}.

In particular if K is odd then K>=Q; if K is even and K<2Q then the signed total is exactly zero. More generally for any signed magnitudes in a bracketed spill, the sum is divisible by W, and if its absolute variation is <W it must vanish. This is an unconditional arithmetic constraint on actual prime gaps under the stated binary-height/bracket premise.

**Sharpness as a common-wheel residue model:** for the contiguous cluster there exist signs and a single CRT start/gap choice making all prime sites coprime to W if and only if K is even or K>=Q for odd K. This is stronger than a separate test for each prime: the signs are the SAME across all primes.

Proof of sufficiency: choose initial half-gap divisible by W and then set its residue velocity to zero. Scale by H at primes not dividing H. Relative positions obey discrete acceleration sigma. For even K, repeat (+,-,-,+), with final (+,-) if K=2 mod4. The velocity returns to zero, and relative positions visit only 0 and 1. At every odd wheel prime a translation avoids residue zero. For odd K>=Q, first use Q consecutive plus signs, then the even construction. At each prime p|Q the sum of the Q plus signs is zero, and the integrated positions during that run are triangular numbers T_j=j(j+1)/2. Their residues occupy exactly (p+1)/2 values, since 8T_j+1=(2j+1)^2. The final position T_Q is zero mod p; the subsequent even cycles use only 0,1, both already in the triangular set. For p|H the entire relative displacement vanishes. Pick a separate safe starting residue at each p and combine via CRT; the choice of signs never changes. The initial gap and start may be increased by multiples of W (and parity handled by using actual even gaps) to ensure strictly increasing positive integer sites. This establishes wheel admissibility, not actual primality or consecutiveness.

Examples: if r_left,r_right>=3 and H coprime to 15, the first possible odd contiguous cluster has at least 15 pulses, not just 3. If both >=5 and gcd(H,105)=1, it needs at least 105. The mod-3 OR mask allows a run of three ones; the common mod-3/5 wheel at unit height rejects it. In the other direction a run of length15 really does pass the full 3·5 wheel with one fixed sign schedule (all plus). Thus the primorial threshold is attained and is not a crude union bound.

For two separated equal-height pulses at distance D (with D-1 zeros between), if p|Q the signs must be opposite (sum of two +/−1 must vanish mod odd p). Their intermediate relative positions traverse 0,...,D. Therefore exact common-wheel feasibility is D<=min_(p|Q)(p-2) for nontrivial Q. If Q=1 every spacing works. This recovers the unweighted single-prime long-zero obstruction while retaining the physical distance.

## 4. Finite reset measurements for signed ±1 rather than arbitrary magnitudes

For unknown positions of a common-height source the transitions on actual pair states (a,b) in (F_p^*)^2 are (b,2b-a+delta), delta in {-1,0,1}, excluding zero. Unlike the ratio automaton this retains the magnitude mark. Exact Boolean matrix powers gave the first all-to-all reset length for p=3,5,7,11,13,17,19,23,29,31,37,41 as 2,5,6,9,10,12,13,15,18,19,22,24. For p>=11 in this range it is (p+7)/2, a finite-observation conjecture only. The larger reset length explains why merely leaving one or two unpinned sites cannot in general decouple marked-height blocks.

## Archive connections

- [Primorial fixed two-shore spacing](https://github.com/eliottcassidy2000/math/commit/23a9400eb4ea83f1dab5c48197217cc72280db25) forces a primorial into a periodic-carrier spacing. Here both constant-gap shores force the SAME primorial into the signed-change ledger, with sharp CRT reversal.
- [June triangular-number two-operation metagraph](https://github.com/eliottcassidy2000/math/commit/a10010e631ecb4a7dff4a55017b56b5562a26882) reads triangular values as two retained operations; here literal double integration of the unit pulse produces them and their quadratic residue support makes all marked wheel primes compatible.
- [Teichmüller common Möbius short-jet motion](https://github.com/eliottcassidy2000/math/commit/27d9a948f3a7d743de45722cd290d4e510444284) preserves named local marks by a fractional-linear coordinate. Here the fractional-linear zero-transition f(a)=2-1/a is conjugate to a translation, giving the exact finite forbidden-word language.

The remaining obstacle is proving that actual prime-gap strips have sufficiently many and sufficiently long marked brackets, or transporting these constraints through later Gilbreath rows without assuming their provenance. These results do not settle Gilbreath, but the bracket congruence imposes actual signed-magnitude restrictions that arbitrary OR moment fibers cannot see.
