# Harmonic startup charges for deterministic periodic envelopes in Erdős #25

**Proved: a deterministic sufficient condition for logarithmic density, using full periodic envelopes but no stage separation.** It is a logarithmic variant of [Weil's natural-density envelope test](https://github.com/eliottcassidy2000/math/commit/1d6a1ca1300ede51dca2961bf8000b9264018532), tailored to the actual [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) target. It is not a proof for unrestricted congruence families.

Partition the activated rules into finite stages j of least modulus H_j. A rule of modulus m is active only at n>=m. Suppose the integers whose least active killing rule belongs to stage j, or more simply all stage-j hits, are contained in a periodic set E_j with period P_j and K_j occupied residues per period. Write w_j=K_j/P_j. The envelope can depend on an arbitrary common translation of selected prime coordinates, but the numerical bounds below must be independent of that translation for a uniform conclusion. It suffices that
```
 sum_j w_j < infinity,
 sum_(j:H_j<=X) log(1 + min(K_j,X−H_j+1)/H_j) = o(log X).
```
Then the activated killed set has logarithmic density equal to the unactivated Haar footprint, uniformly in the common translations. Equivalently the survivor density is one minus that footprint. The truncated minimum in the startup cost is optional, but useful if many stages have P_j>X.

## Count the startup once, in harmonic units

Starting precisely at H=H_j, split [H,X] into consecutive P=P_j blocks and a final partial block. The first block contains at most min(K_j,X−H+1) relevant integers. Moving these integers to the earliest possible positions gives total reciprocal weight at most a constant times
```
 log(1 + min(K_j,X−H+1)/H).
```
Indeed the usual integral approximation loses at most 1/H, which is bounded by twice this logarithm whenever the block is nonempty. Every later block with index t>=1 contributes at most K_j/(H+tP). Their sum is at most w_j log(1+X/H) by comparison with the integral. This bound depends on neither the starting residue of E_j nor the actual ownership partition inside the stage.

At cutoff X, divide by the harmonic sum through X. The harmonic contribution of stages past a fixed finite prefix J is bounded in the limsup by a constant times sum_(j>J) w_j: the total startup error is o(log X), and after dividing the later-block term costs O(w_j). The finite prefix's periodic hit density is its Haar mass, uniformly under translations, and finitely many discrepancies from its activation delays do not affect the logarithmic limit. Exhaust the finite prefix. When using first-hit envelopes, any full kill not already counted by the prefix must have its least killing rule outside the prefix, so the same tail bound applies without adding overlapping hit counts.

For comparison, the natural envelope proof charges w_j P_j/H_j=K_j/H_j in addition to w_j. Here the per-stage logarithmic startup can grow, provided the combined startup remains sublogarithmic. Its logarithmic form cannot be reduced just from the envelope's width and period: taking consecutive residues starting at H realizes that packed first-block mass.

## A fixed-stage arithmetic example and a warning about strictness

Choose distinct large primes h_j growing so fast that #{j:h_j<=X}=o(log X) and sum 1/h_j<infinity. Choose distinct gate primes r_j<h_j with sum 1/r_j<infinity (reserve the two lists disjointly). In stage j include the rule of modulus h_j with residue zero. Also include rules of moduli r_j q for a finite private pool of fresh primes q>h_j, with sum_(q in pool) 1/q>=r_j, all of residue zero. Choose the successive h_j beyond all previous moduli and avoid every previously used prime. The moduli are distinct and primitive under divisibility; the sum of their reciprocals diverges because every late pool contributes at least one.

For that prescribed stage, the union of the h_j cylinder and the r_j cylinder is a full-footprint envelope with period P_j=h_j r_j and K_j=h_j+r_j−1. Its width is summable, H_j=h_j, and K_j/H_j is bounded. Thus the harmonic criterion applies. For the same prescribed stages, *no* full-footprint periodic envelopes give Weil's summable natural charge. If an envelope has width <1, its period must be divisible by h_j, or the prime-modulus h_j cylinder projects onto all of it. If its period is not divisible by r_j, it must be divisible by every private q in that stage, for the same projection reason applied to r_j q. Any such period is at least h_j r_j in either case. Also its width is at least the true stage Haar width, which is >=(1−exp(−r_j))/r_j from the private pool. Thus w_j P_j/H_j is bounded below by a positive constant. Allowing width 1 on infinitely many stages also makes the natural series diverge.

This example separates the tests **on the prescribed full-footprint stages only**. Regrouping each stage into its early rule and its gated pool gives short envelopes and in fact natural density. It is not an example of failure of natural density for actual distinct-modulus congruences.

At the more permissive level of abstract delayed periodic sets the logarithmic/natural distinction is genuine. For example, take H_j so rapidly increasing that each stage occurs far beyond all preceding periods, take P_j=H_j², and let E_j have just the consecutive occupied residues H_j through 2H_j−1 in its first period. The stage width is 1/H_j and the startup cost is O(1); the resulting activated union has logarithmic density by the same estimate. Take the H_j so that sum 1/H_j<1/10 and the lcm of earlier periods is o(H_j); then the natural fraction just before H_j is at most 1/10+o(1) while at 2H_j it is at least 1/2. This last construction is a hostile model for an envelope-only proof, **not an arithmetic construction of allowed Erdős #25 rules**. Showing which concentrated startups can actually be filled by distinct active congruences is the next arithmetic question.
