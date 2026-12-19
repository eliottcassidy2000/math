# Ferrers sandwich words on every named dyadic divisor rail

Combine the [canonical Zeckendorf–Ferrers stripe](https://github.com/eliottcassidy2000/math/blob/8038a74e4e85f31fdb57dfd71ae78df2f31290d7/05-knowledge/results/ferrers_zeckendorf_stripe_lanes_20261203/README.md), the [2,4,8 sandwich archive](https://github.com/eliottcassidy2000/math/blob/8038a74e4e85f31fdb57dfd71ae78df2f31290d7/05-knowledge/results/twin_sandwich_18_dyadic_and_42_common_return_20261209.md), and the [reflected carries of the divisor table](https://github.com/eliottcassidy2000/math/blob/68cdc667fcef73b684fca8fff8d2f2142ff2e051/research/nemenyi-cube-floor-staircase-marked-divisor-rails.md). The new result is an exact joint phase count and a non-reconstruction theorem: no finite such stripe word reveals the dyadic row staircase.

Let W(n) denote the archived three-color stripe, α=(3−√5)/2, and h≥2. Read the ordered colors at the flanks of each center h,2h,…,2^k h. Exactly
    2^(k+3)−3
different words occur. **Every one** occurs in every fixed arithmetic progression for h, with the same positive relative frequency as without that restriction. In particular the three-center test has 29 words, not 5³, and every word occurs on each prescribed dyadic valuation rail. At h=2 the actual centers 2,4,8 give CB | BA | AC; its relative frequency is (√5−2)/4 in every progression.

## The phase partition

Write x={hα}. The color intervals on the circle in left-to-right order are B=(0,1−2α), C=(1−2α,1−α), A=(1−α,1). The ordered flank pair at center 2^j h reads these intervals at {2^j x−α} and {2^j x+α}. For j=0 the five cuts are the residues of cα with c∈{−3,−2,−1,0,1}; in increasing order they are 0,1−2α,α,1−α,2−3α. The five intervals carry distinct pairs (the actual list is AB, BA, AC, CB, CC up to ordering). Their widths are at most 1−2α<1/4.

At depth j the cuts have form (m+cα)/2^j modulo 1 for 0≤m<2^j and c from that same list. Irrationality means equal points must have identical α coefficients and identical rational terms modulo 1. For j≥1 each of the three odd c gives 2^j new points. Each even c (−2 and 0) gives 2^(j−1) new points; the other half already occur at level j−1. Thus every new level supplies 4·2^j cuts, for a total of 5+4(2^(k+1)−2).

These cuts count words, not just intervals. Inductively a word up to the preceding depth has a single interval of width less than 1/(4·2^(j−1)). For any chosen pair at the next depth, the preimage of its base interval has translates separated by more than 3/(4·2^j). The old interval cannot meet two such translates. This proves the single-interval assertion at the next depth, and each cut changes a pair because each endpoint of the base partition really changes color. None of the positive-address flank samples is on a cut: it would force 2^j h±1 to be one of the nonpositive boundary addresses. At depth two the phase interval containing {2α} is (3/4,1−α/2), giving the displayed frequency. Exact interval enumeration through depth eight checks the counts 5, 13, 29, 61, 125, 253, 509, 1021, 2045.

If h is restricted to a+dm with d>0 integral, its phases are an irrational rotation by dα and are uniformly distributed: each nonzero Fourier frequency has a bounded geometric sum along that progression. Thus every word still occurs with frequency equal to its interval length.

## What the divisor Ferrers board sees instead

On the known dyadic modulus 2^e, the i-row of the zero test 2^e|i^a j^b begins at column valuation
    τ(i)=max(0,ceil((e−a v₂(i))/b)).
For the three rows i=h,2h,4h those valuations are s,s+1,s+2 if v₂(h)=s. For example at e=4, with i=2,4,8, the usual product retains three distinct thresholds 3,2,1. Squaring both indices changes the thresholds to 1,0,0 and merges the last two rows. The entire finite sandwich color word remains equally possible on the progression h≡2^s mod 2^(s+1), regardless of s. Thus the Fibonacci/Ferrers strip can be superposed on any dyadic valuation rail but cannot replace that rail's named divisor steps. It cannot certify a twin-prime flank either: the statement is an exact local phase distribution on candidate progressions, not a prime occurrence result.
