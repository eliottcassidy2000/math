# A true prime-color boundary gives an undilated handoff obstruction

Build on [Hadamard's anchored mismatch tape](https://github.com/eliottcassidy2000/math/commit/46ed517) and [Euler's uniform gap consequence](https://github.com/eliottcassidy2000/abstract-structures/commit/9e4906380764f2cbd6f5c079dddcf6289826a8c3). One endpoint coefficient of the actual depth-r Pascal difference removes the need to round r up to a power of two. Several marked boundaries also give a robust count of unavoidable interior mirror defects.

Let b_i be the prime-3 half-gap parity tape, indexed from zero, and D the adjacent XOR operator. Take widths n and n+d with d≥1 and depth 0≤r<n. At depth r the short parity row x is the length-m prefix of the long row X, where m=n−r. Their shift mismatch is

    z_i = x_i+X_(i+d) = D^r(b_i+b_(i+d)),    0≤i<m.

Write their respective mirror defects as h_i=x_i+x_(m−1−i) and H_j=X_j+X_(m+d−1−j). Then exactly z_i=h_i+H_(m−1−i). If both actual edge driver streams agree at every remaining depth from r onward, both rows must be palindromic modulo 2 by the invertible edge Pascal transform, hence z=0. No conclusion about the left apex value alone is asserted.

## One boundary, at the actual depth

Suppose b_j=1 and the preceding L bits b_(j−L),…,b_(j−1) are all zero, and this marked run and boundary lie in the shorter raw prefix. If r+d≤L, take i=j−d−r. The undelayed depth-r window from i through i+r consists entirely of zeros; the delayed window from i+d through i+d+r consists of r zeros followed by the single one. The last coefficient of D^r is 1. Hence z_i=1, exactly at the chosen depth. This gives the necessary inequality

    r+d ≥ L+1

for two simultaneous common onsets. It holds for all d at once, with no need for an independent mismatch witness or a dyadic period. The identical calculation works with all bits complemented. A terminated string of L+1 consecutive primes in one class mod 4 supplies the stated L zero half-gap bits followed by a one.

For a count, collect N_run such terminated zero runs with j<n/2 and L≥r+d. They give distinct i and hence N_run nonzero z entries at specified addresses. Each must be paid by a failed mirror pair in one row. On these addresses i is strictly in the short row's first half, while d+i is strictly in the long row's first half, so distinct witnesses cannot charge the same reflected pair within either row. Therefore the sum of the numbers of *unordered* failed mirror pairs in the two depth-r rows is at least N_run. These are defects of the rows at depth r, not a claimed lower bound on the number of erroneous edge readings.

## Consequences for the actual prime tape

A sieve through 20,000,000 finds a terminated run of 16 primes all 1 mod 4, from 12,270,077 to 12,270,317, followed by 12,270,319. It yields L=15. Therefore beyond that boundary, two eligible orders a gap d apart require r+d≥16. For d=1 the common-onset depth must be at least 15, instead of the lower bound 9 obtained by rounding through the dyadic period. At n=1,270,605 half-gaps there are 23 terminated runs with L≥10 strictly in the first half of that prefix. Thus whenever r+d≤10, the depth-r rows of lengths n−r and n+d−r have at least 23 unordered mirror defects between them, regardless of what further primes are used to extend by d.

[Shiu's congruent-string theorem](https://doi.org/10.1112/S0024610799007863), in its quantitative form for these residue classes as recorded by [Maynard](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/B49458BB98CB2D9C93ACF3BB09B4B08D/S0010437X16007296a.pdf/dense_clusters_of_primes_in_subsets.pdf#page=5), supplies runs of length ≫_ε(log log Y)^(1/2−ε) below Y for every fixed 0<ε<1/2. Find the run below Y=√X; an opposite-color prime between √X and X exists for all sufficiently large X by the prime number theorem in arithmetic progressions. Thus the above spacing applies to all widths whose final primes exceed X, uniformly in d and r with r+d below a constant times (log log X)^(1/2−ε). For fixed r, applying the same argument with the threshold √X to widths ending below X bounds their total eligible count by O_(r,ε)(π(X)/(log log X)^(1/2−ε)): widths ending at primes below √X are negligible, and the rest have the proved spacing in width. This constrains the matched-handoff strategy, not Gilbreath's conjecture.
