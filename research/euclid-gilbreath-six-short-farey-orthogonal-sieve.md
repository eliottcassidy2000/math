# Six equal short gaps: a 0.355152 upper coefficient via the rotation-gap profile

For every sufficiently large dyadic t, consider a hot two-valued gap word of length t+1 with exactly six equal short gaps A and all others equal to B>A, both even. There exist all-prime wheel-admissible words with
```
 limsup (log B_min(t))/t ≤ 1/135 + (2/5) log(9/5) + (5/18) log(3/2)
                         = 0.3551512700… .
```
This improves the coefficient [log(3/2) for three equal shorts](https://github.com/eliottcassidy2000/math/blob/81dc08534a2c9cd6674c37eeaf27894c13b756c1/research/lagrange-gilbreath-three-short-orthogonal-sieve-log-three-halves.md) **by changing the number of short marks**. It says neither that the new coefficient is optimal nor that such a block occurs among consecutive primes. In fact the elementary six-short lower coefficient is only 1/6.

## Six arcs and a deliberately shortened last row

Put H=ceil((t−5)/6), D=6H−(t−5), and use six copies of A followed by runs of B of lengths H,H,H,H,H,H−D. Then 0≤D≤5 and H>D for large t; the roof test is hot by the endpoint-only Pascal mask. For an odd prime p not dividing B normalize by B, write c=A/B in F_p and d=c+H. The six arcs begin at c+jd (j=0,…,5), and have respectively H+1 points except the last, with H−D+1 points. There is also the origin. The starts are an actual rotation orbit; the short last row does not change them.

Let G(u) be the greatest circular gap of the six points 0,u,…,5u in R/Z. The exact chamber calculation on 0≤u≤1/2 is:
```
 range             G(u)
 [0,1/6]           1−5u
 [1/6,1/3]         u
 [1/3,2/5]         1−2u
 [2/5,1/2]         3u−1
```
Extend by symmetry about 1/2. To reproduce: sort the six affine residues in each chamber cut by fractions with denominator ≤5 (and include 0 and 1/2). Include the closing gap to 1. Take the maximum of the resulting affine forms, splitting each chamber at their crossing points; merge adjacent identical pieces. This is the [marked Farey/polygon mechanism](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), but the observable here is the greatest *physical* empty gap, not the spacing of the chamber cut points.

For x=p/H in [10/3,6+O(1/H)], the proportion of forbidden phases is q(x)+O(1/H), uniformly, where q(x)=meas{u∈[0,1]:G(u)≤1/x}. Indeed if every start gap is ≤H−D+1 discrete steps, all arcs cover; if any is >H+2 they cannot cover even with the singleton origin. In the latter assertion an arc of length ≤H+1 starting before the immediately preceding start cannot help: it has less reach beyond that start than an arc of the maximal common length there. All possible discrepancies lie in an O(1/H) band in G; the four listed affine slopes are nonzero, and grid rounding costs O(1/H). The same comparison covers the upper boundary x=6+O(1/H), and primes above t+2 are automatically safe.

## Transfer the orthogonal lower sieve

Set α=10/3 and choose B the primorial through bH. For primes ≤bH, impose **A≡0 mod 210**: the offsets lie in {0,A,…,6A}, the primes 2,3,5,7 all see just one class, and primes greater than 7 cannot be filled by seven offsets. At every unforced prime through αH impose A≡−HB, which aligns the starts and contains the origin in the same arc of H+1 residues. Take b>1 and b<α. The surviving progression in (0,B) has size exp((2b−α+o(1))H) by the prime number theorem.

The tail bad-flag mean is (I+o(1))H/log H with I=∫_α^6 q(x)dx; these probabilities are bounded away from one. Lagrange's named quadratic lower sieve uses degree at most (2I+ε)H/log H and coefficient norm exp(o(H)): project the clean indicator to degree d above the mean, normalize at the clean point, and multiply its square by 1−S, where S counts bad flags. Its independent expectation is exp(−o(H)) and dominates the CRT rounding error whenever 2b−α>2I. All inputs to that transfer remain valid for the six arcs, including the last shortened run.

By Fubini, I=2∫_0^{1/2}(1/G(u)−10/3)_+ du. The contributing intervals are [7/50,1/6], [1/6,3/10], [7/20,2/5], [2/5,13/30]. Direct integration gives
```
 I = (12/5) log(9/5) + (5/3) log(3/2) − 73/45.
```
Let b decrease to α/2+I and divide by t/H→6. This is the claimed coefficient.
