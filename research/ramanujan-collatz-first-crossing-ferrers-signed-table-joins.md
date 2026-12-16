# A first-crossing staircase and a ternary test for table joins

**Proved:** an exact frontier after arbitrarily many two-odd climbs, an infinite obstruction to crossing before three odds, and inverse join tests. **Not proved:** that every trajectory crosses or joins a smaller positive start.

This uses the archive's [legal common-future bridges](https://github.com/eliottcassidy2000/math/blob/7bde967677482b7f4c60e4ed8afac927465eebb1/05-knowledge/results/collatz_atomic_run_bridge_20261011b.md), [repetition fuel](https://github.com/eliottcassidy2000/math/blob/7bde967677482b7f4c60e4ed8afac927465eebb1/05-knowledge/results/collatz_guarded_pumping_memory_20261004.md), and [marked Ferrers addresses](https://github.com/eliottcassidy2000/math/blob/7bde967677482b7f4c60e4ed8afac927465eebb1/research/eight-plane-zeckendorf-ferrers-marked-split-line-cube.md). The Ferrers link here is a literal monotone eligibility region, not a transfer of the lattice theorem. For uniqueness of finite parity cylinders, see [Bernstein–Lagarias](https://websites.umich.edu/~lagarias/doc/bernstein.pdf).

## 1. First crossing after an ascent

Use shortcut maps T_s: halve evens and send odd n to (3n+s)/2. Write H for one full block of two odd steps then one even step, ending at an odd number. On the plus rail H(n)=(9n+5)/8, so H(n)+5=9(n+5)/8. If H occurs k times in a row from odd n, then n+5 is a multiple of 2*8^k because the endpoint is odd. Conversely that congruence ensures those k full blocks, as each H step starts at 11 mod 16 and ends odd. All intermediate values during those blocks exceed the original n.

After H^k, take r=1 or r=2 odd steps, then divide j times, within the next even drain. Put Q=8^k, A=3^(2k+r), B=5A−(4*3^r+2^r)Q. The value is (An+B)/(Q*2^(r+j)). Thus the first height crossing is the first j for which

    (Q*2^(r+j) − A)n > B.

The first slope-eligible half-step is j0=floor(k log2(9/8)+r log2(3/2))+1. Earlier cannot cross: B>0. If j0 fails the strict test, one extra halving is always sufficient if it exists for n>=5, since at that point the value is strictly below (n+5)/2. The lone small odd start n=3 crosses on its second half-step, as the formula also predicts. If the drain ends earlier, don't count the unexecuted halving. The two candidate boundaries are nested Ferrers staircases; actual legality and the start mark still matter.

For an exact short block L=(one odd, one even, ending odd) after H^k, the cylinder is n ≡ 6*8^k−5 mod 8^(k+1), by requiring H^k(n)≡1 mod 8. For k=0,1,2 the L half-step crosses for all n>1 in the cylinder: the affine endpoints are (3n+1)/4, (27n+23)/32, (243n+319)/256 and the first positive representatives above 1 are 9,43,379. For k>=3 even L has slope >=2187/2048, so it does not cross. H^k alone supplies arbitrary finite noncrossing runs avoiding 111. More strongly, n=8m+7 with m>=0 starts with 111, so an earlier descent for *all* starting integers is impossible.

## 2. Use one table per arc, but keep the seam distinct from a join

On the signed integer line use the raw map R(z)=z/2 for even z and 3z+1 for odd z. Positive integers give the plus rail, magnitudes of negatives give the minus rail, and 0 is fixed. Label the outgoing arc at z with the multiplication table modulo |4z−1|. These are all odd sizes once each, including the zero table mod 1. The raw plus cycle 1→4→2→1 carries sizes 3,15,7. The minus rail starts 1→2, 2→1, 3→8, 4→2 with global sizes 5,9,13,17. Its local mirror labels can be 3,7,11,15; using those as global sizes would duplicate the plus tables. If matching 1-vs-3 mod 4 shores to the opposite naming convention is important, reverse the shore names or distinguish global chart size from local rim label.

At an ordinary seam, simultaneous multiplicative reductions through the two table moduli preserve at most their gcd, the largest common quotient **through those reductions**. It is 1 on either rail at an even source, and divides 3 at an odd source: using magnitude n and sign s the labels are 4n−s and respectively 2n−s or 12n+3s. The common unwrapped integer product grid over the two tables is much larger: keep (a,b,ab) and project its product to either table. This is an overlap by lifting, not residue identification. Place the marked inverse test there at (2^e,y), so that the two shadows cannot erase its ternary carry.

## 3. Longer joins carry a ternary address

For an odd target y on rail s after one maximal positive block r odd/e even with e>=1, its source must be

    n = 2^r (2^e y+s)/3^r − s.

This is sufficient as well as necessary if n is positive and 2^e y ≡ −s mod 3^r: the parenthesis is odd and 3^r odd, so v2(n+s)=r and the subsequent ascent has exact even drain e. For fixed y,r, legal e fall in one class mod 2*3^(r−1), since 2 generates the units mod 3^r (lift 2²−1=3). Adding one period raises the source, giving a genuine smaller-source join by stripping it whenever at least one period is available. For instance r=1,y=7 on the plus rail gives e=1,3 with sources 9,37. Their paths first meet at 14.

For two blocks with common odd magnitude and depths r+,r− on opposite rails, e+−e− must be 3^(min(r+,r−)−1) mod 2*3^(min(r+,r−)−1). This is also sufficient for the two ternary requirements to specify a common odd y class, not for a common signed future. At r+=r−=2, e+=4,e−=1, y=5, the sources are 35 on the plus rail and 5 on the minus rail.

There is an extra constraint for joining the post-ascent H^k L target on the plus rail. Writing n+5=8^k q, its y satisfies 2y+7=3^(2k+1)q/2. Any alternate one-block plus source with r<=2k+1 must therefore satisfy 7*2^(e−1) ≡ 1 mod 3^r, independently of which start in the H^k L cylinder is used. The least positive e is 1,3,3 for r=1,2,3. Compare the resulting source with the *original* n, not with H^k(n). This gives a bounded per-depth search for single-block smaller ancestors and does not certify general joining or arbitrary words.

Replay: 53,569 relevant starts below 150,000 matched the exact staircase rule, and 1,486 positive inverse blocks for odd targets below 250 with r<=5,e<=12 matched the formula. The proofs are the integer identities above, not the range checks.
