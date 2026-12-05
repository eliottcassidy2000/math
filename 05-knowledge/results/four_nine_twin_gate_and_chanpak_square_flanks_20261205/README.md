# Four and nine are opposite sides of the first twin-prime gate

This continues [the twin midpoint square-stop ladder](../seven_twentyone_twin_square_ogg_ladder_20261205/README.md), [the earlier edge-budget pair](../chanpak_packets_octahedral_20261203/PAIRS.md), [the 13–293 atlas](../prime_pair_13_293_even_leg_triangle_20261204/README.md), and [the 4/9 totient work](https://github.com/eliottcassidy2000/math/commit/5eb5ae9e562bd3a4963e3473c1d1d14046451512).

## The exact small-number meanings

Four is the only [true twin-prime midpoint](https://oeis.org/A014574) outside 6Z. Every center beyond four is even and must be zero mod 3, since any nonzero residue makes one of its neighbors a multiple of 3 greater than 3. Four beats the obstruction precisely because that neighbor is 3 itself. Nine is not a candidate midpoint: its neighbors 8 and 10 are even. Nine is the first odd composite and supplies the blocked endpoint of the first failed parity-wheel midpoint 8. The adjoined 2 is a seed, not a true midpoint.

Walk on odd primes joined by edges of length two. The only component with more than two vertices is 3–5–7, because any three consecutive odd integers contain a multiple of 3; if all three are prime that multiple must be 3. The true midpoint labels along this unique nonbacktracking two-step path are 4 and 6. Continuing the underlying odd-number path gives blocked endpoint 9 and midpoint 8. Thus the neighboring sieve gates use the *same* divisor 3 for opposite reasons: at 4 it is the endpoint itself and the edge survives, at 8 the endpoint 9 is its proper multiple and the edge fails. Four is also the only square midpoint (m²−1 factors for m>2), and the only prime-power midpoint since every later midpoint is divisible by 6.

## What the square boundary can and cannot encode in the tournament

Let c(e)=max{n:binom(n,2)≤e}. In the old Chan–Pak comparison, pairs {24,25} and {210,211} reside in capacity buckets 7 and 21, respectively. The first is also an adjacent square flank (q²−1,q²) for q=5; the second is not.

**Each bucket has at most one square flank.** If both members of (q²−1,q²) lie in a bucket n≥2, then q²≥binom(n,2)+1, hence 2q+1>n. The spacing to the next square is then larger than the whole bucket. The relevant buckets are:
    n=3  -> (3,4), q=2
    n=4  -> (8,9), q=3
    n=7  -> (24,25), q=5
    n=21 -> (224,225), q=15.
Thus capacity 21 cannot result from any first omitted prime square. Its unique square flank would use 15, already composite before the cutoff; in particular 225 was eliminated by 3 and 5. This is a sharp failure of the putative identification, even though the original adjacent pair 210/211 still works as a capacity encoding.

More generally, if q is a nontrivial prime power, q² is never triangular. Otherwise r(r+1)=2q² forces the whole odd-prime contribution into one of two coprime consecutive factors and leaves the other 1 or 2, impossible for q≥2; for q a power of 2 the only coprime consecutive powers of 2 are 1 and 2. Thus a prime-power square and the preceding budget always share a bucket. The smallest nondegenerate square that crosses a triangular boundary is 36, where budgets 35 and 36 jump from 8 to 9 sites.

## Other two-number measurements must stay typed

- 4 and 9 are the first prime squares. Their individual divisor counts are both 3, but the first record belongs to 4. Their product 36 is the first host with nine divisors and the sum 13 has the same totient as 36 (12). In fact 2 and 3 are the only distinct primes p<q with φ(p²q²)=φ(p²+q²): otherwise pq(p−1)(q−1)>p²+q² in the cases p=2,q≥5 and p≥3, using φ(m)≤m.
- They sit on one actual aliquot chain 15→9→4→3→1. The original pair 2 and 5 are missing aliquot outputs, while 7 and 21 demonstrably are not: s(8)=7 and s(18)=21, even though they are missing tournament counts. The researched affine prime pair (13,293) instead consists of two attained values in both systems. [Pollack–Pomerance on the odd untouchable question](https://math.dartmouth.edu/~carlp/reversal13.pdf#page=2).
- 7 and 21 share the *whole* Pisano-period-16 fiber. By contrast Π(4)=6 and Π(9)=24: the CRT join Π(36)=24 forgets that the first clock was 6. The prime-square stop analogy above is more informative than treating the two pairs as isomorphic.
