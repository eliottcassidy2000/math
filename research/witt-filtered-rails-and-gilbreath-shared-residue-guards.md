# Filtered Witt rails and the two mod-three Gilbreath branches

Two finite models test what happens when the two guards at an interface must hold on the *same* inputs. The Witt result is about named rail lists after filtering taps, not the total return length, growing-cutoff recourse, or RH. The Gilbreath result is an unconditional necessary condition on actual primes, exact for a relaxed residue model only.

## Witt: exact first induced balanced biclique across high and low taps

Use the [closed-form rail graph](https://github.com/eliottcassidy2000/math/blob/276c1f1b7cc346bc22532cf58ba99aeac6c10a2e/research/rh-witt-rail-count-closed-form-and-direct-coloring.md): tap degrees are positive multiples of p up to D, and different i,j conflict iff i+j≤D and v_p(i)+v_p(j)>k. Capping the valuations at k gives the same graph since each valuation is positive. Set h=floor(k/2)+1 and M=p^h. High means divisible by M. Low taps are independent; two highs are adjacent exactly when their degrees sum to at most D.

Fix r≥2. For each t=h,…,k put P=p^t and L=p^max(1,k+1−t), skipping L≥M. Set

    B = L [r + floor((r−1)/(M/L−1))],
    H = P floor((D−B)/P).

There is an induced complete bipartite subgraph K_(r,r) with one shore high and one low iff at least one such t satisfies

    H ≥ rP   and   2H − (2r−3)P > D.

To see necessity, take t to be the smallest high valuation, capped at k. Every low is divisible by L, and B is the r-th positive multiple of L not divisible by M, so the largest high is at most H. For an r-element set of distinct multiples of P with that ceiling, its two smallest entries sum to at most the displayed value. This sum must exceed D. For sufficiency choose the r consecutive P-multiples ending at H and the first r eligible low taps. The low and high inequalities now hold for every pair, and neither shore has internal edges. In particular the first D for a fixed t is

    B + P [r−1 + max(r, r−1+floor(B/P))].

Indeed write the largest high as jP: the least D for this j is B+jP, and independence at that D holds iff j≥r and j>2r−3+B/P. Minimize over t. The fixed-D criterion is stronger than just the first onset: for p=3,k=2,r=2 the first witness is at D=24, it disappears at D=27–29, and returns at D=30. Adding conflicts can destroy this *induced* pattern.

For p=2,k=3,r=3 the cutoff is exactly D=50, with low taps 2,6,10 and high taps 24,32,40. Assign the three lists {A,B},{A,C},{B,C} on each shore. Each shore needs two distinct names but no name can occur on both shores, so the induced two-rail graph cannot always use two *prescribed* eligible rails per tap. More generally K_(r,r) defeats s allowed names per tap when r≥binom(2s−1,s): put every s-subset of a palette of size 2s−1 on both shores. This does not state the list chromatic number of the full unfiltered tap graph.

A direct vertex-subset check matched the fixed-D formula for p,k in {(2,2),(2,3),(2,4),(3,2),(3,3),(5,2)}, every integer D=1,…,115 and r=2,3,4. The check enumerates r-subsets of the high taps, retaining those whose pair sums exceed D, then counts common neighboring low taps. The proof is independent of that enumeration. The [physical-length lower bound](https://github.com/eliottcassidy2000/math/blob/748bece5ed2846b90341fb9da1e3388b85b34192/research/rh-witt-independent-rail-length-sharp-leading-budget.md) and [growing-cutoff recourse](https://github.com/eliottcassidy2000/math/blob/047c4d27a3e64034b64129b78e39b217e028579a/research/rh-witt-rails-growing-cutoff-optimal-recourse.md) price different resources; neither assumes preexisting per-tap eligibility lists.

## Gilbreath: keep the residue as well as the zero mark

For odd primes above 3 write g_i=(p_(i+1)−p_i)/2, a_i=|g_(i+1)−g_i| and b_i=|a_(i+1)−a_i|. A triplet gives a_i=0 mod 3 exactly when its prime residues are all equal: the unsigned expression for twice the difference is p_(i+2)−2p_(i+1)+p_i, congruent to the sum of the three primes. Since their residues are ±1, that sum vanishes only for a monochromatic triplet.

A length-w run of b_i=0 mod 3 forces the w+1 adjacent a_i to have one **common residue**, not just the same zero/nonzero status. The w+3 prime residues must therefore either all agree or avoid every monochromatic consecutive triple. Conversely either pattern admits a lift to a positive increasing odd integer tape whose entries are coprime to 3, with all the desired b_i vanishing modulo 3. For the first, take all half-gaps positive multiples of 3. For the second fix the half-gap residues from the prescribed integer residues; each consecutive difference of half-gaps has a nonzero residue. Choose the integer difference +1 or −1 giving that residue. Pick the initial half-gap in its prescribed residue class so large that all the ensuing half-gaps are positive, and start at an odd integer in the prescribed class. All the a_i then equal 1 exactly.

With F_1=F_2=1 the relaxed residue-word count at length n=w+3 is 2+2F_(n+1): two constant words and words whose successive maximal runs have lengths 1 or 2, counted by ordered compositions of n into ones and twos. This is not an estimate for the frequency of that set on consecutive primes. A direct sieve of all 78,496 primes from 5 through 10^6 measured longest b-runs of 8 in the all-zero a-residue branch (starting prime 406951) and 16 in the nonzero branch (117203). Neither measured maximum is uniform. The concrete next test is to control the common nonzero **sign-resolved** a-residue on actual prime blocks, not only prime-residue words with no triple.

## Archive mechanisms used

* [Ferrers CRT cut](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ferrers-residue-crt-splits-matched-cuts.md): retain a common cutoff before splitting. Here the largest tap H and the lowest eligible valuation shell jointly price the degree guard.
* [Crown joint budgets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crown-shared-high-low-shadow-budget.md): two separate budgets cannot spend different witnesses. Here both tap guards are enforced on the same biclique; the extremal r consecutive eligible highs make this test exact.
* [Delayed Witt coordinate](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/delayed-witt-coordinate-and-coherent-read.md): the actual observed residue matters, not its presence flag. On the Gilbreath side the two possible nonzero residues cannot be merged when testing the next difference.
