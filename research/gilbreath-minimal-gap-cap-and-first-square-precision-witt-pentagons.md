# Exact minimum gap cap for a marked mod-three run

This extends the [two-branch residue filter](https://github.com/eliottcassidy2000/math/blob/88bbd44816142783dec84ee5ac8497b85e9a77bf/research/witt-filtered-rails-and-gilbreath-shared-residue-guards.md). A separate short certificate gives the minimum onset of the two-place Witt obstruction with precision two at both places. Neither finishes Gilbreath or RH.

## The two nonzero branches have an exact height price

Take a word x_0,…,x_n in {1,2} representing residues of increasing odd integers mod 3. Let r_i be (x_(i+1)−x_i)/2 modulo 3 and let beta_i in {1,2,3} be the least positive integer in class r_i. Seek positive half-gaps g_i with these residues and a fixed c∈{1,2} such that every |g_(i+1)−g_i|≡c mod 3. That makes the second differences zero mod 3.

If any three consecutive x's are equal there is no such lift: the corresponding neighboring r's coincide. Otherwise neighboring r's differ. Orient the edge i→i+1 if r_(i+1)−r_i≡c, and i+1→i otherwise. Then the exact minimum possible largest half-gap is
    max{ beta_s+c × length(P) : P is a directed path starting at s },
including the paths of length zero.

Necessity: each edge imposes g_head≥g_tail+c. Sufficiency: assign each g_i the largest value of beta_s+c × length(P) over paths ending at i. Each candidate has residue r_i, since the increment is c on every directed edge. This assignment is positive and has the required difference on every edge; the integer sequence can now be built by adding twice each gap to any odd initial integer in class x_0. In fact this gives the coordinatewise least lift. The formula is a linear scan of monotone edge runs. It separates the actual residue c from the coarser nonzero mark, and the maximum over named directed runs from the count of marks.

For actual primes, the un-oriented difference r_(i+1)−r_i is a fixed nonzero multiple of x_i+x_(i+1)+x_(i+2) mod 3. Thus within a fixed nonzero branch, a repeated majority type on L consecutive triples forces a strictly monotone half-gap path of L increments of size at least c. If the largest half-gap in that footprint is B, then L≤floor((B−1)/c), and the formula improves 1 to the true least positive start residue. Under a Cramér-scale gap cap this bounds constant-majority subruns on the same scale, but **not** runs which change majority arbitrarily often.

The limitation appears at tiny caps in the relaxed tape, even for arbitrarily long runs:
- c=1: alternate half-gaps 1,2 and start at residue 2. Cap 2 is necessary and sufficient.
- c=2: alternate 2,4 and start at residue 1. Cap 4 is sufficient. At cap 3 the only possible neighboring pair is {1,3}, forcing the tape of gaps to alternate 1,3. After two such periods residue 0 necessarily occurs among the prime candidates: adding 2 on the transitions of half-gap 1 visits all three residues, and the transitions of half-gap 3 do not change residue. So cap 3 cannot support arbitrarily long runs.
- c=0: use constant half-gap 3 and any nonzero initial residue. In any run involving at least one first difference, a zero residue requires monochromatic prime triples, so half-gaps are multiples of 3 and cap 3 is necessary.

Checked the cap formula against direct finite-state propagation for all 17,856 tests: every word of lengths 3 through 11 without monochromatic triples, both c, caps 1 to 12. On actual primes 5 through 10^6 the longest first-difference runs of residues 0,1,2 had lengths 9,17,9, starting at 406951,117203,923371 respectively. These are finite prefix maxima, not asymptotics. The relaxed tiny-cap examples do not assert existence of arbitrarily long blocks of consecutive primes.

## One larger difference repairs the wheel-15 unit obstruction

[The wheel-15 unit-difference exclusion](https://github.com/eliottcassidy2000/math/blob/9a5902e29f44bf44a6848cf8a63994138be37d3f/research/gilbreath-unit-half-gap-differences-wheel-15-first-exclusions.md) gives the rejected mod-three word 121212122112 when every absolute gap difference equals 1. For this word the exact general common-residue minimum cap is **5** for c=1 and **8** for c=2. Both optima can use just one nonminimal difference. For c=1 start at 31 with half-gaps (5,4,5,4,5,1,2,3,4,3,2); the exceptional difference is 4. For c=2 start at 19 with (5,7,5,7,5,7,5,3,1,6,8); the exceptional difference is 5. Neither is a prime tape.

The small cap exclusions are an exact finite-state check: begin with (u,0) for residues u in {1,4,7,13}. The state is (current point residue mod 15, previous half-gap), with sentinel 0 for the first step. At the next letter x and cap B, try each g=1,…,B. Retain (u+2g mod 15,g) precisely when the new residue equals x mod 3, is nonzero mod 5, and the previous gap is 0 or |g−g_prev|≡c mod 3. At B=4 for c=1 and B=7 for c=2 the final set is empty; smaller caps are contained in these. Zero nonminimal differences cannot work for either c: the c=1 assertion is the prior wheel result, and multiplying the point and gap residues of an exact-2 lift by the inverse of 2 modulo 15 gives a unit-difference lift of the sign-swapped word, also excluded. The new gap residues can be lifted by taking actual successive increments ±1 and adding a large multiple of 15 to the initial half-gap.

## The first common odd holes at two square-precision places

[The marked D=22 example](https://github.com/eliottcassidy2000/math/blob/770517bc36a6c4a3da40641e76017069e1f30496/research/rh-witt-common-rail-odd-cycle-and-universal-crt-bank.md) is the first induced odd cycle of length ≥5 for **any pair of distinct primes both at precision two**, and precisely two banks witness entry. The first possible p-edge has degree cutoff p²+p, so for D≤22 only primes 2,3 can matter. A single place cannot make such a cycle by the [one-place perfectness theorem](https://github.com/eliottcassidy2000/math/blob/6e53db5d9e95566a7a1acb5593bec7a85eefe40d/research/rh-witt-carry-conflict-graph-perfect-and-exact-rails.md). For the upper limit 22 the following complete integer enumeration tests all vertex subsets via induced paths, checking all cutoffs, not just cutoff 21 (induced holes need not vary monotonically). It returns only (3,9,6,4,18) and (3,9,12,4,18), both at D=22. This is not the minimum with unequal precision, where [the mod-4/mod-3 example already works at 15](https://github.com/eliottcassidy2000/math/blob/fdd78d27b01e64b096295cc1d84502e1444828a3/research/rh-witt-two-prime-perfect-at-first-digit-sharp-pentagon.md).

```python
for D in range(1, 23):
    def edge(i, j):
        return i != j and i+j <= D and any(
            i % p == j % p == 0 and (i % (p*p) == 0 or j % (p*p) == 0)
            for p in (2, 3))
    vertices = [i for i in range(1, D+1)
                if any(edge(i, j) for j in range(1, D+1))]
    def visit(a):
        for t in vertices:
            if t <= a[0] or t in a or not edge(a[-1], t):
                continue
            if any(edge(t,u) for u in a[1:-1]):
                continue
            if len(a) > 1 and edge(t,a[0]):
                if len(a) >= 4 and len(a) % 2 == 0 and a[1] < t:
                    print(D, a+[t])
            else:
                visit(a+[t])
    for i in vertices:
        visit([i])
```

Three archive moves: [acyclic fold chambers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/acyclic-fold-chambers-triangle-and-long-cycle-gluing.md) tell us to distinguish realized signs from a formal fold cube; here the signed path has a least integral lift. [The Erdős #600 prism](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/candidate-conflicts-prism-and-lost-witness-marks.md) suggests recovering labeled witnesses rather than only a cycle length; there are two first entrants rather than one. [Crown shared-intersection budgets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crown-shared-high-low-shadow-budget.md) suggest charging every constraint to the same retained path, not replacing a degree cap by separate per-step checks.
