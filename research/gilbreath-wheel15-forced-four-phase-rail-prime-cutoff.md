# A closed wheel-15 component forces a four-phase prime gap rail

**PROVED, for the indicated exact Gilbreath branch.** A distinguished address in the [wheel-15 shared-sign automaton](https://github.com/eliottcassidy2000/math/commit/9a5902e29f44bf44a6848cf8a63994138be37d3f) forces a periodic *integer* half-gap pattern, not just periodic residues. A further prime ℓ not dividing the center gap then allows at most 3ℓ−3 prime vertices, under the hypotheses below. This is a pointwise obstruction for an actual consecutive-prime block on that component, not a bound for the general wheel language.

## 1. The address pins the signs

Write g_i=(p_(i+1)−p_i)/2 and suppose |g_(i+1)−g_i|=d>0 throughout the block, with gcd(d,15)=1 and all primes >5. On rescaling prime residues by the inverse of 2d modulo 15, the rule is x_(i+2)=2x_(i+1)−x_i±1, with every x a unit. The four-state cycle of ordered pairs is

    (7,7) → (7,8) → (8,8) → (8,7) → (7,7).

At each edge there is only one legal continuation: competing values are 6 or 9 (divisible by 3), or 5 or 10 (divisible by 5). The signs from the phase (7,7) are +,−,−,+ forever as long as the absolute-difference condition persists. Consequently, from that phase the exact half-gaps are g,g+d,g,g−d repeated, where 15 divides g. Other phases are rotations of this same pattern (one can call g the center of the corresponding signed sequence). If an entire period occurs, positivity gives g>d. The prime shifts in a period relative to its first prime, at four phases, are 0,2g,4g+2d,6g+2d. One full period advances by 8g.

## 2. Four zero addresses, sharp third-prime budget

Fix an odd prime ℓ≥7 with ℓ∤g. Normalize offsets by 2g modulo ℓ and put t=d/g modulo ℓ. The normalized offsets at index n=4j+i are 4j+c_i, with c=(0,1,2+t,3+t). Varying the normalized starting prime only translates all zero addresses by a multiple of four (since 4 is invertible mod ℓ), so it suffices to compute with starting residue zero. Within a cycle of 4ℓ indices, the zero addresses are precisely the four CRT points

    (n mod 4, n mod ℓ) = (0,0), (1,0), (2,−t), (3,−t).

The sharp number of consecutive wheel-admissible vertices, over start phases and initial residues, is the largest circular gap between these four addresses minus one. The maximum over t is 3ℓ−3 for every odd ℓ. Here is a short proof of sharpness:

- The first two addresses have circular spacings ℓ and 3ℓ; the second pair has the same spacings. Therefore any zero-free interval lies in a gap of size at most 3ℓ. For an actual gap of size 3ℓ, its endpoints must be one whole pair, but the other pair cannot both lie strictly inside the complementary short arc of size ℓ.
- A gap of size 3ℓ−1 would require shaving a single position off the long gap of the first pair (or, if both endpoints are from the second pair, would contradict its own spacings ℓ and 3ℓ). For ℓ≡3 mod 4 the long gap of the first pair runs 0→3ℓ, and its two one-step-inward positions have phases 1 and 0, not 2 or 3. For ℓ≡1 mod 4 it runs ℓ→4ℓ. The two one-step-inward positions are ℓ+1 of phase 2 and 4ℓ−1 of phase 3, but the other zero of their pair is respectively ℓ steps later or ℓ steps earlier, strictly inside the candidate gap. Both cases exclude 3ℓ−1.
- At t=2 the zero set is {0,ℓ−2,ℓ,4ℓ−2} for ℓ≡1 mod 4 and {0,3ℓ−2,3ℓ,4ℓ−2} for ℓ≡3 mod 4. In either case a gap of 3ℓ−2 is attained.

For ℓ=7 and t=0,…,6 the exact ceilings are 6,14,18,10,10,18,14. In particular, if 7∤g, this whole component admits at most 18 consecutive prime vertices above 7. If ℓ divides g, the rail has only two residual positions: p_0 and p_0+2d, and can survive that single wheel forever when both are nonzero. This is why the third wheel must be selected using the named center g. For every g>0 a prime ℓ≥7 not dividing g exists. When all vertices exceed that prime the bound applies directly; without this size assumption, at most one of the would-be composite positions can be the exceptional prime ℓ itself, giving the weaker bound 2(3ℓ−3)+1.

The strongest modulus can be selected after reading g and d. For example the actual consecutive-prime block 967139, 967171, 967201, 967229, 967259 has four half-gaps 16,15,14,15 and three unit comparisons on this component. Here g=15 and d=1, so the seven-wheel ceiling is 14 (not the generic 18), without invoking any randomness model. The bound of 18 is sharp for a residue wheel, not for true primes.

## 3. What this inherited and what it does not prove

The [named Witt anchor](https://github.com/eliottcassidy2000/math/commit/e8c87ffa29c32881fdfd15be4593e196c1b152f6) illustrates why enforcing a specific address may change the entire retained branch. The [mixed Pascal seam atlas and matching cutoff](https://github.com/eliottcassidy2000/math/commit/5b99766fc40575aff75e4738d2381b06cdc25d47) likewise keeps the same starting address before lifting; here it is the center g and the four actual integer offsets. A mod-15 entropy estimate cannot replace this component argument, since a deterministic component has entropy zero yet still requires an arithmetic obstruction. The large branching component remains unbounded on actual primes by this method, as do longer-range arbitrary signed descendants. This is not a proof of Gilbreath’s conjecture.
