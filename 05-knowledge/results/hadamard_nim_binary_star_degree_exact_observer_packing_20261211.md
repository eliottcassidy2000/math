# Exact binary clock packing through an incomparable degree fork

December 11, 2026. Companion to the nested-degree packing theorem. Here the sector degrees themselves need not form a chain. The key is that over F₂ there is exactly one nonzero degree-one time bin.

## Exact rule

Take one free orbit and an abelian protected action with degrees supported on {1,d₁,…,dₖ,E}, where 1<dᵢ<E, dᵢ divides E, and the dᵢ are pairwise coprime. Write h for the normalized budget, so a time bin of degree b has volume b h and can accept a sector of volume e iff b divides e. The count of degree-e sectors is nₑ, and I_b is the number of time bins of degree b.

All bins aside from degree one either serve only E, or belong to a private branch i (1<b|dᵢ), where they serve dᵢ and E. Use the E-only bins first, up to their total capacity for E. This never removes any other usable space. Let K be the remaining top inventory.

In branch i define Mᵢ=Σ_{1<b|dᵢ} I_b floor(b h/E), Uᵢ=Σ_{1<b|dᵢ} I_b floor(b h/dᵢ). If we send j≤Mᵢ top sectors to that branch, the maximum local medium inventory it can absorb is Uᵢ−j E/dᵢ. Indeed place the j top sectors first; each occupies exactly E/dᵢ otherwise usable medium slots. Consequently the common degree-one bin must take volume

  fᵢ(j)=dᵢ max(0,n_{dᵢ}−Uᵢ+j E/dᵢ).

Start the bill at n₁+Σ fᵢ(0). For each branch take the successive increments fᵢ(j)−fᵢ(j−1), up to Mᵢ terms. There are zero increments, at most one strictly between 0 and E, then increments E. Merge those nondecreasing lists with unlimited increments E (one top sector in the common bin), and sum the cheapest K increments. The resulting bill is the *minimum possible* common-bin volume and feasibility is exactly bill≤h. Taking the shallowest index first at ties respects the prefix constraint, so greedy yields a legal allocation. The bill can be computed without unrolling the lists: aggregate zeros, sort at most k strictly intermediate increments, then charge E for every remaining sector.

The use of a single common bin matters: only its total volume remains to be checked. No analogous claim for several degree-one bins or branches sharing a nontrivial divisor follows from this argument.

## Exact families where the total-volume bound loses a factor approaching three

Over F₂ the group C₃ᵃ × C₇ᵇ has sector degrees 1,2,3,6. The respective time-bin counts are 1,1,2,9. Its sector counts are 1, (3ᵃ−1)/2, (7ᵇ−1)/3, and (3ᵃ−1)(7ᵇ−1)/6, since the orders of 2 modulo 3 and 7 are 2 and 3.

* For a=1 and b≥1 the exact observer cost is 7^(b−1). The degree-1 and degree-3 sectors alone occupy 7ᵇ volume in the common and degree-3 bins, of total capacity 7h. At h=7^(b−1), put 2h medium sectors in the two degree-3 bins and the remaining (h−1)/3 in the common bin with the trivial sector. The degree-2 sector fits its private bin, and all degree-6 sectors fit the degree-6 bins.
* For b=1 and a≥1 the exact cost is 3^(a−1). The degree-1 and degree-2 sectors occupy 3ᵃ volume in bins of combined capacity 3h. At h=3^(a−1) use h degree-2 sectors privately and (h−1)/2 in the common bin; the two degree-3 sectors and all degree-6 sectors fit their private bins.

In either family the unrestricted total-volume lower bound is ceil(|H|/63), and the ratio of the true budget to that bound tends to 3. The obstruction is the local bottleneck, not rounding and not the existence of a large degree-6 clock.

The companion replay checks 106,920 finite fork allocations against an independent bin-by-bin backtracker and exercises both closed families through exponent 12.
