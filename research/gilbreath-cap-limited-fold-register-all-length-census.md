# Exact all-length census of composable Gilbreath max/address registers

Ramanujan's [cap-two toggle obstruction](https://github.com/eliottcassidy2000/math/blob/14c03dae011f549757e18e44288777cf8c104662/research/ramanujan-gilbreath-cap-two-equality-sharp-prime-alias-and-toggle-register.md) shows why the last high point on the old edge is not enough. Here is the size of an exact **reusable** substitute on bounded carry blocks.

A word of n gate heights in {0,…,c} acts by the successive folds x↦|x−a|. For each entering x in {0,…,c}, retain the terminal height, the maximum over the trajectory including time zero, and the last address of that maximum. Let N_c(n) count the different full tables at fixed n. These are block-state counts, not counts of prime windows.

The exact formulas below use Newton coordinates: coefficients in each row multiply binom(n−base,j), starting with j=0.

| cap c | base | Newton coefficients in order |
|---:|---:|:---|
| 1 | 1 | 2, 2 |
| 2 | 4 | 55, 56, 33, 7 |
| 3 | 6 | 1155, 1189, 783, 283, 42 |
| 4 | 9 | 45229, 37027, 21324, 8183, 1895, 203 |

Each formula holds at every n at or above its base. Earlier values, starting at n=0, are respectively (1); (1,3,9,24); (1,4,16,60,190,504); and (1,5,25,119,475,1571,4398,10670,23035).

In particular a cap-two block needs exactly ceil(log2 N_2(n)) bits in the worst case when its length is known and all legal arrivals can undergo the same evaluation. This is 3 log2 n+O(1), not linear in n, even though an individual-height read bank can take linearly many sites to evaluate a specific register. The cap-three and cap-four costs rise to 4 and 5 log2 n+O(1). This concerns terminal/maximum/last-maximum, **not** the entire output profile, the first time of hitting a value, or every last-height crossing.

## Why the register composes and is minimal

For words U,V of known lengths, run V on the terminal height of U. Take the larger maximum and its corresponding address, choosing the V address shifted by |U| on ties. The resulting endpoint is V's endpoint at that argument. This pairwise row law gives the exact table for UV, including a shared junction. Conversely two distinct tables differ on some legal input, as an immediate read of one of the three marked answers shows. No representation returning those answers can identify the two. This proves minimality without assuming that every arithmetic edge has every possible arrival.

## Why the census counts fibers rather than words

Fix a proposed maximum for every initial height. For each depth, give a mark mask identifying precisely which trajectories have their *last* visit to their proposed maximum at that depth. The fixed maxima, mask word and final vector are a unique encoding of one table. Scan masks left to right and maintain the set of simultaneous current vectors obtainable from some single shared gate word. Do not split the trajectories into independently chosen gate words.

At each step for each possible vector and each named gate, discard heights above the proposed caps and visits at the exact cap after that trajectory's mark. At the current step any subset of as-yet-unmarked cap hits can be marked. Read one mask and union all possible resulting vectors into its deterministic successor. At the end require all trajectories marked and count the possible final vectors, not the possible gate histories. At time zero apply the same subsets rule to the identity vector. Thus a deterministic transfer matrix T and a nonnegative terminal vector f count precisely N_c(n).

The exact replay builds 12, 123, 1454 and 20670 reachable states for caps 1 to 4. It verifies the vector identities
```
T(T−I)^2 f=0;   T^4(T−I)^4 f=0;
T^6(T−I)^5 f=0; T^9(T−I)^6 f=0
```
for their respective matrices. Applying any further power of T proves the finite-difference rule for all lengths at once. The polynomial is therefore not an extrapolated fit. Independent direct enumeration of short gate tapes checks the masks-to-table correspondence.

## Every fixed cap is eventually polynomial

There are no nontrivial directed cycles in the transfer graph. The marked set can only grow, so along any cycle it is constant, every transition reads mask zero, and the proposed maximum tuple is fixed. Immediately after the first zero-mask step, every surviving current vector is strictly below its proposed cap on trajectories already marked. The gate a=0 is the identity, hence is now legal for every surviving vector in a zero-mask step. The deterministic union of successor vectors can therefore only grow at each further zero-mask step. The only cycles are self-loops. This argument uses the physical identity gate, not a count of the states sampled at small caps.

After deleting self-loops the reachable transfer graph is a finite DAG. Its generating function is consequently a finite sum of terms of the shape z^a/(1−z)^b, one from each successful path in the loop-deleted graph, with a positive terminal coefficient. Thus the census is eventually an ordinary polynomial for every fixed cap. Its degree is one less than the maximum number of self-loop vertices on a successful loop-deleted path. This number is finite and the degree is at most c+1, since maxima and terminal vectors range over constant-sized sets and the c+1 last addresses have at most (n+1)^(c+1) choices. This also gives a constructive exact recurrence and degree procedure at arbitrary cap.

This is a composability result for a supplied bounded incoming block. It does not produce a single cap for the infinite prime wall or regenerate the entire input block from max/address.
