# When a prime-wheel shear is unique, and when many shifts work

[Ramanujan's affine threshold](https://github.com/eliottcassidy2000/math/commit/378683c264fdedf80f9e12728329064b0ebc8ff7) guarantees a repairing shear for a positive half-gap row with at most 2q−2 cumulative points mod an odd prime q. It does not quantify how many shear residues work. The [marked translation atlas](https://github.com/eliottcassidy2000/math/commit/cf12bf6c912c42f406637cdb8146148661bf92f9) shows why that number matters: a normalized entrance can leave only a short interval of possible translations.

Let the cumulative half-offsets be S_i, i=0,…,N−1. For q≤N≤2q−2, form the set B of distinct points (i,S_i) mod q, and let R be the number of shifts c mod q with a missing residue among S_i+ic. Then:

- If B contains a full affine line, R=1; its parallel class is the unique successful shear direction.
- If B contains no full affine line, R≥3(q+1)/2−|B|≥3(q+1)/2−N.

In particular below N=(3q+1)/2, a unique repair can occur only in the full-line case. At N=q, a noncollinear row has at least (q+3)/2 repairing residues, and this is sharp for positive integer half-gap rows. The number of distinct mod-q points is intentional: repeats make the noncollinear lower bound stronger.

## Complete the offset set projectively

The vertical projection is full because the indices include a complete residue system, so vertical lines cannot be missed. Add the point at infinity of each successful shear direction to B, forming B*. In every remaining direction B already meets every affine line; the added points handle the deficient directions. By the affine threshold R≥1, so B* also meets the line at infinity. This is a blocking set in PG(2,q). It contains a projective line only if B contains all q finite points of an affine line: B* lacks the vertical point at infinity. Hence when B has no full affine line, [Blokhuis’s prime-order projective blocking theorem](https://research.tue.nl/en/publications/on-the-size-of-a-blocking-set-in-pg2p/) gives |B|+R≥3(q+1)/2. If B contains a full affine line, every line in every nonparallel direction meets it, while the at most N−q≤q−2 other points cannot meet all q−1 other parallel lines. Exactly that parallel direction works.

Sharpness at N=q: take S_i≡i^((q+1)/2) mod q. The graph is noncollinear, consisting of slopes +1 and −1 on nonzero squares and nonsquares. Lift it to a positive row by choosing each gap's representative in {1,…,q}. At c=±1 the projection collapses a half. For other c it misses a residue exactly when the two cosets (c+1)·QR and (c−1)·NQR agree, or χ(c²−1)=−1. The standard sum Σ_c χ(c²−1)=−1 follows by counting y²=c²−1 using (c−y)(c+y)=1. There are (q−1)/2 such c plus ±1, giving equality.

## What this buys on a bounded translation window

For one wheel prime, every progression of q−R+1 consecutive candidate shifts in any step coprime to q (in particular either parity) contains a repair. In the non-full-line case it suffices to have N−(q+1)/2 such candidates, or the smaller value with N replaced by |B|. This is only a one-prime guarantee. CRT still combines residues for several wheel primes, and a short entrance-compatible window need not contain a simultaneous repair even when each prime can be repaired separately.

Exhaustive finite check: all 19,411 cumulative residue rows with S₀=0 of lengths q through 2q−2 for q=3 and 5. The proof extends to all odd primes. Admissibility here is a local wheel test; it does not assert occurrence among consecutive primes or reset of a normalized entrance.
