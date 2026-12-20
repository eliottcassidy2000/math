# Exact row-110 seed with 155,484 raw half-gaps left ambiguous

On the first **262,144** half-gaps of consecutive odd primes, from 3 through **3,681,151**, the interval bank in this note leaves **155,484** magnitudes ambiguous, each between two positive values of the same parity. All **2^155484 independent completions** give the **identical entire row 110**, with its odd-indexed binary lane and overall cap 2. The leading wall is safe before the seed, and a bounds-only replay gives a fully binary row by **112**. In particular the [row-128 cap-and-parity transfer](https://github.com/eliottcassidy2000/math/blob/8b2d7a1bd8cea9e1744d3b7b4ed0655457a0d5b7/research/heraclitus-gilbreath-backward-wall-quotas-optimal-sparse-reads.md) needs no extra seed heights.

* Keeping just the usual four-wide bands (and the parity within each) gives **144,166** ambiguous sites for the identical-row requirement. Trying the opposite two-value interval at still-fixed large gaps adds **11,318**. The other **106,660** are singletons, including **49,779** gaps already fixed as 1 or 2 in the original color scheme.
* If only the lane and cap, not exact equality of the whole row, are required, the same order gives **144,751** usual-band sites or **156,005** two-value sites after the alternate pass. That box certifies a binary row by 128.
* The palette is chosen offline with the full reference. Verification uses **only** the printed lower and upper bounds, never the erased choices. This is a finite sufficient certificate, not an optimality result.

## Why overlapping edits are allowed

Start at the exact tape. Process candidates in increasing upper color endpoint (stable index order); tentatively widen one input and recompute the affected dependency cone up to depth 110. A child depends on adjacent parents; for two-row updates use the shared middle rather than allow it to vary in two directions independently. Accept only if the rooted boundary stays binary through 110 and every affected row-110 box is still the required reference singleton. After the usual-band pass, for a remaining raw gap x≥3 try the other parity-matched side {x−2,x} or {x,x+2}. This allows arbitrarily many previous cones to overlap: every new certificate retains the interval bounds of all accepted choices jointly. It does not rely on separated footprints or on a promise that individual perturbations vanish before meeting. In contrast, [Euclid's eight-gap patch method](https://github.com/eliottcassidy2000/math/blob/8dfdefddf0469dee59c2f18abdbb9113223ab3b1/research/euclid-gilbreath-row110-adaptive-eight-gap-erasure.md) verifies interactions by checking patch completions explicitly.

One-row parity intervals are sound under adjacent absolute difference. For a two-row diamond use
```
||a−b|−|c−b|| = min(|a−c|, |a+c−2b|).
```
The upper bound is attained at one of the two endpoints of the shared middle box, because for fixed a,c the expression increases with the distance of b from (a+c)/2 until it plateaus. At fixed middle endpoint, take the greatest separation of the near/far distance bounds on the two sides. The lower bound is the lesser distance to zero of A−C and A+C−2B; these are single arithmetic progressions of step two, except that the second can have step four when A,C are singletons. Intersect with the one-row box. The formulas are valid even when actually possible triples form a strict subset of the independent box. Every update and the final block are independently replayed.

The entire usual-band box without retained readings protects the first 110 normalized wall tests but fails the row-110 seed check badly (maximum caps 35 and 44 on the two lanes). The difference is the selective retention of those input heights that obstruct the seed in this envelope, not a proof that every coarse completion of the unrefined tape cools by 112.

## Replay

Download [the C++ source](https://github.com/eliottcassidy2000/math/blob/d3ca99c8c1bc2714cac3e7c62ffaddce47502f5b/research/gauss-gilbreath-row110-coarse-seed-certificate.cpp) and run:
```sh
c++ -O3 -std=c++17 gauss-gilbreath-row110-coarse-seed-certificate.cpp -o seed110
./seed110 2 alternate same bank.txt
./seed110 verify same < bank.txt
```
The generator uses the actual prime sequence to choose the bank. The separate verifier accepts only the 262,144 pairs of bounds and does not even run the prime sieve. I ran both modes; the output is 155,484 widened entries and 262,016 binary cells at row 128. The tighter row-112 check is the same verifier with max upper bound printed at each row 110–114: 2,2,1,1,1. The generated plain-text bank digest is `6f1e8ec4d220f91deee773a4948756e71060a7958ec7b082b0225568ca6e02d3`. To compare the cap-only bank, omit the argument `same` from the generator (it reports its count without needing a bank export).

This certifies the finite seed from coarse inputs; it does not give an unconditional rule that finds such a row indefinitely.
