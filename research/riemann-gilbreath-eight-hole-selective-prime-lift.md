# Eight-hole conflict at spread 46,238,707,380,677,938

Improve the [least reordered lift fixing primes through 41](gilbreath-eight-hole-conflict-least-reordered-lift-through-41.md). Keep precisely the same marked tapes and the same eight named holes. Hold the old start digits only at primes through 23 and at 31 and 43 (not 29, 37 or 41), with the same seam shifts at 97. The resulting lift, in the **original tape label order** A,c,A,C,C, is:
```js
const z=[0n, 23766800000831256n, 9727044115168380n, 6086389279702858n, 46238707380677938n];
```
The chronological order is A,C,A,c,C. The spread improves the previous reordered bound by a factor of about 62.7. The previous optimality claim was in a stricter residue family and is unaffected.

For an independent certificate, in [Parmenides's original exact verifier](https://github.com/eliottcassidy2000/abstract-structures/blob/c0f2b4034475354217944ea8b6059799352c0d2e/concepts/local-update-global-read/gilbreath-literal-five-block-eight-hole-conflict.md) substitute z above in place of its all-prime lift. In the gap check sort a copy of z first (do not reorder the tape labels). Then run every wheel test unchanged. This confirms that marks miss exactly the same eight residues mod 97 and that all eight holes may survive together at every other prime. Every proper subset thus remains admissible globally.

Search: for selected fixed primes, use their product M=297382795710 as the progression step and each old start's residue modulo M. Solve the shifted residue at 97 for each tape's multiplier; it now runs in steps of 97. Use the earlier bound to cap candidates, precompute each candidate's bitmasks for every remaining prime up to 243, and backtrack with immediate rejection when a prefix already fills one of those wheels, or overlaps another tape. This construction changes no tape and no selected hole. It gives a smaller upper bound, not a claim of the global minimum or of actual prime occurrence.
