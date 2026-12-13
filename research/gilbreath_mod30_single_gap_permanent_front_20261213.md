# One gap of ten can seed a permanent front on the mod-30 wheel

Let D be adjacent absolute differences on a bi-infinite normalized gap
tape g, with raw gap 2(g+1). There is a mod-30 unit tape with exactly one
raw gap 10, every other gap at most 8, and a cell of height 3 at every
depth at least 2. In fact, choosing the start of the cone appropriately,
a one-sided restriction has height 3 at its apex at every depth at
least 2. This is a wheel-model result, not an actual prime counterexample.

Use the repeating normalized row 012321. Its residue cycle is
17→19→23→29→7→13→17, and its first difference is identically 1.
From residue 19 replace one instance of 123 by 402. The raw steps
(4,6,8) become (10,2,6), with the same sum 18. The old intermediate
residues 23,29 are replaced by 29,1, preserving all unit tests and the
terminal residue 7. There is exactly one new gap of size ten.

Take the first changed position to be 0. The second row is zero except
at positions (-2,0,1,2), with values (3,2,2,1) respectively. This follows
by taking two differences of the local row 12321040221012321, in which
the splice begins at index 6, since outside that local row all first
differences are 1. On a finite-support row the leftmost nonzero value
is reproduced one index to the left on every update, by subtracting zero.
So at time t≥2 the moving leftmost value at index -t is always 3.
Likewise the rightmost nonzero value always stays at the same index
2 and equals 1. Reflect the normalized tape and negate the underlying
increasing coordinates in reverse order; the wheel units are preserved,
and now the rightmost height 3 stays at index 0 throughout. Restrict
to the one-sided tape starting at 0; the rule reads only rightward,
so its apex is 3 for every t≥2. The single raw gap 10 is now its first gap.

This is stronger than a positive-density periodic obstruction: even a
single exception to the [sharp cap-eight cutoff](https://github.com/eliottcassidy2000/math/commit/0e1f0539b07acc552c0b5707ba146a677ccb0ee5)
cannot be allowed on the mod-30 model merely by charging its global
frequency. The shape and location of the comparison front matter.
