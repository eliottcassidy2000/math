# Sharp extinction of an even maximum from its 2-adic parity run

Use the [maximum-cone rule and extinction clock](https://github.com/eliottcassidy2000/math/blob/1e3be3026ed599767c38558c6cf4adbc8b04086d/research/gilbreath-cap-four-reset-flip-and-extreme-extinction.md). If a word or one-sided infinite row lies in [0,M], an apex of height M can only come from an input window entirely in {0,M}. For **even M**, parity by itself therefore gives a uniform upper bound on maximum extinction. The bound is exact over all rows compatible with a specified parity tape.

Fix a binary tape x giving input parities, and let L be the length of its longest zero run (possibly infinite). If L is finite, after **L folds** the height M is absent from every compatible row. If L≥1 this is sharp: height M can survive to fold L−1. If zero runs are unbounded, there is one compatible row on which height M survives at *every* finite fold. At L=0 it is absent initially. These statements use no assertion that the full left boundary stays safe before extinction.

## Proof

Both extreme symbols 0 and M are even. Thus an M-cell at depth r needs a zero-parity run of length r+1, by the maximum-cone rule. Conversely in a chosen zero run take precisely one input equal to M at the left endpoint and the other inputs zero. The entire run evolves by XOR scaled by M and its leftmost value stays M through its last fold. If the zero runs are arbitrarily long, make this choice on each run independently and take every odd input to be 1. On a final infinite zero run a single M at its left endpoint suffices for all depths. This builds one witness, rather than a different input for each required depth.

## Exactly price the parity period when the left boundary is safe and periodic

A safe wall consists of bits. Its Pascal parity transform is the input parity tape, since that transform is its own inverse over F₂. If the wall is periodic with period 2^j, a tempting inference is that the input parity tape has the same period. Instead Lucas's rule gives
```
x_n = 2^popcount(⌊n/2^j⌋) · Σ_(i ⊆ n mod 2^j) w_i mod 2,
```
because the high bits of the submask i supply an even number of repeated copies unless n<2^j. For n with any high bit the entire sum cancels: the transformed tape is *zero after its first 2^j entries*. Thus safe periodic walls place no finite extinction bound on a subsequent even maximum, based on parity alone. One must keep an additional interior mark or more information about the actual height row.

This makes the scope precise: for an arbitrary fixed parity tape, bounded zero runs give sharp extinction, but eventual zero is maximally permissive. It does not infer that a row witnessing perpetual maxima also realizes the specified safe periodic wall. This is a synthetic cap result, not a claim about prime gaps.
