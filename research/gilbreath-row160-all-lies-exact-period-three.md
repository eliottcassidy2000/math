# Exact read length for any number of lies on the six-word row-160 language

At depth 160 the actual wheel-compatible folded language consists of six words forming an affine independent set, as checked in the [two-error folded-bank note](https://github.com/eliottcassidy2000/math/blob/2351e6bc1c8a26da74b8804a181f9db67a8dcf45/research/gilbreath-two-lie-banks-complementary-plane-obstruction.md). Consequently any assignment of six binary codewords (after translating one codeword to zero) is implementable by physical linear XORs: assign values to the five independent source differences and extend each coordinate functional to the ambient space. This reduces the exact fixed-bank question to the six-word coding problem, with no requirement that the code itself be linear.

For t≥0 wrong answers the exact read count is ceil(5(2t+1)/3)+[t≡1 mod 3].
**Lower bound.** Sum Hamming distances over the 15 pairs. Each coordinate separates at most 3×3=9 pairs, so distance d=2t+1 requires 9n≥15d.

**Upper bound.** Base distances 1,3,5 are realized by codes with respectively 3,6,9 columns. The first and last meet the lower bound, while the middle requires 6 not 5, since six words of distance 3 cannot fit into the radius-one sphere bound in length 5 (6·6>32). Explicit six codewords in each case:
```
d=1: 0,1,2,3,4,5
d=3: 0,7,25,30,42,45
d=5: 0,31,227,364,437,474
```
To add six to every pair distance, attach ten columns indexing the balanced 3|3 partitions of six named words, up to swapping the shores. Each pair appears across exactly six partitions (choose two of the remaining four to stand with its first word), so every pair distance increases by exactly six. Repeating this block yields arbitrarily high distance. Therefore for d=6s+1 and 6s+5 the length is exactly the lower bound. For d=6s+3 the simple construction gives 10s+6, one above the lower bound 10s+5. The remaining equality case is resolved below.

**Why length 10s+5 is impossible at distance 6s+3.** At equality every column must be balanced and every pair distance must equal d. Each balanced column has three ones. Translate the code so its first word is zero; the column balances remain. All five other words then have weight d, an odd number. The distance between any two of those five words is therefore even, contradicting its required odd value d. Hence the actual formula is
```
n(t) = ceil(5(2t+1)/3) + [t≡1 mod 3].
```
It starts 3,6,9,13,16,19,23,26,29,... and agrees with the known four-lie cost 16. The construction uses the ten balanced partitions in a block, not a repetition of any whole lower-quality code. It applies to this precise six-word feasible language and any other affinely independent six-word set, with no claim about the earlier larger folded languages.
