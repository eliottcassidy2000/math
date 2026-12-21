# Exact read length for any number of lies on the six-word row-160 language

At depth 160 the actual wheel-compatible folded language consists of six words forming an affine independent set, as checked in the [two-error folded-bank note](https://github.com/eliottcassidy2000/math/blob/2351e6bc1c8a26da74b8804a181f9db67a8dcf45/research/gilbreath-two-lie-banks-complementary-plane-obstruction.md). Consequently any assignment of six binary codewords (after translating one codeword to zero) is implementable by physical linear XORs: assign values to the five independent source differences and extend each coordinate functional to the ambient space. This reduces the exact fixed-bank question to the six-word coding problem, with no requirement that the code itself be linear.

For t≥0 wrong answers, write d=2t+1. The exact fixed-bank length is
```
n(t) = ceil((5d+2)/3) = ceil((10t+7)/3).
```

**Lower bound.** Of the 15 pairs of codewords, at least six have equal weight parity: the minimum occurs at a 3|3 parity split. These pairs have even Hamming distance and therefore require at least d+1. Each column separates at most 3×3=9 pairs. Hence 9n≥15d+6.

**Upper bound.** Base distances 1,3,5 are realized by codes with respectively 3,6,9 columns:
```
d=1: 0,1,2,3,4,5
d=3: 0,7,25,30,42,45
d=5: 0,31,227,364,437,474
```
Append the ten balanced 3|3 partitions of the six words, up to shore exchange. Each pair is separated by exactly six of them, since two of the remaining four words must join the first word's shore. Appending the block repeatedly adds ten reads per six distance, matching the lower bound in every odd-distance class.

The reads start 3,6,9,13,16,19,23,26,29,... . This corrects the earlier displayed formula (the listed values were already correct). It applies to any affinely independent six-word language, not to the earlier larger folded languages.
