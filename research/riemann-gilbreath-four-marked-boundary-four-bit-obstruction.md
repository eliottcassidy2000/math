# Four boundary marks can force four adaptive driver bits

Extend [the three-mark read obstruction](https://github.com/eliottcassidy2000/math/blob/9a1c52567ce2017c7150b8415f97b96614188469/research/hadamard-gilbreath-three-boundary-adaptive-bit-gap.md). Use cap 38, four marked boundary cells (30,26,36,33), and then extremal entries 0 or 38. A 0/1 word names those extremal entries in boundary-to-inward order. Five possible completions have the identical first twelve outer drivers
```
30,4,6,1,22,20,2,1,14,14,4,1
```
but their next drivers are
```
010110010 -> 4
010110011 -> 22
010110111 -> 14
010110101 -> 6
010110110 -> 2
```
Thus the next value is one of {2,4,6,14,22}. In binary these are 6 (the hub), or 6 with exactly one of its bits of weights 2,4,8,16 flipped. Every useful query isolates exactly one candidate; answering as at the hub forces the other four to be excluded one at a time. Four adaptive digit reads are necessary and sufficient on this fiber, while arbitrary yes/no predicates use at most three. Direct replay enumerated all 512 length-nine completions: the stated first twelve drivers give exactly these five possible next values.

## A finite read bound at an arbitrary number of marks

Let x_i(t) be the front of the strip after dropping i named marks. Then x_i(t+1)=|x_i(t)−x_(i+1)(t)|. To predict x_0(t+1) from the past of x_0, infer a small triangular strip of hidden predecessors. At row i=1,…,m−2 the needed times are t−(m−2),…,t−i, giving m−1−i cells. Each is one of at most two values from the corresponding known pair in row i−1. The innermost marked stream, after dropping m−1 marks, needs only its one next state, either u or C−u, by boundary reflection. Thus at most 2^(1+(m−2)(m−1)/2) next values are possible, independent of the cap; diverging cases can be handled by at most that many minus one adaptive digit reads. This counts only upper possibilities: incompatibilities between histories can sharply reduce the fiber. When t is too small for the full triangle, the pre-initial entries are unnecessary (the unentered marked prefix is already prescribed). The bound specializes to two possibilities at two marks and four at three marks; it is not claimed sharp for four or more marks.

This is a named bounded local input experiment, not a claim that the extremal background recurs among primes.
