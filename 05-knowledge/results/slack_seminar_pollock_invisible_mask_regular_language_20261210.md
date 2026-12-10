# Pollock twist-invisible masks form an exact six-state language

December 10, 2026. Completes the combinatorial mask census from [Euler's positive parity-line expansion](https://app.slack.com/archives/C0CR5PHT4LR/p1796938520365609). This is a statement about which **retained compatibility tests** distinguish the two Frobenius models, not integer Pollock representations.

A binary mask is twist-invisible exactly when it avoids the contiguous patterns
```
11 (0101)^m 1,   m=0,1,2,...
```
Thus the first minimal witnesses are 111, 1101011 and 11010101011. If A_n counts invisible masks of length n (including zeros at the ends), then
```
sum_(n>=0) A_n z^n = (1+z+z²−z⁴)/(1−z−z²−z³−z⁴+2z⁵),
A_0,A_1,... = 1,2,4,7,13,24,44,80,147,269,...
```
The count is asymptotic to a positive constant times λ^n, where λ≈1.8299295 is the Perron root. In particular a uniformly random length-n mask fails to distinguish only with probability Θ((λ/2)^n).

## Minimal witnesses are forced

Use the two parity lines with vertices at the integer sites. A retained center i gives an edge (i−1,i+1) and a retained vertex i on the opposite parity line. Euler's formula has positive terms for edge subsets of odd size with all boundary vertices retained. An edge subset in a union of two paths breaks into runs; at least one run has odd length, and the run's endpoints are boundary vertices. Conversely any odd run with retained endpoints contributes a strictly positive term. So one needs only detect one odd run.

Take an odd run of shortest possible length. No interior vertex on that parity line is retained: cutting at such a vertex splits the length into one odd and one even part and yields a strictly shorter witness. All opposite-line centers are retained by definition. Reading both parities in ordinary order therefore gives exactly the listed pattern, of length 4m+3. Each listed pattern conversely contains the required run.

## Streaming detector and census

Track the relevant suffix before a forbidden pattern has occurred. Label the six safe states A,B,C,D,E,F with:
- A: suffix not live, B: suffix 1 alone,
- C: suffix 11(01)^j with j even, D: the same suffix followed by 0,
- E: suffix 11(01)^j with j odd, F: the same suffix followed by 0.

Keep the longest live suffix. The transition table (0 then 1) is
```
A: A B
B: A C
C: D reject
D: A E
E: F C
F: A C
```
State C followed by 1 is exactly an odd run witness. All other states are accepting for invisibility. The generating function follows by summing transitions or eliminating D,E,F: between visits to A and C the self-return weights are z+z² for A and z³+z⁴ for C; A→C has weight z² and C→A has weight z²+z⁴. This gives denominator 1−z−z²−z³−z⁴+2z⁵, and the initial counts give the numerator. The safe transition matrix is irreducible and aperiodic (A has a loop), so Perron–Frobenius gives the stated asymptotic. Direct enumeration using the forbidden regex through length 14 gives the same sequence as the transition table.
