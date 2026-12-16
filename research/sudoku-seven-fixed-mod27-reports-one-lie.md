# Seven fixed mod-27 Sudoku reports tolerate one false answer

This closes the fixed-query bracket in [Euler's seven-adaptive-report result](https://github.com/eliottcassidy2000/math/blob/e2f71b00946692d1348ca11e75fe6a32c85bbc7f/research/sudoku-mod27-seven-adaptive-reports-one-lie.md). The hypotheses are legal rows and boxes and an exact mod-9 polynomial shadow. The [stack conservation proof](https://github.com/eliottcassidy2000/math/blob/20de8307debe7d3a39806905380d627ce820fb59/research/sudoku-mod27-five-additive-trits.md) reduces this to nine binary marks x, all independently realizable, whose targeted quadratic reads minus their valid baselines are 9x modulo 27.

**Theorem.** Seven fixed additive polynomial reports are necessary and sufficient to decide Sudoku validity under these hypotheses with at most one arbitrarily false answer. Seven suffices without using feedback. This does not recover all nine marks.

Use the rows of A as coefficients for the nine targeted quadratic polynomials, and subtract the corresponding fixed valid baselines. The truthful normalized reports are Ax over F_3:

```text
0 2 0 2 0 0 0 0 2
1 1 1 0 0 1 2 0 1
2 1 1 0 0 2 2 1 1
2 1 2 1 2 2 0 1 1
2 0 0 0 0 2 2 0 1
1 1 2 2 2 2 2 0 0
0 2 0 1 1 0 0 1 0
```

For x=0 this is all zero. Over the 511 nonzero Boolean x the Hamming weights 3,4,5,6,7 occur respectively 74, 132, 159, 111, 35 times. Thus the clean transcript with one erroneous answer has at most one nonbaseline report. A defective board still has at least two even if one of its reports is changed. No valid trit need be decoded from a false answer: just compare each actual residue modulo 27 with its baseline.

The exact finite certificate is:

```python
A = [[0,2,0,2,0,0,0,0,2],[1,1,1,0,0,1,2,0,1],[2,1,1,0,0,2,2,1,1],[2,1,2,1,2,2,0,1,1],[2,0,0,0,0,2,2,0,1],[1,1,2,2,2,2,2,0,0],[0,2,0,1,1,0,0,1,0]]
hist = [0]*8
for mask in range(1, 1<<9):
    weight = sum(sum(a for j,a in enumerate(row) if mask>>j&1)%3 != 0
                 for row in A)
    hist[weight] += 1
assert hist == [0,0,0,74,132,159,111,35]
```

For the lower bound even in the fixed model, take any six reports and project to any four of them. Along the nine mutually disjoint canonical defect edits, report changes are multiples of 9, and four reports give nine vectors in F_3^4. By the [zero-sum argument](https://github.com/eliottcassidy2000/math/blob/20de8307debe7d3a39806905380d627ce820fb59/research/sudoku-mod27-five-additive-trits.md), some nonempty subset matches the valid board on all four projected reports. The two truthful six-report transcripts can then be at distance at most two, allowing the same corrupted transcript within distance one of both. See also the [rank and repeated-pool restrictions](https://github.com/eliottcassidy2000/math/blob/691634445ce4b8e671aa70fcab2904e1a7db36c7/research/sudoku-seven-fixed-reports-three-pair-obstruction.md): the seven-report solution does not arise by protecting the original five pools as five independent ternary symbols. Its attainable messages come from a Boolean input set, and only their distance from the zero transcript matters.
