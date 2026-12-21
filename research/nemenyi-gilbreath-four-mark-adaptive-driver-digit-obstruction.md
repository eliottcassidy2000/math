# Four marked Gilbreath boundary cells can require four adaptive digit reads

Extend the [three-mark obstruction](https://github.com/eliottcassidy2000/math/blob/9a1c52567ce2017c7150b8415f97b96614188469/research/hadamard-gilbreath-three-boundary-adaptive-bit-gap.md). Here a finite row begins with four known strict marks and all further cells are 0 or the cap. The observer has the exact prior outer diagonal (successive first entries) and may query individual binary digits of the next value adaptively.

## A rank-four obstruction in the physical digits

At cap 32 use marked start (21,3,6,29). Appending eleven extremes can give the common outer history
```
21,18,15,5 | 5,4,1,19,19,10,7,13,13,4,1.
```
Among the 4096 twelve-extreme words, exactly six produce this history up to but not including the next output, which is shown in the second column (1 marks source 32):
```
100000000000    19
100000000001     1
100000000100    11
100000000101     3
100000000110    11
100000000111     7
```
Thus the *complete* next-value set is {1,3,7,11,19}, exactly a center 3 and the four values obtained by flipping one of binary positions 1,2,3,4. Any informative single digit distinguishes just one candidate from the four others. On the transcript for 3 the observer must query all four distinguishing digits. Checking those four suffices, so the physical digit budget is exactly four in this fiber, versus three unrestricted yes/no questions (five values). Scaling the whole construction by 2^k shifts the four relevant binary positions and preserves the obstruction at caps 32·2^k. This lower bound on the worst four-mark problem does not assert a sharp upper bound of four across all fibers.

## A general rectangular inversion bound, and a tighter four-mark count

Let x_j(n) be the apex of the portion starting at original position j and ending at newest position n, for each named starting mark j. Thus
```
x_j(n+1)=|x_j(n)−x_(j+1)(n+1)|.
```
To recover possible hidden values x_j(n) from the preceding outer history, invert x_j(t)∈{x_(j−1)(t−1)±x_(j−1)(t)}. To compute the current state for m marks, the first hidden row needs m−2 times, the next m−3, and so on down to one. Each inverse step at most doubles the number of states. The next innermost value (one strict mark against extremes) belongs to {u,C−u}; updating outwards now gives at most 2^(1+(m−1)(m−2)/2) candidate values. This is a finite upper bound independent of cap, and specializes to four candidates for three marks.

At four marks this can be sharpened from sixteen to **at most twelve** by merging branches before counting. Let A=x_1(n−1), Y=x_1(n), each with at most two candidates from known outer values. Then x_2(n) has the form A±Y, and the next innermost driver W has two candidates. The next x_1 is
```
| Y − | (A−W) ±Y | |.
```
For fixed d=A−W and a given Y≥0 the two values are |d| and possibly |2Y−|d||: when |d|≤Y both equal |d|, and otherwise one of them still equals |d|. Hence for each of the four possible pairs (A,W), the two choices of Y contribute at most three values (one common |d|, and at most two extras). Applying the final fold against the known x_0 cannot enlarge the set. This yields an eleven-digit adaptive upper bound for the universal four-mark problem; narrowing the gap 4–11 is open here.

Replay the fiber by starting each of the 4096 words from the same four integers, applying ordinary adjacent absolute differences until the row has one entry, and retaining runs whose initial fifteen first entries equal the displayed history. No primality, cap certification, or leading-wall conclusion is inferred from this controlled local word model.
