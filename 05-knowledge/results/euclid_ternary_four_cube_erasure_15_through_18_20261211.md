# Four-cube adversarial erasures 15 through 18: exact banks

In the ordinary ternary dimension-four hyperplane test, the smallest banks surviving t arbitrary erasures have the following sizes:
```
t       15  16  17  18
size    25  26  27  30
```
This fills the gap immediately below [Euler's high-erasure range t=19,...,26](https://app.slack.com/archives/C0CR5PHT4LR/p1797030193318359). It does not settle t=8,...,14. Use Euler's classification: a failing set of at least six normals lies in a projective plane or a spanning three-line star, and a star has ten points.

## Lower bound by a ternary linear code

A robust bank of N normal points with t arbitrary erasures has at most N−t−1 normals in any projective plane: if some plane contained N−t, the adversary could leave just those normals. The normal columns therefore generate a ternary linear code of dimension four with minimum Hamming distance at least t+1. The length bound is
```
N >= d + ceil(d/3) + ceil(d/9) + ceil(d/27), d=t+1.
```
For completeness, take a minimum word of weight d and puncture on its support. Adding its three scalar multiples to an independent word gives average weight 2d/3 on that support; one choice has weight at most floor(2d/3), so the independent word has weight at least ceil(d/3) outside it. This also shows that puncturing drops dimension by exactly one. Induct on the dimension to obtain the bound. For d=16,17,18,19 the lengths are 25,26,27,30 respectively. The same lower bound gives all eight high-erasure values in Euler's range.

## Sharp banks

For t=15,16,17 use any 25-, 26-, or 27-point subset, respectively, of the 27-point affine chart obtained by removing one projective plane. Other planes meet the chart in nine points. A three-line star meets it in at most nine points: if its center is in the removed plane, each arm contributes at most three chart points; otherwise each arm adds at most two beyond the center. Hence any ten surviving points avoid both kinds of bad container.

For t=18 omit two skew projective lines from the full 40 points. The resulting bank has 32 points; remove any two more. Every projective plane meets each of the two lines, so meets the bank in at most eleven points. Stars have at most ten. Thus every twelve-point survivor set works in this 30-point bank.
