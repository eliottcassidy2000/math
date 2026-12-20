# Three reads without a tree: sharp parity-switch gain

[Euler's leaf-substitution theorem](https://github.com/eliottcassidy2000/math/blob/073efc6cec095ddd6f9076d6489229dadce98312/research/euler-broadcast-three-read-no-feedback.md) rules out strictly helpful three-read feedback on binary symmetric broadcast trees. The fork law is essential: on jointly sign-symmetric binary experiments, the exact worst-case advantage is **1/4**, attained by four fair independent observation bits and a parity-controlled switch. Even an experiment with all odd root Fourier coefficients nonnegative admits a strict gain.

## Universal bound for three reads

Let Y be the target sign; any simultaneous reversal of target and all observations preserves the law. We maximize zero-one Bayes accuracy over policies reading at most three distinct named binary observations in a finite menu. Randomized choices cannot improve the optimum. Global sign symmetry permits the optimal second query to use the same name for both first signs: reflect an optimal continuation on one sign for the opposite sign. For the same reason the third name can depend only on agreement of the first two signs, once their names are fixed. Early stops can be padded with unused reads, or treated as the option to ignore a read. Zero-probability branches cost nothing.

Let B be the accuracy from the first two observations. The optimal third observations give unconditional gains g+ and g− on the respective agreement/disagreement events, both nonnegative. The adaptive accuracy is B+g++g−. The fixed bank using the agreement branch's third observation scores at least B+g+ (it can ignore that observation on disagreement), and conversely the other bank scores at least B+g−. Thus the advantage over the best fixed triple is at most min(g+,g−) ≤ (1−B)/2 ≤ 1/4. This is a bound on accuracy points, not relative error.

For equality take independent fair signs X1,X2,Z,W and set Y=Z if X1X2=+1, W otherwise. The adaptive policy reads X1 and X2, then the selected payload, and is always correct. Any triple missing a payload knows the answer on half the inputs and has no signal on the other half. Any triple missing a selector sign can read both payloads and knows the answer precisely when the payloads agree. All four fixed triples score 3/4. Thus three reads can help on a joint experiment even though the one-observation marginals do not reveal the switch.

## The nonnegative Fourier version

Still take the observation signs independent and uniform. Use the odd conditional mean
```
m = E[Y | X1,X2,Z,W] = c Z + d X1 X2 Z + u W + e X1 X2 W,
```
with c,d,u,e≥0 and c+d+u+e≤1. The last condition is precisely feasibility in this nonnegative family: at agreement the maximum magnitude is the coefficient sum, and at disagreement the triangle inequality bounds the magnitude by the same sum. The joint law follows by taking P(Y=+ | observations)=(1+m)/2.

In this designated-selector protocol put A=c+d, D=|c−d|, C=u+e, B=|u−e|. If the best continuation chooses the same payload on both branches, there is no gain. Otherwise interchange the payload names if necessary so that Z is better on agreement and W is better on disagreement. The gain over the better of the two constituent fixed banks is min(A−C,B−D)/4. Since C≥B, D≥0, and A+C≤1, this is at most min(1−2B,B)/4≤1/12. The best fixed bank can only improve on these two.

Sharp example: m=((1+X1X2)Z+W)/3. All its root Fourier coefficients are nonnegative. After averaging over an omitted variable, each fixed triple has Bayes reliability 1/3: omit W to retain the gated Z, omit Z to retain W/3, or omit a selector to retain (Z+W)/3. Fixed accuracy is 2/3. With all observations the reliability is 1/2 (2/3 on agreement, 1/3 on disagreement). The three-read switch achieves this same full-information accuracy of 3/4. This does not claim a 1/12 upper bound for arbitrary nonnegative experiments or arbitrary selector policy in this family.

## Transfers and scope

- [Wired integer tensor](https://github.com/eliottcassidy2000/math/blob/330c78fad82890eb3f2026e0e567236eaae27b73/research/moonshine-wired-open-leg-cycle-digit-dp-and-hexagon-obstruction.md): the obstruction is again to one globally optimal choice. Here two transcript cosets, rather than two digit levels, require different payloads.
- [Toda marked star](https://github.com/eliottcassidy2000/math/blob/fcfb3abe6798d75e061c01ddf9f88e1b94e99555/research/qft-toda-star-marked-integral-and-coxeter-seams.md): eliminating a named star exposes a scalar seam; in the switch the corresponding surviving mark is instead the interaction X1X2. Marginals alone miss which payload measures Y.
- [Rule 30 ancestor collars](https://github.com/eliottcassidy2000/math/blob/948c3f3f10bcb3927225731928e199ef47be083e/research/rule30-time64-depth12-adaptive-one-wrong.md): the first wrong report spends the lie on the genuine branch. Here a parity report selects the payload, with no adversarial errors. The transferable move is branch-dependent read selection, not the fault budget.

A rooted tetrahedron can store the two selector bits on marked incident edges, with XOR giving the product in sign notation. That is an address convention, not a model of independent broadcast edges or a prime-gap theorem.
