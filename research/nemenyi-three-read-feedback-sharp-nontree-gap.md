# The sharp three-read feedback gap without a tree

Let R be a fair sign and let the finite family of named signs X_i have joint law invariant under reversing R and every X_i. A read reveals one named sign, without error. Score a policy by its Bayes probability of correctly guessing R.

**The maximum advantage of three adaptive reads over the best fixed triple is exactly 1/4.** Four named signs suffice. Moreover, the joint law of all observable signs, even when augmented by every root/leaf pair distribution, does not determine whether the advantage is zero or 1/4.

This contrasts with the zero-gap [three-read theorem for symmetric tree broadcasts](https://github.com/eliottcassidy2000/math/blob/073efc6cec095ddd6f9076d6489229dadce98312/research/euler-broadcast-three-read-no-feedback.md). It isolates the role of the tree fork law rather than simply weakening the leaf balance hypothesis.

## Universal ceiling

A best policy can be chosen deterministic. After the first outcome, optimal continuation trees on the two signs are reflected copies: take an optimal continuation on plus and reverse its observations and its final guess to get one on minus. In particular the first two names are fixed. Take the posterior Bayes score B after those two reads. The third address can depend on agreement versus disagreement; call its two possibilities z and w. Write the adaptive score as A=B+g_++g_-, where g_+ and g_- are the **unconditional** increments from their respective branches. They are nonnegative since the extra sign can be ignored. The fixed triple ending in z earns at least B+g_+, and the one ending in w earns at least B+g_-. Thus the best fixed bank has score F≥(A+B)/2. As A≤1 and B≥1/2, A−F≤1/4. A stop can be treated as a read whose answer is ignored.

## Four leaves, identical observable laws, different gains

Sample X,Y,Z,W as independent fair signs. For 0≤t≤1, sample an independent sign N of mean t and set R=N times the selected payload. In the marked model select Z if XY=+1, otherwise W. In the comparison model select Z or W by an independent fair coin instead. These constructions are globally sign-symmetric. The entire observable vector is uniform in both. The posterior means given all the leaves are respectively

    t(Z+W+XYZ−XYW)/2
    t(Z+W)/2.

Both laws therefore have the same four root/leaf correlations (0,0,t/2,t/2) and all means zero, which determines their root/leaf pair distributions. One must keep a mixed coefficient involving the root and three leaves to tell them apart.

For a fixed triple take conditional expectation of the displayed posterior mean. A triple containing both payloads retains t(Z+W)/2 and has mean absolute value t/2. The marked triple XYZ instead retains t Z(1+XY)/2, also of mean absolute value t/2; XYW is the sign-reversed-selector version. In the comparison model a one-payload triple retains t Z/2 or t W/2, again giving t/2. Since success equals (1+mean absolute posterior)/2, the best fixed score in both models is 1/2+t/4. In the marked model the first two reads give XY, and the correct payload followed by its sign yields 1/2+t/2. This already matches full information. In the comparison model even all four signs give only 1/2+t/4, so no adaptive advantage. For t<1 both laws have full support on all five signs. At t=1 the marked law attains the universal ceiling.

An integer enumeration of the 16 observed words, two coin states, and both weighted root outcomes checked all fixed banks of up to three names for t=0,1/4,1/2,1 in both models (120 banks). It also checked the marked address policy on both laws.

## Structural dictionary and next test

The selector XY is the Boolean agreement bit, equivalently the XOR of two bit-encoded observations up to label choice. The four-leaf indicator is not a tree metric. The additional terms XYZ and XYW are opposite mixed marks; pooling over the selector cancels both. This is the same *kind* of loss as a [missed interaction in an observation chart](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd), not a claim of a tree or arithmetic equivalence. The earlier [five-read ternary example](https://github.com/eliottcassidy2000/math/blob/20297da04ea52bd87da75492bb2c4a9e660801e6/research/nemenyi-ternary-five-read-gain-all-noises.md) has a genuine fork register and a finite positive advantage at a different budget.

A useful intermediate test is whether a simple observation network with one loop and all ferromagnetic pair interactions can already give a positive three-read gain, or whether the obstruction extends beyond trees. The present witness uses a joint selection relation and neither solves that question nor changes the symmetric tree thresholds.
