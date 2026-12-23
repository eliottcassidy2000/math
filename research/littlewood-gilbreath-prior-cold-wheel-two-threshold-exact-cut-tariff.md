# Prior-prefix coldness causes exact wheel-dependent jumps in Gilbreath span read tariff

December 23, 2026. Answers part of the next question in the [unrestricted cold/hot cut theorem](https://github.com/eliottcassidy2000/math/commit/6c6d5bdd95f41cd1e56347f93b7e38b241470e56): what changes if all earlier leading apexes are already certified cold? The unrestricted assertion that arbitrarily large finite wheels never help is no longer true. There are two exact top-wheel regimes.

Let N>=3 positive integer half-gaps be x_1,...,x_N. Promise that every prefix of length 1 through N-1 has absolute-difference apex <=1; decide whether the last prefix does too. The residue of every input modulo W is given for free, and if parity is also supplied include it in W by taking the least common multiple. A report is the exact sum of one nonempty contiguous interval, each physical interval available once. With E erroneous and F announced erased reports let m=2E+F+1. All results below are worst-case uniform over the supplied residue values; this is a synthetic model, not a claim all tapes can occur as consecutive primes.

Set M=2^(N-2).

* If W>=M, the exact robust tariff is m (for m<=N, otherwise impossible).
* If M/2<=W<M, it is 2 for m=1 and 2m-1 for 2<=m<=N, otherwise impossible.
* If the TOTAL span is independently trusted, the tariffs in the two regimes are respectively zero and m (for the latter m<=N, otherwise impossible).

These apply equally to exact magnitude reconstruction of the last apex.

## 1. Sharp universal right-diagonal envelope

Write a right diagonal after prefix n as R_(n,j), j=0,...,n-1, starting with x_n. On append, R_(n,j+1)=|R_(n,j)-R_(n-1,j)|. If the new apex R_(n,n-1)<=1, reverse the inequalities:
```
R_(n,j) <= R_(n,j+1) + R_(n-1,j).
```
Induction gives R_(n,j)<=2^(n-1-j) at every cold prefix. The bound is simultaneous and sharp: the tape x_i=2^(i-1) has right diagonal (2^(n-1),...,2,1) at every stage. Thus every previous half-gap is <=M, and every one except the penultimate is <=M/2. This is a genuine absolute magnitude restraint, missing in the unrestricted cut witness which uses a freely scalable polynomial.

Given W>=M the residue labels determine all prior half-gaps uniquely (the positive interval 1..W is a complete residue system). Given M/2<=W<M they determine all except the last two. No independence assumption about the actual magnitudes is made.

## 2. One unresolved prefix vertex

At W>=M remove all reports lying entirely inside the known prefix. Each of the N distinct intervals ending at vertex N gives an independent reading of x_N after subtracting a known constant. Therefore any m such reports suffice by majority of exact candidates after erasures. A cold geometric tape and the tape obtained by increasing its last gap by W (or any positive multiple) have identical prior prefixes and labels, but different final cold/hot status. They differ exactly on intervals meeting that endpoint. So at least m reports are necessary, and no more than N are possible. Trusting the total determines x_N without extra queries.

## 3. Two unresolved prefix vertices

For M/2<=W<M contract prefix vertices 0,...,N-2 to A (their potentials are known); the other vertices are B=N-1 and C=N. Physical edges have parallel capacities AB<=N-1, AC<=N-1, BC<=1. After subtracting constants every report is a difference of the two remaining unknown prefix potentials. A nonconstant difference potential has a level-set cut, so its report distance is at least the edge-connectivity of this three-vertex multigraph.

Crucially *every cut has a cold/hot witness with all earlier prefixes cold and identical wheel residues*. In fact the three witnesses share a single cold tape, the geometric tape up through penultimate gap M and terminal gap 2M. The three hot versions are:
```
cut C:    (M,   2M+W)
cut B:    (M-W, 2M+W)
cut B,C:  (M-W, 2M)
```
Only the displayed last two gaps change; all earlier geometric gaps are identical. Positivity follows W<M. The penultimate gap M-W is itself cold, since its old right diagonal is (M/2,M/4,...,1), so each reflection successively halves the enclosing interval [0,M] until [0,1]. The smaller penultimate diagonal has total <=2M-1-W by the simultaneous envelope and its first entry M-W. A final gap >=2M then exceeds its total by >=W+1, so every fold simply subtracts the old diagonal entries and the apex is hot. The cold tape has final apex one. All changes preserve every residue, and when W is even also every parity. Their prefix potential differences are precisely the named cuts.

Hence the exact minimum inter-target report distance in the worst case over compatible supplied data is the minimum cut of the quotient graph. Unlike merely counting unknown variables, this proves necessity for even the nonlinear decision problem, with the full prior-prefix promise. Exact reconstruction is sufficient by standard distance decoding.

## 4. The exact three-vertex tariff

Write a,b,c for the AB,AC,BC multiplicities. Correction requires
```
a+b>=m; a+c>=m; b+c>=m.
```
For m=1, two edges (a tree) are necessary and sufficient. For m>=2, c=0 costs at least 2m; c=1 forces a,b>=m-1, and equality satisfies the remaining constraint. So 2m-1 is the exact optimum for 2<=m<=N. At m>N no bank can protect B or C's incident cut. For trusted total, C is also known; only B remains. The cut B witness above preserves total, and exactly N physical edges meet B (N-1 to A plus one BC). The tariff is m. In the first regime total solves everything as stated.

For actual primes the wheel modulus needed here can be very large (exponential in the full depth), and the residue labels are a powerful hypothesis. The point is a new exact transition at M=2^(N-2) in the cold-prefix model, not a proposal that finite-prime computations establish Gilbreath. Below M/2 more prefix vertices may be ambiguous; whether every cut remains realizable under prefix coldness is now a precise next question.

## Archived dictionary
* [Single-front collar recovery capacity](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-single-front-exact-full-recovery-capacity.md): known boundary constraints materially reduce an error-correcting budget; here the prefix-cold promise gives the explicit magnitude envelope instead of assuming a collar.
* [Exact exponential shared-wheel rate](https://github.com/eliottcassidy2000/math/blob/main/research/euclid-gilbreath-wheel-exponential-rate.md): the old scaled synthetic family needs enormous wheel dilation; the current promise makes such dilation impossible on prior inputs beyond their dyadic envelope.
* [Contracted free-span prism](https://github.com/eliottcassidy2000/math/blob/main/research/riemann-gilbreath-free-span-contracted-prism-optimum.md): identify physical prefix vertices only after their differences are actually known. Here the remaining two parallel-capacity cuts give a closed formula rather than a finite prism optimum.
