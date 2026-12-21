# Random prescribed excursion signs: typical log height, mean dominated by two extreme words

Extends [Euler's prescribed-sign height inequalities](https://github.com/eliottcassidy2000/math/blob/089c4726de10dd27b3eeb252278eec37ff93cae2/research/euler-gilbreath-excursion-prescribed-sign-height.md) and [the two free-sign residue constants](https://github.com/eliottcassidy2000/math/blob/ed22c19dd7be36601deb7ce2b3d4c677c16c3f1d/research/gilbreath-excursion-marked-height-two-residue-asymptotic-constants.md). In the actual growing excursion wheel, the full sign-register height distribution has a simple probabilistic answer. Most marked profiles have only a subexponential excess over square-root scale, yet essentially the entire mean height comes from exactly two sign profiles.

Let Q_r be the product of the n=n(r) unforced odd primes through 6r+2. These are all of order r and n~(14/3)r/log r by the prime number theorem. Independently assign each prime uniformly to the smaller factor bank U (A) or larger factor bank V (B), so UV=Q. These names are ordered factors A<B, not necessarily U<V. Let m(U,V) be the minimum feasible marked height after removing P, i.e.
```
A=Ua, B=Vb, 0<A<B<5A/3, A+B≡0 mod4,
gcd(a,V)=gcd(b,U)=1.
```

## 1. Much shorter coprime gaps on this particular wheel

For every W|Q, and every residue class modulo4, any n+1 consecutive members of the class contain an integer coprime to W, for sufficiently large r. Indeed all primes dividing W exceed n (they are ≥ about 4r/3 while n=O(r/log r)); in an arithmetic progression modulo4 of n+1 terms each such prime hits at most one term. There are at most n primes. Thus one can replace the general exponential inclusion-exclusion bound G(W) by a **uniform O(n) gap** throughout this wheel.

By Euler's factor-ratio boundary proof, whenever V/U≫n,
```
m=(2/5)V+O(nU);
```
whenever U/V≫n,
```
m=(1/2)U+O(nV).
```
The constants in the error estimates are absolute. More explicitly the first uses B=V and the first congruence-class coprime multiple A just above 3V/5; the second uses A=U and B just above U. The interval lengths 4(n+2) suffice and the strict ratio bounds follow once the bank ratio is large.

There is also a uniform upper bound m≤6 max(U,V) even when signs cannot be swapped. If V≥U, use multiplier powers of 2 on U to obtain R=V/(2^k U)∈[1,2), then use the 1-or-3 multiplier trick from the earlier construction to obtain 1<R'<5/3 with b∈{1,3}; scale both factors by four. If U>V, take B/A=2^k V/U∈(1,2); if ≥5/3 use an extra factor2 on B and factor3 on A, bringing the ratio into (1,5/3); again scale both by four. All multipliers are powers of2 times at most3, hence unit at every prime of Q. This bound also follows directly from the fixed-sign construction. The equal U=V case only arises Q=1, irrelevant asymptotically.

## 2. Typical marked height: half-normal law

Put
```
S=log(V/U)=Σ_(p|Q) ε_p log p,
σ²=Σ_(p|Q) (log p)² ~ (14/3)r log r.
```
The ε_p are independent symmetric signs. Since each log p is O(log r) and σ≈sqrt(r log r), the Lindeberg central limit theorem gives S/σ⇒Z, standard normal. Also the probability that |S|≤2log n tends to zero: the normalized interval shrinks to the atom-free point zero. Thus almost every profile is sufficiently uneven for the two boundary formulas above, with relative error o(1).

Since max(U,V)=sqrt(Q) exp(|S|/2), it follows that
```
2(log m−(1/2)log Q)/σ  ⇒ |Z|.
m/max(U,V) ⇒ (1/2)δ_(2/5)+(1/2)δ_(1/2).
```
The sign of S selects the limiting coefficient; in the Gaussian limit it is independent of |S|. Multiplying by P merely translates log height by log P. The free-sign optimum from the previous theorem is of order P sqrt(Q), whereas almost every marked profile is larger by an unbounded factor exp(Θ_p(sqrt(r log r))) (the normalized positive log excess has a nondegenerate half-normal law). Thus most profiles remain at square-root product scale to leading logarithmic order, but not at its sharp constant.

## 3. Exact leading positive moments; mean comes from the two uniform signs

For any fixed real α>0,
```
E[m^α] ~ ((2/5)^α+(1/2)^α) · ∏_(p|Q) (1+p^α)/2.
```
Here the product means one factor (1+p^α)/2 per prime.

Proof. Split profiles by max/min≤n² and its complement. On the balanced event, m≤6n sqrt(Q); its contribution to any fixed positive moment is at most (6n)^α Q^(α/2). On the complement the two boundary formulas hold with relative error O(1/n). By symmetry of the sign profiles, E[V^α 1_(V>U)] and E[U^α 1_(U>V)] are both asymptotic to E[U^α]=∏(1+p^α)/2, because the opposite-orientation contribution is ≤Q^(α/2), and the balanced contribution is negligible compared with this product. Indeed that product is ≥Q^α/2^n while Q^(α/2)/2^n grows exponentially in n log r. This gives the stated formula.

For α≥1, ∑_(p|Q) p^(−α)=O(1/log r)→0. Consequently
```
E[m] ~ (9/10) Q/2^n,
E[m²] ~ (41/100) Q²/2^n.
```
The two uniform sign profiles (all primes assigned to A, or all assigned to B) have probabilities 2^(−n) each and heights asymptotic to Q/2 and 2Q/5. Their contributions alone equal the displayed first and second moments asymptotically. **All other 2^n−2 sign profiles together contribute a vanishing fraction of the mean**, despite comprising almost the entire probability space. In particular the coefficient of variation is asymptotic to (sqrt41/9)·2^(n/2).

The tilted α-moment measure makes the mechanism more explicit: weighting by U^α makes independent choices biased toward U with probability p^α/(1+p^α). At α≥1 the chance of any minority prime tends to zero by the union bound. For α<1 minority factors need not vanish, but their fraction tends to zero.

## 4. Finite sanity check

At r=5, the previous exact first-product census has seven unforced primes, so 128 possible prescribed sign profiles. The mean is already strongly dominated by the all-equal profiles. Larger r amplify this separation; no sampling assumption about actual primes is being made: only the uniform choices of the *local sign register* are random.

Historical connections: the old p²qr atom-vs-squarefree Ferrers decomposition makes the product U,V exact, the arithmetic tensor marked gluing keeps the local sign bits instead of discarding them when taking a determinant, and the earlier rare-hub phenomenon (mean dominated by a tiny exceptional part of a distribution) is here an exact arithmetic height moment law. The free-sign vs fixed-sign distinction is crucial for the absolute-shtuka-style comparison question: a cheap optimal lift does not price a typical marked lift, and a mean over all possible signs is much worse still.
