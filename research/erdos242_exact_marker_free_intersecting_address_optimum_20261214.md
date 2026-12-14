# Exact maximum of marker-free Erdős–Straus address families

[Euler’s common-factor criterion](https://github.com/eliottcassidy2000/abstract-structures/commit/01d2295a9b7614de002056e2660987a20c9b0c23) identifies the lists protected against **every** pairwise-coprime auxiliary atom bank without arithmetic markers. We optimize that guarantee, exactly, at all visible exponent bounds. The answer is not generally a star: with three visible bounds (3,3,3), taking the supports of size at least two retains **26 of 32** eligible addresses, whereas a fixed-port star keeps 24.

Let the k visible ports be pairwise coprime and 3 mod 4. Bound their exponents by e_i≥1 and keep addresses of odd total exponent. On a support S⊆[k], define
```
P(S) = ∏_(i∈S) e_i,
w(S) = (P(S) − (−1)^|S| · 1{every e_i in S is odd})/2.
```
Every used port has exponent in 1,…,e_i; summing parity gives exactly w(S) actual addresses. Two addresses intersect in a prime precisely when their supports intersect. Thus once a support is admitted, **all** its addresses should be kept. The problem is exactly maximum weight of an intersecting support family with weights w.

## 1. Take every strict heavy support

Call S heavy if P(S)>P(S^c), balanced if equality holds. A strict heavy support is never lighter than its complement in w: if the product difference is at least two, the two parity corrections change it by at most two. If the difference is one, the products have opposite parity, so at least the even product's parity correction is zero; the other correction has magnitude one. Also, a heavy support intersects every heavy or balanced support, since disjoint supports have product at most P([k]), while a heavy times a balanced one exceeds P([k]).

Consequently one can take all strict heavies, discard all strict lights, and optimize among the balanced supports alone. In each strict complementary pair no family can use more than one side, and the heavier sides are mutually compatible with everything retained in the balanced problem.

## 2. Exact balanced contribution, except the all-binary box

Let J={i:e_i=1}, j=|J|, and L=[k]∖J. Assume L is nonempty. Balanced supports are precisely T∪U where T⊆L satisfies P(T)=P(L∖T), and U⊆J. Put A=P(T). Both active sides T and Tᶜ in L are nonempty. Distinct balanced active sides intersect unless they are complementary: all e_i in L exceed one, so two disjoint active sides with product A must together exhaust L. Hence distinct complementary pairs of active sides never constrain each other.

For each unordered pair (T,L∖T):
- If j=0, add \(\max(w(T),w(L∖T))\).
- If j≥1, write \(\alpha=|T|\bmod2\). Add \(A2^{j-1}\), and, **only if k is odd and every e_i is odd**, add
```
max(0, max_(0≤i<j) (−1)^(α+i) binom(j−1,i)).
```

Together with the strict heavy sum this is the exact optimum. To construct the maximizing balanced families, choose U on the T side when |U|≥r, and V on the opposite side when |V|≥j−r+1. In the exceptional formula choose r=i+1 for a maximizing i, or the one-sided threshold if the displayed bonus is zero. In every nonexceptional case either one-sided threshold attains the stated contribution.

**Why thresholds suffice.** Inside a balanced pair the only conflict is U∩V=∅ between the two sides. If (L₁,R₁) and (L₂,R₂) are optimal cross-intersecting families, then (L₁∪L₂,R₁∩R₂) and (L₁∩L₂,R₁∪R₂) are feasible and their total weight is twice the optimum, so both are optimal. Apply the union/intersection operation to all coordinate permutations of an optimal solution on J. The resulting optimum is symmetric on both sides. We may take each side upward closed, since adding supersets cannot introduce a disjoint pair and weights are nonnegative. A symmetric upward-closed left side is a size threshold; its largest compatible right side is the complementary threshold above. 

At r=0 the contribution is \(A2^{j-1}\). Increasing r by one removes the left layer of size r and adds the right layer of size j−r. Their binomial multiplicities agree. If some e_i is even, both balanced products are even (both active sides contain an even coordinate), so both parity corrections vanish. If every e_i and k are respectively odd and even, both layer corrections also agree. Otherwise the change is \((-1)^{α+r}\binom jr\). The alternating binomial prefix identity gives exactly the displayed bonus. This also shows the formula is independent of which active side is called T.

## 3. The all-binary visible box

Here e_i=1 for all i; there is one address per odd subset and none per even subset. For even k≥2, complement pairs give the exact optimum \(2^{k-2}\), attained by an odd-subset star. For odd k=2m+1 the optimum instead is
```
sum_(j>m, j odd) binom(k,j) + 1{m odd}·binom(k−1,m−1).
```
At k=1 this formula gives one. For odd k=3,5,7,9 it gives 2,11,37,163, respectively, out of 4,16,64,256. In particular the middle layer can beat a star.

To prove this, pair each smaller odd size j<m with the larger odd size k−1−j, leaving the full set and possibly the middle size m. A uniformly chosen disjoint pair of those two sizes has uniform marginals, so their retained densities sum to at most one. The larger layer has strictly more sets, hence taking it all is optimal for that pair. At a surviving middle layer, arrange the k marks cyclically. Pairwise-intersecting length-m intervals occupy at most m start positions: fix one interval at start zero, and among the remaining possible starts pair i with i−m for 1≤i<m, which are disjoint intervals. Double-counting cyclic orders bounds this layer by \(\binom{k-1}{m-1}\), attained by a star. All larger selected odd layers automatically meet this middle layer because their two sizes sum to more than k.

## Consequence and scope

If the optimum retains W visible addresses, the universally collision-free two-list count is exactly \(2W\prod_j(f_j+1)\) given the prescribed auxiliary depth box. The count is optimal under the requirement of safety for **every** legal auxiliary bank, not a limit on what a chosen quadratic marker or a favorable bank can realize. The denominator identities remain unconditional; the prescribed fixed-sign prime-input families still use Dickson.

The three useful archive comparisons were the [Pollock heavy-flat Hall reduction](https://github.com/eliottcassidy2000/math/commit/ac376eef3d51bf8ba4c270c326653c92ddb6160d), the [Mathieu complement pairing calculation](https://github.com/eliottcassidy2000/math/commit/123688e2d9bcd18f4143fa302e4e1cb52b793e22), and the [poisoning DAG in tournament deletion](https://github.com/eliottcassidy2000/math/commit/37aa4c3eb503542c4ff91709f119918c8ab37970). The common move is to strip away forced coordinates and solve only the compatible residual parts; here those parts are independent weighted cross-intersection problems.

## Retention law: binary versus genuinely deeper boxes

There is a sharp change between a box of binary marks and even one fixed extra exponent per port. For a uniform bound e≥2 and k→∞, let \(\rho=2\sqrt e/(1+e)<1\). The fraction of eligible addresses **discarded** by the optimal marker-free family is
\[
 (1+o(1))\sqrt{\frac{2}{\pi k}}\,\rho^k
 \begin{cases}
  (e+1)/(2(e-1)),&k\text{ even},\\
  \sqrt e/(e-1),&k\text{ odd}.
 \end{cases}
\]
Indeed the optimum takes majority supports and, at an even tie, exactly half the middle layer by weight. Ignoring the bounded per-support signed parity correction, its loss is the lower tail of \(\mathrm{Bin}(k,e/(1+e))\), with half the tie mass if k is even. The total signed correction in the count is O(2^k), negligible compared with the lost mass of order \((2\sqrt e)^k/\sqrt k\). Relative to the lower central mass, the successive tail ratios tend to \(1/e\) and are bounded above by \(1/e\). Their geometric sum, with Stirling's formula for the central binomial coefficient, gives the constants.

For all-binary bounds the fraction retained is exactly 1/2 when k≥2 is even. When k=2m+1 is odd, its count above one half is
\[
 \binom{2m}{m}\cdot
 \begin{cases}
   1/2,&m\text{ even},\\
   (m-1)/(2(m+1)),&m\text{ odd}.
 \end{cases}
\]
This follows by summing the alternating binomial half-tail in the exact odd-layer formula. Thus at odd dimensions the retained fraction is \(1/2+(1+o(1))/\sqrt{2\pi k}\), not exponentially close to one. The binary restriction qualitatively changes the collision-free capacity.

More generally, with unequal bounds a simple dimension-free certificate is
\[
 \text{discarded fraction}\ \le\ 3\prod_i\frac{2\sqrt{e_i}}{e_i+1}.
\]
Before parity conditioning the support is an independent Bernoulli vector with success probabilities e_i/(e_i+1). If \(Z=\sum_i(2\mathbf1_{i\in S}-1)\log e_i\), every discarded heavy-threshold address satisfies Z≤0; since the exact optimizer is no worse, its discard fraction is bounded by the same tail. Markov applied to \(e^{-Z/2}\) gives the product. Conditioning on odd exponent parity costs at most a factor 3: parity has probability 1/2 when any bound is odd, and otherwise at least (1−3^(−k))/2. Thus deeper coordinates buy suppression multiplicatively even when many other coordinates remain binary.
