# Critical discrepancy moment actually converges: curved-ballot crosswalk and integrated drift fence

2026-12-26. The [L44 discrepancy occupation law](https://github.com/eliottcassidy2000/each-problem/commit/bbc1f7904992e3f324c549765ea4564e1c5ccc86) and [all positive powers / quantile extension](https://github.com/eliottcassidy2000/each-problem/commit/90779489ed61ec13f785b88c1a8342b4541a208c) use an earlier thin-orbit logarithmic exponent about -0.98621. The stronger archived [symmetric curved checkpoints bound](https://github.com/eliottcassidy2000/math/blob/4c5b5d0302038f9c4da5270d52dd8899224d26ca/research/collatz-symmetric-curved-ballot-no-loglog-loss.md) has exponent -3/2. It therefore removes a genuine remaining critical convergence gap, not just a logarithmic factor in the record estimate.

Let H=H_2(log_3 2)=0.949955527188... . Reset the ordinary positive charter C at any actual state y, write x_j for its states and
```
D_j=k_j−j log_6 2, F_j=6^(-D_j), E_j=x_j F_j, G_j=F_j/y.
```
Here k_j counts odd inputs. All comparisons below refer to one pairwise distinct actual segment, or an infinite escaping positive orbit; no iid parity assumption on an individual integer is made.

## 1. Stronger root-uniform counting input

The symmetric curved proof gives O(L^H/(log L)^(3/2)) for visits in any translated interval of length L. Its finite distinct segment version holds with a uniform constant: discard the final k=floor(log_2 L) positions before making k-step comparisons, adding O(log L) to the recurrence, absorbed by the bound. For each exact first-hit time and odd count separately the endpoint lies in a translated interval with affine length L times the homogeneous contraction, plus O(L^log_2(3/2)); fixed-time injectivity holds on the same distinct segment. Exact odd-count cohorts and the barrier depending on distance to the nearer end give a summable contraction tariff over times, not a common k-fold endpoint multiplicity. Tilted survival in the first and reversed last thirds has probability O(k^-1/2) each for the logarithmically curved barriers; the middle adds O(k^-1/2), yielding the -3/2 exponent. See the cited proof for the induction and bounded curved-walk surviving first moment; no new Slater/Baker or source conjecture enters here.

A charter segment consists of a shortcut segment plus intermediate points 3u+1=2T(u) from odd shortcut steps. Count these extras below X by their distinct successors below X/2, plus at most one terminal point. Thus the same absolute bound (with enlarged constant) holds for the charter count
```
N(X) <= C X^H/(log X)^(3/2),  X>=16.
```
Dyadic shell summation of the reciprocal count proves 1<=E_j/y<=C' on every distinct segment, by the exact product over odd inputs (1+1/(3x)). On an escaping orbit E_j increases to E_infty<infinity, as already known; it is the sharper shell exponent that matters here.

## 2. Uniform critical moment, tail, and Mellin modulus

For s=H the homogeneous occupation is now **summable**, including at equality in the uniform exponent. Indeed 1/x_j<=G_j<=C'/x_j, and the count of states in [2^r,2^(r+1)) costs O(2^(rH)/(r+1)^(3/2)). Therefore
```
sum_(j in segment) G_j^H <= C_H,
sum_(j in segment, x_j>=M) G_j^H <= C_H / sqrt(log M),  M>=16.
```
All constants independent of seed y, length and origin. The earlier s>H theorem did not establish critical convergence. In the original normalization the right sides are multiplied by y^H. The all-powers charter telescope from the cited note, at s=H and with F_p->0 for nonrepeating infinite orbits, gives the exact relation
```
sum_j F_j^H
  = [(2^H−3^(−H))/(2^H−1)] sum_(j odd input) F_j^H
      − 1/(2^H−1).
```
Both sides are genuine finite quantities. In particular the weighted occupation at the critical exponent has no hidden boundary divergence even if an orbit's own abscissa of convergence equals H.

Let Z(s)=sum_j G_j^s for a finite segment or escaping orbit. For 0<eta<=1,
```
|Z(H+eta)−Z(H)| <= C sqrt(eta).
```
Proof: for x_j large G_j<=1 and |log G_j|<=log x_j+O(1), so the termwise difference is <=G_j^H min(1,eta(log x_j+O(1))). The dyadic shell bound multiplies (r+1)^(-3/2) by min(1,C eta(r+1)); split at r=1/eta. Both sums are O(sqrt eta). The bounded number of small states, even if G_j>1 there, contributes O(eta), since G_j is uniformly bounded above and below on those states. This is a uniform one-sided Holder modulus, not an assertion that the derivative exists at H or that the power is sharp.

More generally for any real 0<=q<1/2 the normalized critical weighted sum sum G_j^H (log(2+x_j))^q is uniformly finite, with tail O((log M)^(q−1/2)). Exactly at q=1/2 one may divide by (log log(16+x_j))^(1+epsilon) for every epsilon>0: the shell sum is then bounded by sum 1/[r (log r)^(1+epsilon)]. The unweighted q=1/2 sum is not resolved.

## 3. Lower drift at every quantile and on every chosen bank

Order distinct states of any segment increasingly as x_(1)<=...<=x_(p). Inverting N(X) gives, with an absolute c>0,
```
x_(r) >= c r^(1/H) (log(2r))^(3/(2H)).
```
For large r this follows by evaluating the count bound at a sufficiently small constant times the proposed right side, since its log is asymptotic to (log r)/H; reduce the constant for small r. On any prescribed bank J of r sites in the segment the same lower bound holds for its ordered states (they are distinct).

Using D_j=(log x_j−log E_j)/log6 with E_j<=C'y, and summing the order-statistic lower bound on any bank, one obtains
```
(1/r) sum_(j in J) D_j
 >= (1/H) log_6 r + (3/(2H)) log_6 log(2r) − log_6 y − O(1).
```
For the mean use sum log j = r log r−O(r), and sum log log(2j)=r log log(2r)−O(r), for example splitting the latter at sqrt(r). This is an integrated parity-clock obstruction for an arbitrary selected bank, not merely the record maximum of the entire prefix. In particular the (epsilon p)-quantile of D on a segment of length p is at least log_6[c_epsilon p^(1/H)(log p)^(3/(2H))/y]. The origin y cannot be dropped in a moving-window application.

For the full prefix, the sum of D_j is equivalently a triangular weighted sum of its parity bits:
```
sum_(j<p) D_j = sum_(i=0)^(p−2) (p−1−i)(1_[x_i odd]−log_6 2).
```
Thus on any infinite nonrepeating orbit the integrated parity discrepancy must exceed the corresponding seed-priced p log p and p log log p fences. This is another necessary restriction on L44 regime I, not a proof excluding regime I.

## 4. A weighted exception obstruction on the critical growth boundary

On an escaping fixed-origin orbit y>0, for a>0 put
```
Q_a(j)=j^(1/H)(log j)^(3/(2H))(log log j)^(-a).
```
For any fixed C0>0 and 0<epsilon<aH, the critical weighted moment at q=1/2 just proved implies
```
sum_(j large : x_j<=C0 Q_a(j))
  1/[j log j (log log j)^(1+epsilon−aH)] < infinity.
```
Indeed G_j^H>=x_j^-H, and the function x^-H (log x)^(1/2)/(log log x)^(1+epsilon) is eventually decreasing. Substitute the upper bound on x_j, and use log Q_a(j)~(log j)/H and log log Q_a(j)~log log j. The resulting lower bound on the summand is a constant times the displayed reciprocal. All x_j eventually exceed the monotonicity threshold because the orbit is distinct. The full unrestricted sum over all j diverges since 1+epsilon−aH<1. Thus staying forever below that critical growth scale is impossible, and even selected low sites must have finite weight on this divergent test series. Similarly growth bounded by C0 j^(1/H)(log j)^g forever is excluded for any g<3/(2H), by choosing a corresponding q<1/2 or the previous statement.

This is a necessary slow-growth exclusion. A faster escaping path remains possible under these bounds; no ordinary Collatz proof occurs.

## 5. One exact full-clock normalization at the same origin

The ordinary charter admits an additional useful shifted coordinate. Set V_j=(5x_j+1)F_j. At either kind of step V_(j+1)=V_j+F_j: if even, (5x_j/2+1)·2F_j=(5x_j+2)F_j; if odd, (5(3x_j+1)+1)·F_j/3=(5x_j+2)F_j. Thus also
```
V_p=(5y+1) product_(j<p)(1+1/(5x_j+1)).
```
Every step contributes the same type of positive reciprocal correction. This gives an all-clock product form of the earlier trapezoid-free occupation identity sum_(j<p)F_j=V_p−V_0, retaining the terminal F_p exactly. For an escaping orbit the product is finite by the actual thinness bound and tends to 5E_infty/(5y+1). It is not a separate multiplier bound on unmarked formal words.

## Provenance and archive lenses

- [Symmetric curved checkpoints](https://github.com/eliottcassidy2000/math/blob/4c5b5d0302038f9c4da5270d52dd8899224d26ca/research/collatz-symmetric-curved-ballot-no-loglog-loss.md) supplies the key stronger exponent; [old logarithmic ballot](https://github.com/eliottcassidy2000/math/blob/7b38a14cd16502c890e604edbd7fc6f373cb99cd/research/collatz-thin-orbit-logarithmic-ballot-improvement.md) does not imply critical summability by itself.
- [L44 full-clock telescope](https://github.com/eliottcassidy2000/each-problem/commit/bbc1f7904992e3f324c549765ea4564e1c5ccc86) and [all powers and moving quantiles](https://github.com/eliottcassidy2000/each-problem/commit/90779489ed61ec13f785b88c1a8342b4541a208c) supply the exact comparison and the older critical gap.
- [Bounded normalized carry](https://github.com/eliottcassidy2000/math/blob/4c5b5d0302038f9c4da5270d52dd8899224d26ca/research/collatz-thin-orbit-bounded-normalized-carry-and-record-drift.md), [translated interval carry taper](https://github.com/eliottcassidy2000/math/blob/2ff3263259fbb1de42df2688b7464ca3c7bd6ded/research/collatz-local-orbit-sparsity-and-height-tapered-carry.md), and [marked core clock](https://github.com/eliottcassidy2000/math/commit/f0c5331b89913b3ffce489129a32001b1d03ee48) distinguish actual origin, phase and chosen visits.

Neither the existence of a positive escaping orbit nor ordinary Collatz is resolved by these restrictions.
