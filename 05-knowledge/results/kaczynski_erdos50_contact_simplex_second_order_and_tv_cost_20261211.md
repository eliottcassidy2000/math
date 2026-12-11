# Second-order contact coefficients and the cost of ignoring the simplex tilt

[Euler's large-contact coefficient](https://app.slack.com/archives/C0CR5PHT4LR/p1796995801241199) has a uniform next term. For 0<s≤1,
```
 C_k(k−s) = e^s s^k/(k!)² · [1+(s²−s)/k
                       +(s−2s²+s³+s⁴/2)/k²+O(k^(−3))].
```
At s=1 the first correction is zero and the next is 1/(2k²). Thus the fixed-m balance point between m and m+1 contacts satisfies
```
 log(−u_*) = [1−2 log(m+1)+1/(2(m+1)²)+O(m^(−3))]/m .
```
The marked coefficient law is close to uniform on the deficit simplex, but the total variation cost of replacing it by uniform is precisely s/(e k)+O(k^(−3/2)), uniformly on the same s range. The dominant tilt is in the *unused slack*, not the relative distribution of the k deficits.

Let (X_0,...,X_k) be uniform on the unit simplex with sum one; X_0 is the slack, d_i=sX_i for i≥1. The packet factor multiplying its volume is ∏(1−d_i)^(-1). Uniformly in s, the contribution where a d_i>1/2 is exponentially small: only one may exceed 1/2, the product of the remaining factors is bounded, and the marginal density (1−X_i)^(k−1) absorbs the pole of (1−sX_i)^(-1), even for s=1. Elsewhere, write its log as s+A+B+R, with
```
 A=−sX_0+(s²/2) Σ_(i≥1) X_i²,
 B=(s³/3) Σ_(i≥1) X_i³,
 |R|≤C Σ_(i≥1) X_i⁴.
```
The Dirichlet identity E ∏ X_i^(r_i)=(∏ r_i!) k!/(k+Σr_i)! for integer powers gives uniform bounds E|A|³=O(k^(−3)), E|AB|=O(k^(−3)), E|R|=O(k^(−3)). It also gives
```
 E A = (−s+s²)/k + (s−3s²)/k² + O(k^(−3)),
 E B = 2s³/k² + O(k^(−3)),
 (1/2) E A² = (s²−s³+s⁴/2)/k² + O(k^(−3)).
```
The exponential remainder is controlled by these moments (the log tilt is bounded on the truncated region). Summing proves the second coefficient, then the balance formula.

For total variation, after division by the expected weight, its density minus one is −s(X_0−E X_0) up to O(k^(−3/2)) in L¹. Indeed the centered square sum has L² size O(k^(−3/2)), and all remaining exponential or normalization remainders are O(k^(−2)) in L¹. If a=1/(k+1), then X_0 is Beta(1,k) and E|X_0−a|=2(1−a)^(k+1)/(k+1), by integrating its survival function above its mean. Half the mean absolute density discrepancy is the asserted TV. This is a coefficient/conditional mark calculation for the late independent tail and does not by itself imply a rate for the full totient discrepancy.
