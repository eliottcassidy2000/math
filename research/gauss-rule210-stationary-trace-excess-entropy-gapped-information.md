# Rule210 stationary trace renewal: exact excess entropy and gapped information

22 December 2026. Follow Hardy's permanent-wall Pascal token geometry and Riemann's finite-depth stationary-law census. This is the stationary horizontal trace process of the directional inverse-stack experiment; it is distinct from arbitrary-entrance transient mixing and the impulse-center questions. It complements [the square-root worst-start upper bound](https://github.com/eliottcassidy2000/math/blob/812a5012bc1bc0f04658b1ddd715303a564b5b21/research/gauss-rule210-square-root-fair-mixing-three-read-barrier.md) and Hardy's independent logarithmic lower bound.

**Theorem.** Let X_i be the entire infinite direct-depth trace at horizontal position i for a bi-infinite fair highest row under the rise orientation. Then in bits:
- X_i is a Markov process of order at most two.
- H(X_1,...,X_w)=w+log₂3+4/3 for every w≥2.
- For two disjoint observed bands of any lengths at least two, with closest positions separated by d≥1 (d−1 unobserved positions), their mutual information I_d is
```
I_d = H_* − Σ_(a=0)^(d−1) π_a [3+h(p_(d−a))],
H_* = 3+h(1/3)=log₂3+7/3,
π_a = 2^(−ceil(a/2))/3,
p_l = (1−(−1/2)^(l−1))/3,
```
where h is binary entropy. In particular the entire neighboring-bank interface costs exactly log₂3+4/3 bits of shared information. The same formula applies to infinite past/future banks by monotone limiting.

Moreover
```
I_(d+2)=I_d/2 + J_d,
J_d=(1/3)[h(1/3)−h(p_(d+2))]+(1/6)[h(1/3)−h(p_(d+1))] >0,
I_d=C_(d mod2)·2^(−d/2) − 4^(−d)/(7 log 2) + O(8^(−d)).
```
The explicit positive constants are approximately C_even=4.196322435 and C_odd=4.198509003. Thus decay has a literal two-phase correction and a second signed term, not an independence approximation.

## 1. Stationary token parser

The direct rule is z_(i+1,t)=z_(i,t) XOR ((1−z_(i,t−2))*z_(i,t−1)). Parse the highest iid word into tokens 0 and 1b (b a fair binary follower), starting after a permanent zero; bi-infinite iid rows have infinitely many occurrences of 00 to the left. A second zero of 00 is always such a singleton in any consistent parser. The token geometry is directly invariant. A singleton 0 and head 1 never flip: if the preceding bit is a follower 1 it was preceded by a head 1, while if it is 0 the rise is also absent. The follower of a head is the only moving bit. For a chain of j consecutive 1b tokens after a singleton zero, complement follower bits to c_1,...,c_j. At every row c_i'=c_i XOR c_(i-1), c_0=1. Consequently the j-th vertical follower trace has Newton coefficient at order j equal to 1 and all above j zero, with first j coefficients exactly the j initial complemented follower bits in reverse order. It is nonconstant and uniquely recovers the named chain and its history. A head or singleton has constant trace 1 or 0 respectively. This establishes the infinite process directly, with no finite cutoff assumption.

Since tokens have lengths 1 and 2 each with probability 1/2 in token-count measure, at a typical spatial site the singleton zero Z, fixed head H, and moving follower F have probabilities 1/3 each. Conditional on a head or follower its chain index J=j has probability 2^(-j), j≥1; the known history consists of j−1 or j iid follower bits respectively. Thus conditional trace entropy for a follower is H(J)+EJ=4 bits, yielding H(X_i)=log₂3+4/3. The next trace has conditional entropy 1 after Z or F and 4 after H. Therefore H(X_i,X_(i+1))=log₂3+10/3, independently recovering Hardy's result.

## 2. Exact two-column state

Let A_i be the number of positions since the last singleton zero: Z gives A=0, the j-th head A=2j−1, the j-th follower A=2j. Let S_i=(A_i, B_i) where B_i lists the floor(A_i/2) previous/current follower bits in that chain. This state is known from either (X_(i−1),X_i) or (X_i,X_(i+1)): at a head the preceding follower gives its history, or the subsequent follower gives the history including one extra bit that is discarded; at Z and F the current trace suffices. Conversely S_i plus the next independent fair highest bit determines S_(i+1) and its trace. In particular the block entropy increases by exactly one bit per additional site after length two, since that top bit is recoverable from the next trace. This proves the stated order-two Markov and block entropy properties.

Age is itself a Markov chain: from an even age, next age is 0 or age+1 with probability1/2 each; from odd age it advances deterministically by1 (the new follower bit is still fair). Its stationary probabilities are π_a above (summing the geometric pairs). Conditional on age, all listed follower bits are uniform and independent. Conditional on even age, the singleton vs follower choice is equally likely, and follower entropy is 4, so H(S|even)=1+4/2=3. Conditional on odd age, entropy H(J)+E(J−1)=3. Thus H(S)=3+h(1/3)=H_*.

Each observed band of length≥2 contains its boundary S-state, and the Markov property separates all remaining left and right observations given these states. Their mutual information therefore equals I(S_0;S_d).

## 3. Gap formula by the last reset

If the final age a=A_d≥d, then no singleton reset occurred at positive positions before d. Its age and history reveal the entire initial state S_0: subtract d from the age and keep the appropriate initial prefix of follower bits. Conditional entropy is zero. If a<d, the last reset is at l=d−a≥1. From that reset the observed final state depends only on fresh post-reset bits; conditioning on it gives no further information about S_0 beyond the event S_l=Z. This follows by the Markov property, since the state at reset is a fixed singleton and the condition of no subsequent reset is expressed entirely in the subsequent trajectory.

To compute H(S_0|S_l=Z), note the two-state parity transition even→even or odd equiprobably, odd→even certainly. Its nontrivial eigenvalue is −1/2. The probability of odd initial age given Z at time l is
```
Pr(odd_0 | Z_l)= (1−(−1/2)^(l−1))/3 = p_l.
```
Within a parity class Z_l has no dependence on age or history: future reset probabilities depend only on parity. The conditional entropy is therefore 3+h(p_l), since both parity classes have entropy three. Averaging over the final age gives the exact displayed formula.

For the second-order recursion, write Δ_l=h(1/3)−h(p_l) and I_d=H_*Pr(A≥d)+Σ_(a<d)π_a Δ_(d−a). The exact relation π_(a+2)=π_a/2 gives I_(d+2)=I_d/2+π_0Δ_(d+2)+π_1Δ_(d+1). The weighted average (2/3)p_(d+2)+(1/3)p_(d+1)=1/3 ensures that the correction is positive by strict entropy concavity. Its linear term cancels; Taylor expansion at 1/3 with h''(1/3)=−9/(2 log2) gives
```
J_d = 4^(−d)/(16 log2) + O(8^(−d)).
```
Iterating the two-step equation shows 2^(d/2) I_d rises to a finite positive constant separately for even and odd d, as the correction is summable. The remaining rescaled tail is exactly Σ_(j≥0)2^(j+1) J_(d+2j), with leading coefficient 1/(7 log2) on 4^(-d). This proves the full asymptotic. Finite recurrence values:
```
d:     1          2          3          4          5          6
I_d:   2.918296   2.084963   1.481203   1.048271   .741998    .524490
```

## 4. Finite-depth precision

If only the first k vertical bits at each site are retained, the trace is already uniquely determined whenever the site is singleton/head or follower with J<k. The probability of the alternative is p=(1/3)2^(1−k). Its conditional trace entropy is H(J|J≥k)+E(J|J≥k)=2+(k+1). Therefore the omitted per-column entropy is bounded by h(p)+p(k+3)=O(k2^-k). For finite observed band lengths m,n the gap-law mutual information changes by at most (m+n) times this error. This follows from the chain rule and deterministic truncation. No hidden independence assumption is used.

Three fresh archive bridges: [Jordan bank frozen renewal pressure](https://github.com/eliottcassidy2000/math/commit/19dad06c649f93f8b7a480e4e8d25fae4dd1fd0e) retains labelled runs and gaps before counting; [Collatz parity optimal guesses versus mutual information](https://github.com/eliottcassidy2000/math/commit/1487c945e8c3ce7c1d181c41724ca7905a04a4b5) distinguishes identification from a genuinely sufficient register; [primewise cube entropy excess](https://github.com/eliottcassidy2000/math/commit/ecce4e9d53dd64f3eb1f885ddf7b589779f910de) shows why summing independent local budgets can overcharge shared structure. Here the exact shared register is the age and its Pascal follower bits, and the two-port entropy correction is computed from a labelled reset rather than guessed from decorrelation.

The stationary block law by itself gives no matching square-root lower bound for arbitrary physical entering states. Hardy's Schreier-chain transient approach is the correct separate target.
