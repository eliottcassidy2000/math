# At budget two the phase parity bit preserves optimal guesses, not full information

December 10, 2026. [Euler's parity compression](https://app.slack.com/archives/C0CR5PHT4LR/p1796884840220099) preserves the full-split total-variation advantage of a one-lift Collatz swap. At budget two it also preserves exact optimal **multiclass** guessing from one draw, but not the full posterior or mutual information. **Correction:** at budgets three and above parity does not preserve TV or the optimal guess; see the [exact correction](collatz_lift_swap_parity_failure_and_exact_compression_gap_20261210.md). This makes precise two different senses in which one bit can or cannot retain the lost register.

Use the single swap of positions \(1,L+1\) from the [closed mixed-budget table](collatz_lift_swap_exact_mixed_budget_tv_and_optimal_split_20261210.md), choose \(b<a\) odd positions uniformly from all \(2L\), and observe the endpoint and a deterministic compression of the red-count split. For any uniform prior on \(M_0\ge2\) distinct surviving starting classes, the exact Bayes probability of identifying the start from one draw of endpoint and full split is
\[
 \boxed{\displaystyle
  \frac1{M_0}+\frac12\,\mathrm{TV}_{\rm joint}(b).}
\]
At budget two the parity bit gives precisely the same value. For higher budgets, replace the full-split TV by the smaller compressed TV when reading parity. Forgetting the split altogether gives \(1/M_0\). The \( \mathrm{TV}_{\rm joint}(b)\) here is the common pairwise distance computed in the linked mixed-budget table, not the distance from the stationary measure.

## The endpoint channel has one exceptional lift per word

Modulo \(3^b\), each surviving two-letter word determines one coarse address. For any fixed split or bucket of splits, the output row at starting residue \(x\) is, in that coarse class, a constant background across all lifts plus an exceptional count at the word's lift translated by \(3^b x\). Indeed the unswapped transfer is start-independent on the full clocks and is invariant under translation by \(3^b\): every word has linear part \(3^b\), so start-independence forces that invariance. The signed word defect adds one atom per coarse word address. Aggregating splits sums the constant backgrounds and sums the coefficients of the exceptional atom. Other coarse classes have no defect.

Write \(B\) for the constant raw count at an address lift and \(d\) for its exceptional increment (which can be negative). Distinct words occupy distinct coarse classes. When the prior contains \(M_0\) distinct starts, exactly \(M_0\) of the lifts are exceptional for one candidate each; all other lifts are neutral. Relative to random guessing, the optimal success contribution from that coarse class and bucket is \((d_+-d/M_0)/Z\), where \(Z=\binom{2L}{b}\). To see this, maximize the raw likelihood at each observed endpoint, average with the uniform prior, and subtract the mass of the class divided by \(M_0\). For \(d>0\) each exceptional observation has one strictly preferred candidate; for \(d<0\) one is disfavored and any of the other candidates attains the background. The correction consumes no mass overall because the signed coefficients sum to zero. Thus total gain is \(\sum d_+/Z\), exactly half the pairwise TV from the disjoint-support word identity.

At budget two, pooling splits of the same parity does not cancel any exceptional coefficients: the degree-two coefficients are in the ratio \(1:-2:1\). Hence at that budget parity preserves this multiclass Bayes gain as well as TV. The adjacent-split obstruction still holds at larger budgets, but parity itself fails: same-parity cancellations at longer words cannot be ignored.

## Why the posterior is not preserved: a 36-step witness

At \(a=3,b=2\) there are three surviving starting classes, \(Z=\binom{36}{2}=630\), and only two exceptional coarse addresses, \(5,7\bmod9\). The raw background and increments for the three splits are:

| red count | \(B_5\) | \(d_5\) | \(B_7\) | \(d_7\) |
|---:|---:|---:|---:|---:|
| 0 | 8 | \(-1\) | 7 | \(+1\) |
| 1 | 16 | \(+2\) | 19 | \(-2\) |
| 2 | 10 | \(-1\) | 6 | \(+1\) |

These six pairs can be reproduced by the following direct two-position loop, with no random simulation:
~~~python
from itertools import combinations
L=18
red=(set(range(L))-{1})|{L+1}
counts=[[0]*27 for _ in range(3)]
for i,j in combinations(range(2*L),2):
    r=int(i in red)+int(j in red)
    counts[r][(3*pow(2,i,27)+pow(2,j,27))%27]+=1
assert [(row[14],row[5]-row[14],row[16],row[7]-row[16])
        for row in counts]==[(8,-1,7,1),(16,2,19,-2),(10,-1,6,1)]
~~~

At endpoint 7, the two even splits have respective posteriors \((8,7,7)/22\) and \((7,6,6)/19\) on starts \(0,1,2\bmod3\). Both choose the same most likely start, but the posteriors are different. The odd split gives the third posterior \((17,19,19)/55\), also with positive probability. Consequently no one-bit encoding of the split can preserve the full posterior even if the encoder is allowed to depend on this observed endpoint: it would need to distinguish three different posterior laws there. Strict concavity of entropy shows that parity loses mutual information.

For an exact numerical version, with all \(m\) surviving classes uniform define the per-address contribution in bits times \(Z\) by
\[
 J_m(B,d)=(B+d)\log_2\frac{m(B+d)}{mB+d}
                +(m-1)B\log_2\frac{mB}{mB+d}.
\]
This is obtained by inserting the \(m\) conditional probabilities, one exceptional and the rest equal, into the definition of mutual information. Summing the table with \(m=3\) gives about \(0.0007517901\) bits for the full split. Pool the two even rows before applying \(J_m\); parity gives about \(0.0007481577\) bits. Both nevertheless give exactly the same one-draw Bayes success, \(1/3+4/630\), from the first theorem. The numerical values here describe this finite symbolic channel, not a sample or a statement about deterministic Collatz descent.
