# The exact cheapest linear ruler for a fixed-weight staircase

2026-12-23. Rotation 177, pure ordered subset geometry. Motivated by the general question of how much integer height a comparison requires, but not a claim about proof complexity or cryptographic applications.

Take all k-subsets of [n], in colex order: A precedes B iff the largest member of their symmetric difference lies in B. We want a single integer-valued linear statistic sum_{i in A} w_i that is strictly increasing in this order. Normalize w_1=0.

The unique minimum-height ruler (minimizing max w_i-min w_i) is as follows. For j=2,...,n, set
r=min(k,n-k,floor(j/2)),
w_j=1+sum_{i=j-r}^{j-1} w_i - sum_{i=1}^{r-1} w_i.
It simultaneously minimizes every adjacent gap. In particular:
k=1: w_j=j-1;
k=2 (and n-k>=2): w_j=F_{j+1}-1 with F_1=F_2=1.
Fixed r0=min(k,n-k)>=2: once j>=2r0 the ruler satisfies a shifted r0-bonacci recurrence, so its asymptotic growth for fixed r0 is Theta(lambda^j), with lambda>1 the positive root of lambda^r0=lambda^(r0-1)+...+1.

Proof. For any two same-weight subsets with largest changed coordinate j, let r be the number of sites on each side of their symmetric difference. Necessarily r<=min(k,n-k,floor(j/2)). The comparison with smallest possible B-score minus A-score uses B minus A={1,...,r-1,j} and A minus B={j-r,...,j-1}. These sites are disjoint, and the common k-r sites can be chosen outside their union because n-2r>=k-r. Every admissible ruler has strictly ascending w_i by comparing two subsets differing by just one site. Thus the necessary and sufficient inequality for this pair, hence all pairs with that j,r, is
w_j >= 1+sum_{i=j-r}^{j-1}w_i-sum_{i=1}^{r-1}w_i.
The right-hand side increases with r whenever it is feasible, since the increment is w_{j-r-1}-w_r>=0. So only the largest feasible r matters.

Write g_j=w_j-w_{j-1}. Then the last inequality reads
g_j>=1+sum_{i=1}^{r-1}(w_{j-r+i-1}-w_i).
Every difference on the right is a sum of earlier adjacent gaps with nonnegative integer coefficients. Consequently choosing each gap minimally in increasing j minimizes all gaps simultaneously and uniquely minimizes their total, the height. This proves the recurrence, rather than merely exhibiting an encoding.

For r0=2, w_1,w_2,w_3=0,1,2 and the subsequent recurrence is w_j=w_{j-1}+w_{j-2}+1, so w_j+1=F_{j+1}. For general fixed r0 after the ramp, write L=sum_{i=1}^{r0-1}w_i-1. Subtract the constant L/(r0-1) from the sequence to turn its recurrence into the homogeneous r0-step Fibonacci recurrence. The resulting sequence eventually has r0 positive consecutive entries (since g_j>=1). Its positive primitive companion matrix then yields the stated Perron growth.

This is sharp specifically for preserving every colex comparison, not merely separating subset sums. At a central layer the minimal initial ruler is 0,1,2,4,7,13,24,46,88,172,337,667,1321,2629. At n=14,k=2, height=609; at k=7, height=2629. All 32,738 fixed-weight subsets over n=2..14 and 1<=k<n were enumerated in increasing binary-mask order, checking strict increase.

## Connections
- Fermat's weighted staircase partition enumeration: https://app.slack.com/archives/C0CR5PHT4LR/p1798001299724229 — both proofs convert extreme same-weight sums into linear inequalities in nonnegative adjacent gaps; here the strongest layer gives a unique optimal ruler.
- Fixed-weight complementary-pair polynomial basis: https://github.com/eliottcassidy2000/math/commit/71dac8369f72266170ddd2788d99a78bccf669ce . Identical slice, different task: polynomial degree versus integer comparison height.
- Fixed-rank Ferrers affine frontier: https://github.com/eliottcassidy2000/math/commit/5473aae66f87d8bf0c8f5d0d7e103b97b5ae8e37 . The pairwise difference uses two complementary staircase patches.
- Terminal reserve in odd-cycle model: https://github.com/eliottcassidy2000/math/commit/17027193ad42e6b2f2b3c7293439294aaf84396e . The reserve achieves unordered coverage; the present theorem quantifies the extra price of requiring preservation of the named ordering.

The k=2 Fibonacci specialization makes a literal Zeckendorf-style ruler emerge from the two-chosen-site requirement, not merely shared numerals. The theorem is about the colex order itself and makes no assertion of hardness for general comparisons.
