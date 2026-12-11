# Erdős #25: The activated prime-power group threshold is above average Haar occupancy

**PROVED restricted natural-density theorem.** The [prime-row bound](erdos25_prime_row_activated_exponential_bound_erdos_20261211.md) required a hit in every group and a uniform group vacancy. Instead it suffices to demand a fixed fraction of groups strictly above their **average** Haar occupancy, even if some groups are full. The witnesses can be prime powers with arbitrary residue labels. The unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) is open.

## Claim

Fix \(s\ge1\) and constants \(0\le q<\alpha\le1\). In a bank of rules \(C_m=[a_m]_m\), with distinct moduli and arbitrary finite activation \(T_m\ge m\), give \(n\) groups by specifying allowed residue subsets modulo prime powers. A prime may occur in all groups and at arbitrarily many depths. Instead assume **at each \(p\)-adic residue**, the number of groups with a passing test at that prime is at most \(s\). Each group event \(G_i\) is the OR of its allowed prime-power tests, with Haar occupancy \(q_i=\mu(G_i)\). Assume:

- \(\bar q=n^{-1}\sum_i q_i\le q\).
- For every rule, in at least \(\alpha n\) groups there is an allowed witness of modulus \(p^a\mid m\) whose residue test \(a_m\bmod p^a\) passes.

Then the activated union of this bank has at most \(C X e^{-cn}\) hits through any \(X\ge1\), where \(C,c>0\) depend only on \(q,\alpha,s\). No upper bound on the size of each group, its phase list, or its prime-power depths is needed.

Consequently for a sequence of finite banks with common \(q,\alpha,s\) and \(\sum_j e^{-c n_j}<\infty\), the whole union has natural and logarithmic density equal to the Haar width of the unactivated rules. The same holds for infinite banks already finitely approximable in upper natural density individually. Overlap of primes **across** banks is unrestricted.

## 1. Activation and sample averaging

Let \(\Delta=\alpha-q>0\), \(\epsilon=\Delta/4\) and \(Y=X^{s/(\epsilon n)}\). For an activated hit \(x\le X\), pick one passing witness in every required group. The passing tests of a prime at this integer can witness at most \(s\) groups, even though the prime may occur in all groups. For each underlying prime retain the highest chosen depth on that prime. The product of these highest prime powers divides \(m\) and is \(\le X\). Thus fewer than \(\epsilon n/s\) distinct primes can have highest chosen power greater than \(Y\). A prime can serve at most \(s\) groups, so the set \(G_i^{\le Y}\) of tests with witness modulus \(\le Y\) hits at least \((\alpha-\epsilon)n\) groups at \(x\). This argument uses divisibility of the **activating modulus**, not of \(x\), so it also works for residues other than zero. Additionally any activated hit entails \(X\ge(\lceil\alpha n/s\rceil+1)!\) by the distinct witnessing primes.

If \(S\) is a uniform \(k\)-subset of the groups, for \(t>0\) Jensen's inequality at an activated hit gives
\[
 \mathbb E_S\exp\left(t\sum_{i\in S}\mathbf1_{G_i^{\le Y}}(x)\right)
 \ge \exp(t k(\alpha-\epsilon)).
\]
We bound the corresponding empirical expectation by making each sampled group a nonnegative, fixed-degree sieve.

## 2. Fixed-degree positive majorants, including full groups

Put \(\eta=\Delta/8\). For groups with \(q_i>1-\eta\), replace the exponential \(e^{t\mathbf1_{G_i^{\le Y}}}\) by \(e^t\). This inflates the effective average occupancy by at most \(\eta\). For each other group, combine all surviving tests of a given prime into one Boolean predicate \(z_{i,p}\) modulo its highest retained power, at most \(Y\). These predicates within the group are independent under Haar, with total expectation at most \(L_0=-\log\eta\): the miss probability is a product and is at least \(1-q_i\ge\eta\).

For a light group, let \(P_i\) be the odd order-\(D\) Bonferroni upper polynomial for the OR of the \(z_{i,p}\), and put \(W_i=1+(e^t-1)P_i\); use \(W_i=e^t\) for heavy groups. Each \(W_i\) is nonnegative and dominates the required exponential. For a light group with \(v\) successful prime predicates, \(P_i=\mathbf1_{v>0}+\binom{v-1}{D}\) for \(v>0\), and is zero otherwise. Consequently the excess of \(W_i^s\) over \(e^{st\mathbf1_{v>0}}\) is zero for \(v\le D\) and is bounded by \(C_{s,t}2^{sv}\) otherwise. Its expectation is at most
\[
 C_{s,t}2^{-D}\mathbb E 2^{(s+1)v}
 \le C_{s,t}2^{-D}\exp\bigl(L_0(2^{s+1}-1)\bigr).
\]
For fixed \(t\), choose odd \(D\) so this is at most \(\eta(e^{st}-1)\). Write \(\widetilde q_i=q_i\) for light groups and \(\widetilde q_i=1\) for heavy groups. We have
\[
 \mathbb E W_i^s\le1+(e^{st}-1)(\widetilde q_i+\eta),\qquad
 \frac1n\sum_i\widetilde q_i\le q+\eta.
\]

For any sampled set we still have
\[
 \mathbb E\prod_{i\in S}W_i\le\prod_{i\in S}(\mathbb E W_i^s)^{1/s},
\]
**even though one prime may appear in every factor.** Each \(W_i\) is increasing in its individual prime indicators. For the one-coordinate inequality freeze all other coordinates and normalize each factor to be \(1\) at its local indicator zero. Write \(b_i\ge1\) for its value at one and \(p_i\) for the marginal probability of one. This normalization is valid here since the factors are positive. Define \(a_i=b_i^s-1\), and sort the groups by decreasing \(p_i a_i\).

Each outcome has at most \(s\) active groups. Place them, in sorted order, in slots \(1,\ldots,s\), padding empty slots by the factor one. Ordinary Hölder over the \(s\) slot factors bounds the joint mean by
\[
 \prod_{r=1}^{s}(1+\ell_r)^{1/s},
 \qquad \ell_r=\sum_i a_i\,\Pr(i\text{ is in slot }r).
\]
The slot loads, after sorting and padding by zeros, majorize the vector \((p_i a_i)_i\): any active group among the first \(k\) in the fixed order is placed in the first \(k\) slots, and the total loads agree. Thus concavity of \(\log(1+x)\) gives \(\prod_r(1+\ell_r)\le\prod_i(1+p_i a_i)\), proving the desired one-coordinate bound. The resulting conditional \(s\)-norm of each factor is still increasing in all its other group indicators. Inducting over the finite retained prime set proves the product inequality. At \(s=1\), the same comparison reduces to the simple fact that disjoint marks contribute only constant and linear terms, whereas the product of the marginal means has nonnegative additional terms.
 The average of a product of \(k\) distinct nonnegative entries is at most the \(k\)-th power of their arithmetic mean (Maclaurin's inequality, or pairwise equalization at fixed sum). Concavity of \(u^{1/s}\) therefore bounds the Haar sample mean by
\[
 \left(1+(e^{st}-1)(q+2\eta)\right)^{k/s}.
\]
In particular no assumption about a uniform vacancy in individual full or nearly full groups is needed.

## 3. Uniform integer error

Choose \(k=\lfloor\epsilon n/(8Ds)\rfloor\). For each fixed sample the expanded product \(\prod W_i\) has at most \((D+1)^kY^{Dk}\) monomials counted with multiplicity, with coefficients bounded by a constant to the \(k\)-th power depending only on \(t\). A monomial requires tests on at most \(Dk\) primes. On a shared prime, intersect the residue conditions at the **largest** depth appearing in the product; its modulus is still at most \(Y\), not the product of the depths. Thus the monomial is a union of at most \(Y^{Dk}\) residues of one CRT modulus, so its normalized integer count differs from its Haar expectation by at most \(Y^{Dk}/X\) at integer \(X\). Summing absolute errors gives \(C_t^k(D+1)^k X^{-3/4}\), since \(Y^{2Dk}\le X^{1/4}\). This bound is uniform over the sample before averaging.

Divide by the contribution per hit from section 1. For all sufficiently small fixed \(t>0\) the Haar ratio
\[
 \exp(-t(\alpha-\epsilon))\left(1+(e^{st}-1)(q+2\eta)\right)^{1/s}
\]
is strictly less than one: its log derivative at zero is \(q+2\eta-\alpha+\epsilon=-\Delta/2\). Fix such \(t\) before \(D\). The resulting main term decays exponentially in \(n\) because \(k\) is a positive fixed fraction of \(n\) up to rounding. The integer error also decays exponentially after this normalization: if any bank hit occurs, \(X\ge(\lceil\alpha n/s\rceil+1)!\). Absorb small \(n\), and floor \(X\) if real. Sum over bank tails, approximate the finitely many retained banks by actual finite rules, and take increasing prefixes to prove the density conclusion.

## 4. Arbitrary prime reuse really is new

Take \(2n\) distinct primes all greater than \(4n\). For each group \(i=1,\ldots,n\), allow residue \(i\) at **every** prime. At a fixed residue each prime can witness at most one group, so \(s=1\); each group has Haar occupancy \(<1/2\) by the union bound. For every \(n\)-subset of the pool, assign its increasing primes to the rows \(1,\ldots,n\) in that order and use the resulting one CRT rule. Moduli are distinct and each rule certifies all groups. In the earlier all-groups theorem, a group would have to meet every \(n\)-subset and hence use at least \(n+1\) primes from this pool, no matter how the groups or their phases are chosen. Under an occurrence cap \(s_0\) per prime that gives fewer than \(2s_0\) groups. The present theorem uses \(n\) with residue cap one. The disjoint-mark calculation and this example were also obtained in an independent companion analysis; the slot proof extends the calculation to any fixed collision cap.

## 5. Strict excess over average cannot just be dropped

Take \(n\) even. For each group choose a finite disjoint bank of primes, all \(>n^3\), stopping **just before** its partial product \(\prod(1-1/p)\) first drops below \(1/2\). Prime reciprocal divergence makes this possible and gives \(q_i=1/2-O(n^{-3})\) with \(q_i\le1/2\) (using a non-strict crossing gives the same estimates). Use zero marks. Let the finite rule bank consist of every product selecting one prime from each of any \(n/2\) groups. The moduli are distinct because the prime groups are disjoint. Thus \(\alpha=q=1/2\) meets the two hypotheses other than strict excess. Its Haar union occurs when at least \(n/2\) groups hit. The independent occupancy law is within \(O(n^{-2})\) in total variation of fair coins by coupling each coordinate, so the Haar tail stays bounded below. Finite admissible activation does not change the limiting density of these finite banks. Thus a uniform exponential estimate at the equality threshold is false even with disjoint groups and centered phases.

The still-open structural question is whether difficult CRT banks have a suitable fractional family of marked groups, or can be reduced to ones with a positive occupancy surplus. The hypothesis is not inferred from small Haar union alone.

## Finite exact checks

A deterministic 32-bit integer stream (seed 441293) tested 2,025 finite probability laws with positive integral atom weights, at most 13 labelled groups, collision caps 1–5, and integral factors 1–9. Cross multiplication after raising the conditional inequality to the collision cap verified all cases, with 1,917 strict inequalities. There were 1,559 cases where more groups had positive marginals than the cap; all 15,472 slot-majorization prefix inequalities checked exactly. These are independent finite checks, not assumptions in the proof.
