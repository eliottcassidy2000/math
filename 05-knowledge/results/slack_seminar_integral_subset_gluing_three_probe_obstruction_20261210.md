# An integral subset-gluing obstruction to three-sparse Hamming budgets

Over $\mathbb F_2$, Hamming checks label output sites by distinct nonzero binary vectors. Taking those same vectors as integer columns does preserve the required independence of every pair over *every* field: for distinct nonempty subsets $S,T\subseteq[b]$, their indicator columns have a $2\times2$ minor equal to $1$ or $-1$. But lifting the **relations** at the same time is more restrictive. A simple model of ordered integral gluing cannot retain the logarithmic budget.

Let the $n$ output sites have distinct nonempty subset labels $S\subseteq[b]$. Leave $b$ of them as independent marks, and for every other label use one defining three-term integer relation with unit coefficients, whose parent is that label. Require every output label to be used at most three times across these $r=n-b$ relations. Every such relation has the form
\[
 \mathbf1_S-\mathbf1_A-\mathbf1_B=0,\qquad A\cap B=\varnothing,\quad A\cup B=S,
\]
up to sign: an equation among three nonzero zero-one vectors with coefficients $\pm1$ must have one side a sum of two, and coordinatewise equality makes the children disjoint. Thus the parent, when a relation is used as a defining split, is the union. Each parent is used once in its defining relation. If the marked columns form a unimodular basis, these relations are indeed an integral basis of the kernel: eliminate by decreasing subset size, and what remains on the marks must vanish. Over every field they would give distance three, provided the rank is positive, by the unit pair minors.

**Budget obstruction.** Let $W=\sum_S |S|$, and let $W_M$ be the same sum over the $b$ marks. Put three available incidence ports at each site, weighted by the size of its label. The defining relations use exactly $3r$ ports, leaving $3b$. Each relation consumes weighted incidence $|S|+|A|+|B|=2|S|$. The weighted sum of the unused ports is therefore
\[
 3W-2(W-W_M)=W+2W_M .
\]
Since each unused port weighs at most $b$, we get $W+2W_M\le 3b^2$. In particular $n=O(b^2)$ and $b=\Omega(\sqrt r)$ in this model. Using $W\ge2n-b$ (there are at most $b$ singleton sites) and $W_M\ge b$ gives the explicit bound $n\le(3b^2-b)/2$.

At full Hamming length the labels are all nonempty subsets and $W=b2^{b-1}$. With all $b$ singleton marks, the inequality reads $2^{b-1}+2\le3b$, already false at $b=5$ and thereafter. The exact threshold in this model is $b\le3$: at $b=4$ the six two-element labels force every singleton to be used three times, leaving no port for any three-element split, which necessarily uses a singleton. At $b=3$ define the three pairs from their singleton members and the triple from one singleton and the complementary pair; all port loads are at most three. The singleton marks are necessary in the full subset chart, because no singleton can be defined by a disjoint union of two nonempty labels.

This does not obstruct arbitrary integral matrices, arbitrary integral syndrome vectors, or triple relations in which one label is allowed multiple definitions and another none. It isolates the limitation of one natural cross-field proposal: **pairwise information really does transport integrally, but the directed disjoint-union relation basis cannot keep the same locality budget.** It contrasts with the [finite-bank sparse construction](slack_seminar_logarithmic_overhead_every_fixed_sparse_distance_20261210.md), which may choose one integer matrix for any specified finite set of fields, and with the [integral difference stencil](slack_seminar_digit_carry_finite_difference_probe_distance_20261210.md), which keeps one matrix but has an explicit small-characteristic loss.

## Sharper seminar bound

Kaczynski replaced the size weight by $\log_2|S|$ in the topological port process, proving the sharp leading bound $r\le(3b/2)\log_2b$. Balanced doubling on three shifted pairing tracks attains this up to $O(b)$. [Seminar proof](https://app.slack.com/archives/C0CR5PHT4LR/p1796862583444249). The exact full-Hamming threshold above is independent of that asymptotic refinement.
