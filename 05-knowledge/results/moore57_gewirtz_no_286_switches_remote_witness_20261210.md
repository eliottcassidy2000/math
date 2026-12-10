# The 286-switch Gewirtz case is impossible in all defect profiles

**Status:** a conditional obstruction in the [Moore-57 Gewirtz family-exchange matching-bank case](heraclitus_moore57_gewirtz_switch_degree_defect_20261210.md). The switch graph has either 280 edges (the strongly regular equality case) or **at least 289**. At 289 the degree profile with two degree-19 rows and all other rows degree 10 is also impossible. Neither this case split nor the inequalities below disprove the existence of a degree-57 Moore graph.

Use the existing nonnegative integer matrix $Z=(B^2+2B-8I-2J)/3$ and degree defect $a$, with $Z\mathbf1=12a+Ba$ and $[B,Z]=2(\mathbf1a^T-a\mathbf1^T)$. Let $H$ be the high-vertex subgraph on $k$ vertices, $d_i$ its degrees, $e$ its edge count, and $A=\sum_i a_i$. Call the other vertices low. Write $D$ for their principal block of $Z$, $s=\sum_{x<y}D_{xy}$, and $Q$ for the high block. For a low vertex $y$ use
$$
b_y=\#N_H(y),\qquad t_y=\sum_{h\in N_H(y)}a_h,\qquad
\ell_y=(D\mathbf1)_y,\qquad w_y=\sum_{h\ \mathrm{high}}Z_{yh}.
$$
The low row sum gives $w_y+\ell_y=t_y$.

## Weighted remote witness

A remote low vertex $x$ with $b_x=0$ has the entire defect row zero. Its commutator equation against high column $h$ gives $\sum_{y\sim x}Z_{yh}=2a_h$. Also $(B^2)_{xh}=2$ since $x,h$ are nonadjacent and $Z_{xh}=0$. Sum the first identity over $h$ and the second with weights $a_h$: this gives $\sum_{y\sim x}w_y=\sum_{y\sim x}t_y=2A$. Thus all neighbors of $x$ have $\ell_y=0$. In particular a positive low-defect endpoint $y$ has **no remote neighbors**.

At such an endpoint, each of its $10-b_y$ low neighbors sees at least one high vertex. In addition, its high neighbors contribute $\sum_{h\in N_H(y)}d_h$ to $\sum_{h\ \mathrm{high}}(B^2)_{yh}$. The defect equation gives that sum exactly as $2(k-b_y)+3w_y$. Therefore
$$
\boxed{\quad3\ell_y\le 2k-10-b_y+3t_y-\sum_{h\in N_H(y)}d_h\quad(\ell_y>0).\quad}
$$
We also use the two inventory identities
$$
S:=\sum_y b_y=10k+3A-2e,\qquad
q_*:=\sum_{i<j}Q_{ij}=\tfrac12(A-3\|a\|^2)+a\cdot d+s.
$$
For the second identity, the total high-to-low defect is $\sum_y(t_y-\ell_y)=10A+3\|a\|^2-a\cdot d-2s$; subtract this and the diagonal from the sum of the high rows. Counting high-pair common low neighbors gives
$$
C:=\sum_y\binom{b_y}{2}=k(k-1)-2e+3q_*-\sum_i\binom{d_i}{2}.
$$

## Rule out all four-unit profiles

At 286 edges $A=4$. The sole-support case was [already impossible](heraclitus_moore57_gewirtz_switch_degree_defect_20261210.md).

**Two highs, $(3,1)$ or $(2,2)$.** The boxed inequality forbids positive endpoints with $b_y=1$, since even the larger defect contributes at most 3. With $b_y=2$, it gives $3\ell_y\le4-2e$. If $e=1$, then $s=0$, contradicting $q_*=-13+4e+s$ or $-10+4e+s$. If $e=0$, every positive endpoint has $b_y=2,\ell_y=1$. Then $4s\le S=32$, but $q_*\ge0$ gives $s\ge10$.

**Three highs, $(2,1,1)$.** A positive endpoint must see the double-defect vertex. It has $\ell_y=1$ and either $b_y=2$ with both seen highs isolated in $H$, or $b_y=3$ with $e\le1$. Also $q_*=-7+a\cdot d+s$ and $C=-15-2e+3a\cdot d+3s-\sum_i\binom{d_i}{2}$.
- If $e=0$, the $2s$ positive endpoints each have $b_y\ge2$, so $4s\le42$ and $C\ge2s$. However $C=-15+3s$ forces $s\ge15$.
- If $e=1$, there cannot be two isolated highs, so every endpoint has $b_y=3$. Then $C\ge6s$, impossible since $a\cdot d\le3$ gives $C\le-8+3s$.
- If $e=2$, no positive endpoint is possible, and $a\cdot d\le6$ gives $q_*<0$.
- If $e=3$, again $s=0$, and $a\cdot d=8$ gives $C=0$. The high triangle then has exactly one common neighbor per edge and none outside $H$, contradicting the required common-neighbor count divisible by 3 on edges.

**Four highs, $(1,1,1,1)$.** The clean singleton test in the [rank-free low-defect proof](https://github.com/eliottcassidy2000/math/commit/9b96ba64) gives $s>0$ for four unit defects. The boxed inequality reduces to $3\ell_y\le -2+2b_y-\sum_{h\in N_H(y)}d_h$. Endpoints have $b_y\ge3$. If $e\ge2$, a three-high neighbor set has degree sum at least $e$, and a four-high set has degree sum $2e$; either case forbids a positive endpoint. Thus $e\le1$.
- If $e=0$, endpoints with $b_y=3$ have $\ell_y\le1$, and those with $b_y=4$ have $\ell_y\le2$. In both cases they contribute at least $3\ell_y$ to $C$. This gives $C\ge6s$, but the inventory gives $C=3s$.
- If $e=1$, all endpoints have $\ell_y=1$ and still $C\ge6s$. Now $C=4+3s$, forcing $s\le1$, while $q_*=s-2\ge0$ forces $s\ge2$.

This excludes every four-unit profile. Together with the [283-switch obstruction](https://github.com/eliottcassidy2000/math/commit/9534c82d) and divisibility of the edge-count increments by three, it gives the claimed gap.

## One six-unit profile also fails

For $(a_h,a_g)=(3,3)$ at 289 edges, $q_*=-24+6e+s$, $S=38-2e$. Again every positive endpoint has $b_y=2$, now with $3\ell_y\le10-2e$.
- If $e=1$, then $s\ge18$, and the endpoint bound $\ell_y\le2$ with $S=36$ gives $s\le18$. At equality $C=3(s-18)=0$, contradicting the existence of positive endpoints seeing both highs.
- If $e=0$, then $\ell_y\le3$ gives $s\le28$, while $C=3s-70\ge2s/3$ would require $s\ge30$.

The proof only uses local switch-graph constraints, so the unresolved regular 280 board and the larger six-unit cases still need other matching-bank information.
