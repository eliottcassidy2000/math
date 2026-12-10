# Four clustered six-unit defect profiles fail at 289 Gewirtz switches

**Status:** conditional on the Moore-57 Gewirtz family-exchange matching-bank model. At 289 switches, every two-high profile is impossible, and so is $(2,2,2)$ with three degree-16 highs. This is not an exclusion of all 289 boards or of the regular 280 case.

Use the notation and [weighted remote witness](moore57_gewirtz_no_286_switches_remote_witness_20261210.md): $H$ is the high induced graph, $e$ its edge count, $a$ the high degree-defect vector of total mass 6, $b_y$ the number of high neighbors of a low vertex, $t_y$ their summed defect, and $\ell_y$ the low–low defect row sum. Set $s=\frac12\sum_y\ell_y$. Any $y$ with $\ell_y>0$ has no remote neighbors and obeys
$$
3\ell_y\le 2k-10-b_y+3t_y-\sum_{h\in N_H(y)}d_h.
$$
Use $S=\sum b_y=10k+18-2e$, $q_*=(6-3\|a\|^2)/2+a\cdot d+s\ge0$, and $C=\sum_y\binom{b_y}{2}=k(k-1)-2e+3q_*-\sum_i\binom{d_i}{2}$.

## Two highs: the singleton slots cannot pay for the off-diagonal inventory

The $(3,3)$ profile was excluded in the preceding note. For the other two profiles let $C$ be the number of common low neighbors of the two highs. The heavier high has $10+3a_h-e-C$ singleton low neighbors, and $C\le10+3a_g-e$ from the lighter high. Singletons at the lighter high cannot carry low–low defect in either case.

* For $(5,1)$ a heavier singleton carries at most two low-defect units. A common low neighbor carries at most three when $e=0$ and two when $e=1$. Therefore $2s\le50+C\le63$ at $e=0$, and $2s\le48$ at $e=1$. Yet $q_*=-36+6e+s\ge0$ needs $s\ge36$ or $30$, respectively.
* For $(4,2)$ the heavier singletons carry at most one unit, and the common rows at most three when $e=0$ or two when $e=1$. At $e=1$ this gives $2s\le21+C\le36$, whereas $q_*=-27+6e+s\ge0$ needs $s\ge21$. At $e=0$ it gives $2s\le22+2C\le54$, so $s=27$ is the only possibility. Then $q_*=0$ and the high-pair identity says $C=2$, whereas saturation of the defect budget required $C=16$.

## Three highs with equal double defects: the last singleton budget has the wrong parity

For $(2,2,2)$, $t_y=2b_y$, so singletons never carry low–low defect. Write $J_H=\sum_i\binom{d_i}{2}$. The inventories become
$$
S=48-2e,\qquad q_*=-15+4e+s,\qquad C=-39+10e-J_H+3s.
$$
The endpoint cap is $3\ell_y\le -4+5b_y-\sum_{h\in N_H(y)}d_h$.

* At $e=1$ the caps for $b_y=2,3$ are $1,3$. Then $C\ge2s$ gives $s\ge29$, but $2s\le S=46$.
* At $e=2$ the caps are $1,2$ (the high path has degrees $1,2,1$). Thus $C\ge2s$ gives $s\ge20$, but $2s\le 2S/3$ gives $s\le14$.
* At $e=3$ only triples can be endpoints, each carrying at most one unit. Hence $C\ge6s$ contradicts $C=-12+3s$.

It remains that $H$ is independent. The caps for $b=2,3$ are respectively 2 and 3, giving $C\ge s$ and hence $s\ge20$. A positive endpoint with $b=2,\ell=2$ has $t=4$ and $w=2$, so the sum of its common-neighbor counts over the highs is exactly $2(3-2)+3\cdot2=8$. All eight low neighbors are nonremote, and each contributes at least one to that sum. They must therefore all be singleton rows. But the total number of singleton rows is at most $S-2s=48-2s$, since $\ell_y\le b_y$ for every row and singletons have $\ell_y=0$. For $s\ge21$ this is at most six, so there are no $b=2,\ell=2$ endpoints; then $C\ge2s$ forces $s\ge39$, impossible from $2s\le48$.

Thus $s=20$, and the inventories give $C=21$. There must be an endpoint with $b=2,\ell=2$, since otherwise again $C\ge2s$. Its eight singleton neighbors consume the entire slack $S-2s=8$. All other nonzero incidence rows therefore satisfy $\ell_y=b_y$. Let $u_2,u_3$ count the double and triple rows. Then
$$
2u_2+3u_3=40,\qquad u_2+3u_3=21.
$$
They imply $3u_3=2$, a contradiction.

The surviving profiles have to use at least three high rows and cannot concentrate evenly on exactly three. The regular 280 graph and the five remaining six-unit profiles, as well as the non-Gewirtz actions, remain outside this argument.
