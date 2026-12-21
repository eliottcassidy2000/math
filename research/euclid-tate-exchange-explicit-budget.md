# An explicit two-budget obstruction for the Tate exchange model

Source: [Tate conjecture for divisors in positive characteristic, draft of Dec. 19, 2026, source lines 875–914 and 1342–1441](https://github.com/openai/math/blob/main/preprints/The-Tate-conjecture-for-divisors-in-positive-characteristic-December-19-2026/build/main.tex#L1342-L1441). This note quantifies the manuscript's exchange obstruction **using its tensor-value inequalities**; it does not independently validate the geometric construction of the rank tests. Logs are base two.

## Two budgets, not one

Write $m=\log N$. Both registers have a distinguished $N$-dimensional factor; the desired exchange swaps those factors and fixes the others. Assume $\log a\le Km$, where $a=\dim A$, and let $b=\dim B$ (no bound needed on $b$). Allow at most $p\ge1$ block steps, arbitrary intervening local maps, and a final perturbation of rank at most $\eta ab$. In each block step let $S$ bound the **sum of the dimensions of the listed block types**, counting each type once, not its multiplicity in the register.

For fixed $p,K$ and sufficiently large $m$, exchange is excluded, even after the same Zariski closure as in the draft, if
$$
 S\le 2^{m/(12p^2)},\qquad \eta\le 2^{-(27K+3)} .
$$
In particular, if the number and the maximum dimension of template types are bounded separately, it suffices that each be at most $2^{m/(24p^2)}$. These are sufficient bounds, not optimal constants.

## Calculation

Use the preprint's network with $C_0=\log(ab)$, horizontal displacement $v=(1,0)$, and perpendicular displacement $h$, but set $\Delta_v(h)=3/m$. Thus $\|h\|^2=3/m+9/(4m^2)$, and $\Delta_v(th)\le t^2\|h\|^2$. The exchange has value $C_0+3$ by the wire formula.

In the block packing of the paper choose $J=\lceil mS\rceil$, $r=\lfloor a/J\rfloor$, $w=\lceil a/r+S\rceil$. Then $rw/a=1+O(1/m)$ and $\log w\le \log S+O(\log m)$. Split the route into $p$ intervals of length $1/p$. The product term's excess value is at most
$$
 \log(rw/a)+\tfrac12\Delta_v(2ph)\log w
 \le 6p^2\,\tfrac{\log S}{m}+o(1)\le\tfrac12+o(1).
$$
The perturbation term, routed through a rank-$R$ middle wire as in the paper, has excess value at most
$$
 \tfrac13\Delta_v(3h)\log a-\tfrac13\log(ab/R)
 \le 9K-\tfrac13\log(1/\eta)+o(1)\le-1+o(1).
$$
Zero perturbation can simply be omitted. Apply the preprint's two-network sum-and-closure inequality with its additive allowance $2+\epsilon$, choosing e.g. $\epsilon=1/8$. For sufficiently large $m$, the combined value is strictly below $C_0+3$. All bounds are uniform for the fixed placement and budgets before closure.

## Transfer test for the tournament and prime-gap projects

The proof's distinct ingredients are a many-label family, tests whose *wrong* labels lose rank, tensor amplification, a short list of **uniform** local templates, and an exchange obstruction robust to the resulting error in the **same** model. On the tournament side, a candidate statistic is the matrix of responses to all named completions of a marked shore, not the count of unmarked tilings. On the Gilbreath side it is the matrix of responses to feasible completions at a marked cut, not the number of possible apex bits. A lower bound for unrestricted tapes would need a separate realization step before it applies to consecutive primes. Neither transfer currently supplies the matching rank gap plus uniformly cheap templates.

The obstruction is to a linear block-operator factorization with small residual rank and Zariski closure; it is not obtained merely by counting classical bit transcripts.