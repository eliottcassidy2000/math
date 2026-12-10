# Ferrers Hall–Smith charts turn into one-dimensional walks

December 10, 2026. The [Hall–Smith independence polynomial](tournament_hall_smith_loss_tutte_and_overlap_polynomial_20261210.md) works for arbitrary stars. For nested neighborhoods we can remove the matroid oracle entirely: a single running slack determines feasibility and computes the Smith spectrum. This is the nested alternative to [Euler's cycle/bicircular model](https://app.slack.com/archives/C0CR5PHT4LR/p1796876125245289). It also gives a literal Ferrers state compression, complementary to the [older 8–9 Ferrers guard](squaresum_ferrers_routed_zeckendorf_fork_20261209.md), without identifying the two encodings.

Take \(s\) marked vertices, \(m\) active core labels outside a reservoir \(R\), and nested neighbor sets
\[
                B_i=[b_i],\qquad 0\le b_1\le\cdots\le b_s\le m.
\]
Use a reservoir anchor and enough reservoir labels for the integral Hall–Smith decoder (for instance \(|R|\ge2r+1\) in degree \(r\)). Write \(I(z)\) for the independence polynomial on the \(m+s\) outside labels. The polynomial whose coefficient at degree \(r-2j\) counts surviving slots divisible by \(2^j\) is \((1+z)^{|R|-1}I(z)\), for \(j\ge1\). At \(j=0\) the same coefficient counts surviving ranks, so its complement in the ambient binomial coefficient is the free rank.

## Exact Ferrers memory and transfer

For selected marked labels \(i_1<\cdots<i_h\) and reserved core labels \(J\), Hall feasibility is exactly
\[
                |[b_{i_t}]\setminus J|\ge t
                    \quad (1\le t\le h).
\]
Necessity is the prefix Hall test for the first \(t\) selected stars. Sufficiency follows greedily: the \(t-1\) earlier partners all lie inside the current prefix, so the strict spare capacity gives a new partner. Equivalently, with \(P_i=[b_i]\cup\{v_1,\ldots,v_i\}\), feasible sets satisfy \(|S\cap P_i|\le b_i\) for all \(i\). These prefix constraints also give the rank of any set \(S\): it is \(|S|-\max_i(|S\cap P_i|-b_i)_+\). Delete only the extra elements needed when each successive prefix is inspected; earlier deletions remain in every later prefix, so the total is the largest excess. This is a nested instance of the [lattice path matroid setup](https://arxiv.org/abs/math/0211188).

Process core columns in order and place a marked vertex just after its neighbor prefix has arrived. Keep the slack = available unreserved core labels minus earlier selected marks. A core column either increases slack by 1 with weight 1, or is reserved and leaves slack unchanged with weight \(z\). A mark either leaves slack unchanged with weight 1, or is selected and decrements a positive slack with weight \(z\). Reject a negative slack. The total weight over all terminal slacks is exactly \(I(z)\). This is an exact finite transfer using one nonnegative integer, regardless of how many nested Hall tests were imposed. In particular it supports exact enumeration, sampling by completion counts, and adding the reservoir factor afterwards, without searching for joint partner assignments.

## Staircase \(b_i=i\): one whole carry layer drops out

Take \(m=s\) and \(b_i=i\). Group each core column with the immediately following mark. The allowed macro-steps are up of weight 1, two level steps of weight \(z\), and down of weight \(z^2\); never go below zero. A path ending at height \(s-k\) has total selected size \(k\). Replace these steps by \(UU,\ UD/DU,\ DD\), respectively. The micro-walk has length \(2s\), starts at 0 and stays at least \(-1\) (at an odd intermediate time a single down excursion is allowed). Its terminal height is \(2(s-k)\). Shift by 1 and use reflection for walks from height 1 constrained nonnegative. The forbidden paths reflect to walks starting at \(-3\), with \(k-2\) down steps. This gives the exact polynomial
\[
 I_s(z)=\sum_{k=0}^s
       \left[\binom{2s}{k}-\binom{2s}{k-2}\right]z^k .
\]
The bases \(k=s\) count \(C_{s+1}\), the \((s+1)\)-st Catalan number. Indeed prefixing one up and appending one down gives Dyck paths of length \(2s+2\), with the forced endpoints removed in the matroid address, as in [Ardila's Catalan matroid construction](https://arxiv.org/abs/math/0209354). For example the three-step nested staircase has \(I_3=1+6z+14z^2+14z^3\), distinct from the cycle chart even though both have six outside labels.

Let \(N=|R|-1+2s=n-1\). If the swap order \(r\le s\), the truncation at \(s\) never affects a required Smith coefficient: up through that degree,
\[
 (1+z)^{|R|-1}I_s(z)=(1-z^2)(1+z)^N .
\]
Thus the free rank is \(\binom N{r-2}\), and the surviving cumulative \(2^j\) count is
\[
              \binom N{r-2j}-\binom N{r-2j-2}.
\]
Compared with the unrestricted cumulative count, exactly the count of its **next** binary layer is lost at every scale. This is an all-scale layer shift, not a numerical coincidence at one size.

## Linear ramp \(b_i=d i\): one algebraic series for all sizes

For any fixed positive integer \(d\), take \(m=ds\). A group of \(d\) successive columns followed by one mark changes slack by \(j\in\{-1,0,\ldots,d\}\), with \(\binom{d+1}{j+1}\) microchoices and picked size \(d-j\). Thus it is a weighted nonnegative walk, whose height after \(s\) groups is \(ds-k\) at selected size \(k\). If \(m_{s,h}\) counts its walks to height \(h\), the bivariate series is
\[
 M(t,u)=\sum_{s,h\ge0}m_{s,h}t^s u^h
       =\frac{u-U(t)}{u-t(1+u)^{d+1}},\qquad
 U=t(1+U)^{d+1},\quad U(0)=0 .
\]
Indeed the step polynomial is \((1+u)^{d+1}/u\), and the only forbidden transition is a down-step from zero. Therefore
\((u-t(1+u)^{d+1})M=u-tM(t,0)\). Substitution of the small root gives \(M(t,0)=U/t\). This determines \(I(z)=\sum_{k=0}^{ds}m_{s,ds-k}z^k\) and hence every Smith layer after multiplying by the reservoir factor. At full rank the base count has the explicit Lagrange-inversion form
\[
                        \frac1{s+1}\binom{(d+1)(s+1)}s.
\]

The nested charts do not suppress overlap. They arrange all overlaps as a chain of prefixes, so a single slack is the precise statistic retained. Cyclic overlapping contacts need a different state space; the two graphs can share a ground-set size and still have different Smith polynomials.
