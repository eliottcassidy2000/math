# Sharp coefficient for mixed cycle / distance-four tensors

Extend the [sharp identical-factor result](slack_seminar_tensor_probe_sharp_log_boundary_20261210.md) to Shannon's mixed model. Fix $a\ge0$, $b\ge1$, and $m=a+b$. Use $a$ binary distance-two factors and $b$ binary distance-four factors, keeping the full rectangular output. At input rank $r$, the optimal overhead in this model is
\[
(1+o(1))\,m^{a/m}r^{1-1/m}(\log_2 r)^{b/m}.
\]
The factors can be dense in the lower bound. The matching upper bound has per-output arity and minimum distance both $2^a4^b$.

For example, with one cycle and one distance-four factor, the constant in the distance-eight overhead is $\sqrt{2}$, not just some unspecified constant multiplying $\sqrt{r\log_2 r}$. The genuine unequal-side balance is by fractional redundancy, rather than equal side length.

**Lower bound.** Let $K=\prod_i k_i$ be the full available rank, $N=\prod_i(k_i+c_i)$ the output count. Each redundancy $c_i\ge1$, and for the distance-four factors $c_i\ge\log_2 k_i$ by distinct nonzero check columns. By the upper bound we can assume $K\sim r$ and $N/K-1=O(r^{-1/m}(\log r)^{b/m})$. Each $k_i$ is consequently at least a constant times $r^{1/m}(\log r)^{-b/m}$, since $1/k_i\le N/K-1$. Using their product to bound each side from above gives $\log_2 k_i=(1/m+o(1))\log_2 r$. Hence AM–GM yields
\[
N-r\ge N-K\ge K\sum_i c_i/k_i
\ge mK^{1-1/m}\left(\prod_i c_i\right)^{1/m}
\ge(1-o(1))m^{a/m}r^{1-1/m}(\log_2 r)^{b/m}.
\]

**Upper bound and rounding.** Let $w_i=1$ for a cycle side and $w_i=(\log_2 r)/m$ for a distance-four side, and put $Q=(r/\prod_i w_i)^{1/m}$. Take $k_i$ to be integers within 1 of $Qw_i$ except for one distance-four side. On that final side take the ceiling of $r$ divided by the product of the chosen sides. Every rank still satisfies $k_i\sim Qw_i$, but this order of rounding ensures $K-r=O(r/(Q\log r))=o(r/Q)$. Naively rounding the shorter cycle sides upwards *last* can cost the leading constant. The cycle uses precisely one redundant output (the consecutive difference path with an implicit reference), and the distance-four factor uses $\log_2 k_i+O(1)$ by the marked-slot construction. Therefore each $c_i/k_i\sim1/Q$ and $N-r\sim mr/Q$, as stated. As in the identical model retain $r$ input coordinates, with pure generator words preserving exact distance.
