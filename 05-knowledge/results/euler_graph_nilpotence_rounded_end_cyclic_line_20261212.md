# End-of-block crossover: the finite mark keeps an exact cyclic-line count

For the [rounded graph nilpotence law](gauss_graph_nilpotence_uniform_power_rounding_20261212.md) and [central crossover](euler_graph_nilpotence_rounded_central_seam_clocks_20261212.md), the far-end regime has its own closed law. Hold the quotient a, the remainder rho, and the marked prefix length j fixed in m=La+rho while L tends to infinity. Let t=1/4 and P_b=product_(i=1..b)(1-t^i). Define

    H_j(b)=sum_(s=0..min(j,b)) t^(b-s)/P_(b-s),
    K_(a,v)=[z^v] 1/[P_a product_(i=1..a)(1-z t^i)].

The probability divided by the usual rounded exponential factor 2^E tends to

    odd:  P_* t^(-max(rho-j,0)) sum_(v>=0) K_(a,v) H_j(rho+v),

    even: [P_* /(1-t^(m_*))] t^(-max(rho-j,0))
              * sum_(v>=0) K_(a,v) [H_j(rho+v)-t^(ja) H_0(rho+v)],

where m_*=infinity for a>=1 and m_*=rho when a=0, and P_* means P_(m_*). The even formula is for a nonempty even vertex set and j>=1. In particular at a=1,rho=0 the odd endpoint constant is **1+t+...+t^j**, and the even one is exactly **1+t+...+t^(j-1)**. The difference is one entire power of the finite mark, not a change in the leading exponent.

## Shape limit at a fixed endpoint

Write x_i=s_i-a as in the previous papers. Bounded deviations force a long middle run of zeros: fixed rho and j, and a long block beyond j, prevent a macroscopic nonzero run beyond the bounded excursions. The surviving data are just the positive partition U and the negative partition V (cap V_1<=a), with |U|-|V|=rho. Every such finite pair eventually fits. The prefix contribution from x is the sum of the first j parts of U, with zeros padded. After the rounded exponent is removed, the weight is

    t^(-max(rho-j,0)) *
    t^(sum U_i² - sum_(i<=j) U_i) *
    t^sum V_i²

divided by the gap products of U and V, with the additional P_(a-V_1) in the negative part. The uniform tail argument of the rounded law justifies this fixed-pattern limit. Unlike the central crossover, the even mark correction does not vanish: it is (1-t^(ja+sum_(i<=j) U_i))/(1-t^m). Keeping it produces exactly the subtracted H_0 term. The negative-side series is K from the rectangular rank identity in the central crossover.

## Why the positive partition size sum collapses

Fix b=|U|. By the half-size F4 dictionary, the positive-side partition weight summed at size b is the number of pairs (B,v) with B nilpotent on F4^b and B^j v=0, divided by |GL_b(F4)|. Indeed the unmarked inverse centralizer gives the square-sum and gap products, and the number of possible v contributes 4^sum_(i<=j)U_i.

Count such pairs by the exact cyclic span dimension s of v. Its ordered chain v,Bv,...,B^(s-1)v is an independent ordered s-tuple; on the quotient B is arbitrary nilpotent, and the lifts contribute 4^(s(b-s)). The count for the quotient is 4^((b-s)^2-(b-s)) by [Fine–Herstein](https://scispace.com/pdf/the-probability-that-a-matrix-be-nilpotent-55cdbyli66.pdf). Dividing by |GL_b(F4)| leaves exactly t^(b-s)/P_(b-s). Include s=0 for the zero vector. Summing gives H_j. This is an exact cyclic-line count, not an approximation by an independent height.

For a=1 and rho=0, K_(1,v)=t^v/P_1. Swap the s,v sums and use sum_(u>=0)t^(2u)/P_u=P_1/P_infty. The odd formula becomes the stated finite geometric sum. The even subtraction removes precisely t^j.
