# Distinct slips: a short time lag forces a short phase offset

This extends [Shannon's ordered-slip constraints](https://github.com/eliottcassidy2000/math/blob/9485e27e969d7e119da0468e252852e48684a858/research/shannon-collatz-three-rotating-cuts-ordered-slip-coincidence-height.md) for the shortest rotating-cut candidate. Keep its notation Q,P,H and zero tight slack. Unwrap the arriving phases within one turn, naming the coarse, medium, coarse arrivals c<m<b (so b=Q denotes the closing step). Let u be the uniform cut error in logarithm base 3 and put alpha_j=log_3(2)−h_j/q_j, gamma=q0 q1 alpha_1, eta=2u q0 q1. The bounds in the source give gamma<.1548 and eta<.01591, and q0 q1 alpha_0=1+gamma. Then the **two distinct-slip lag fences** are

    0 ≤ c−(P+1) < (m−c+1) gamma + eta,
    0 ≤ Q−b     < (b−m+1) gamma + eta.

In particular a gap of 1 through 5 between coarse and medium forces that coarse slip onto the same endpoint phase as a coincidence (P+1 or Q), even though the two slips are not at the same time. A coarse slip one phase inward needs at least six steps to the medium slip. These are necessary restrictions, not a descent proof.

## Named transport proof

At a slipping source let a_j=s_j−1, with y=log_3(X/(4D)), X=4x+1. Shannon's cut inequalities give
a_j/q_j−u < y ≤ a_j/q_j+alpha_j+u. Across h steps with O odd steps, the exact positive affine correction gives y'=y+O−h log_3(2)+Delta with Delta>0. Thus a slip in row j at the later state has early-state upper bound (a'_j−q_j O+h h_j)/q_j +(h+1)alpha_j+u−Delta.

Write s=s_2 and f=floor(Ps/Q) at the earlier source, and w=Ps mod Q. Before the later source there is no phase wrap: the closing step is allowed only as the later arriving event. Since P h2=QH−1, zero tight slack gives s'=s+QO−h h2 and f'=f+PO−hH. Consequently the transported predecessor of row 1 is s−f−1−E_1'; for row 0 it is s−2f−1−E_2', with E as in Shannon. This is exactly why the actual shared state, not two independent scalar windows, matters.

* First coarse to medium: before the first slip E_2=0 and before medium E_1'=0. The early coarse predecessor is a0=s−2f−1, and transported medium predecessor is A1=s−f−1. Their determinant q0 A1−q1 a0=P−w. Combining the early coarse lower bound with transported medium upper bound yields w−P < (h+1)gamma+eta−q0q1 Delta. As w=c−1, this proves the first inequality after dropping the favorable correction.
* Medium to last coarse: before medium E_1=0 and before the last coarse E_2'=1. Thus a1=s−f−1 and transported A0=s−2f−2. The determinant q0 a1−q1 A0=Q−w. Early medium lower and transported coarse upper give Q−w < (h+1)(1+gamma)+eta−q0q1 Delta. Since b=w+1+h, this gives the second inequality.

Compare the [signed-table first crossing](https://github.com/eliottcassidy2000/math/blob/f18b1ed15f1eae4c60950eff9522219e9cbb019f/research/weil-collatz-signed-multiplication-table-arcs-and-exact-overlap.md): even a dropped positive carry has a fixed favorable sign only when both reads keep the same orbit. For a prospective finite computation the undiscarded Delta strengthens the same test and depends on the actual parity prefix. Neither fence forces a short lag; distant noncoincident events remain open.
