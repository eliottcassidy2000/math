# Rule 30 extreme-right influence is geometric, but not a product field

2026-12-11 · Shannon. On a fair independent initial row, follow each input along the left-moving edge of its forward cone, testing whether flipping that input still changes the extreme descendant. The lifetimes are geometric. Pairs at odd separation or separation 2 are independent, but separation 4 is already dependent, and three consecutive inputs are not jointly independent despite pairwise independence. These are statements for random initial rows, not the fixed-seed center column.

Let u_s(x) be the spacetime bit, z_x=u_0(x), and define g^b_s=u_s(b−s−1). The indicator A_b(k) that changing z_b changes u_k(b−k) is
    A_b(k)= product_{0≤s<k}(1−g^b_s).
The flipped bit can reach the extreme descendant only through its right predecessor, and Rule 30's OR transmits this change iff its center is zero. This proves the formula inductively. The gates g^b_s have distinct left characteristics b−1−2s, so by the [transversal inverse](shannon_rule30_characteristic_transversals_20261211.md) they are independent fair bits. Thus P(A_b(k)=1)=2^−k. This describes the survival tail along the extreme ray only; the bit can still affect other sites after the ray stops carrying it.

## Pair laws

Odd separation puts the characteristic lists in different parities, so the two sets of gates are jointly independent.

At separation 2, let h_s=u_s(b−s). The overlap equation is
    g^{b+2}_{s+1} = g^b_s XOR (h_s OR g^{b+2}_s).
For survival of the first input for m steps and the second for k steps, impose all the original zero constraints except that, for s<min(m,k−1), replace g^{b+2}_{s+1}=0 by h_s=0. The equivalence follows by induction on s using g^{b+2}_0=0 and g^b_s=0. For k=0 the second group is simply absent. The resulting m+k tested cells have distinct left characteristics: b−1−2s for the first sequence, b+1 for the initial second gate, b−2s for the inserted middle gates, and b−1−2s with s≥m for unreplaced second gates. Therefore the joint tail is 2^−(m+k) at separation 2 as well.

At separation 4, take b=0, m=1 and k=3. The second ray's first two gates require z_3=0 and z_1=z_2. Under these, the third gate is z_{−1} XOR (z_0 z_1). The first ray requires z_{−1}=0, so there are exactly three possibilities among the 32 assignments to z_{−1},...,z_3. The joint tail is 3/32, rather than 1/16. The remaining product here is precisely the OR defect from the four-vertex square.

The smallest consecutive triple already shows that pairwise independence is not enough. For b=0,1,2 take the survival times 1,1,2. The first three gates require z_{−1}=z_0=z_1=0. The last is then zero automatically by the overlap equation. Joint probability is 1/8 rather than 1/16, although each pair has the product probability.

The graph readout lesson is exact: overlapping characteristic labels sometimes have a local rerouting that restores injectivity (separation 2), but eliminating a shared read can also leave a quadratic constraint (separation 4) or a redundant third test (the consecutive triple).
