# Rule 30: cutting the ring reverses the typical Boolean Jacobian rank

**Proved.** Compare one-step Rule 30 on w labeled bits, with fixed external bits on a strip or periodic boundary on a ring (w≥3). The Boolean Jacobian J(x) has column j equal to F(x+e_j)−F(x) over F₂. It measures responses to *single-bit* changes, not global invertibility or the number of preimages of F.

With a zero right wall (and either fixed left wall), let A_w be the number of inputs with invertible J. Then

    A_0=1, A_1=A_2=2, and A_w=A_(w−1)+2A_(w−3) for w≥3.

All other inputs have nullity exactly one. In contrast, for a periodic ring the number S_w of singular J is

    S_w = tr(B^w)+(-1)^w−2·1_(3|w),   B=[[0,0,2],[1,0,0],[0,1,1]].

All singular ring inputs have nullity one, except the all-zero input when 3|w, which has nullity two. Thus the strip is usually singular and the ring usually invertible; the exceptional fraction in both cases decays on the same scale (λ/2)^w, where λ≈1.69562 is the largest root of λ³−λ²−2. This is a local matrix result and does not replace the finite image census of the nonlinear Rule 30 update.

## Strip recurrence

The output is x_(i−1)+x_i+x_(i+1)+x_i x_(i+1), so Jv=0 is the backward relation

    v_(i−1)=(1+x_(i+1)) v_i+(1+x_i) v_(i+1).

On the strip, take v_(w+1)=0. Each v_w determines all the other entries, and the kernel is nonzero exactly when the choice v_w=1 gives v_0=0. Start in state (x_(w+1),v_w,v_(w+1))=(0,1,0). A backward step chooses x∈{0,1}, sending (y,s,t) to (x,(1+y)s+(1+x)t,s). States with (s,t)=(0,0) never recover and may be dropped. The state (1,1,0) is unreachable. The counts of (0,0,1) and (1,0,1) are equal, say b; the counts of (0,1,1) and (1,1,1) are equal, say c. Write a for the count of (0,1,0). The update is (a,b,c) ↦ (2b,c,a+c), starting at (1,0,0), and invertibility reads a+2c. Its transfer has characteristic polynomial λ³−λ²−2, proving the recurrence.

## Ring: count cyclic gaps rather than matrices

The same relation now induces a 2×2 monodromy around the ring. If the input contains a 1, the corresponding step is rank one; hence the product has rank at most one and acquires eigenvalue 1 exactly when its trace is 1. Its fixed space then has dimension one. For an all-zero input the step is P=[[1,1],[1,0]], of order three. Its product is the identity if and only if 3|w, and otherwise has no fixed vector.

To count trace-one words containing a 1, traverse backward between the 1s and let g be the gap size, the number of zeros. At a 1 the step has image vector (1+y,1), with y=1 if the preceding gap was zero and y=0 otherwise. For g=0 the next rank-one step contracts by the first coordinate, which is nonzero iff the preceding gap was positive. For g>0 the first zero swaps the two coordinates and the other g−1 zeros act by P. The next contraction is nonzero iff g is not 0 mod 3 when the preceding gap was zero, or g is not 2 mod 3 when it was positive. The monodromy trace is the product of these contractions, including the wraparound one.

Use states “zero gap” and “positive gap,” charging z^(g+1) for the new gap plus its endpoint. The gap transfer is

    W(z) = [[0, (z²+z³)/(1−z³)],
            [z, (z²+z⁴)/(1−z³)]].

For r ones, the coefficient of tr(W^r) counts choices with a one at a fixed start. Multiply by w/r to count labeled rings (there are w possible starts and each ring has r ones). Therefore the trace-one generating function is −z d/dz log det(I−W). The determinant simplifies to (1+z)(1−z−2z³)/(1−z³). Its logarithmic derivative gives tr(B^w)+(-1)^w−3·1_(3|w); adding the singular all-zero word proves S_w. Both dominant rates follow from the irreducible aperiodic 3×3 nonnegative transfer.

## Exact checks

Independent enumeration over all inputs of strip widths 1–14 and ring widths 3–14 computed the literal single-flip columns and Gaussian rank over F₂ (65,526 inputs total). For widths 3,4,5,6,7,8, the respective strip invertible counts are 4,8,12,20,36,60, and the ring singular counts are 4,10,10,24,42,66.
