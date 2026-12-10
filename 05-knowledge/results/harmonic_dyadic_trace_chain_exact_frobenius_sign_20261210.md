# The full dyadic trace chain has exactly two Frobenius lifts

December 10, 2026. On the [odd-prime pure trace packet](harmonic_ramified_trace_packet_frobenius_chain_closure_20261210.md), Chebyshev descent is forced and unique above the rational exceptions. At two the chain is also forced, but one exact sign survives **globally**. Marks on distinct levels cannot choose their signs independently.

Let t_j=ζ_(2^j)+ζ_(2^j)^(-1) for compatible primitive roots, with t_0=2, t_1=−2, t_2=0. For nonempty I⊆Z_(≥0) let A_I=Z_2[t]/prod_(j∈I) f_j(t), for the trace minimal polynomials f_j, and let a=max I. Then:
* If a≥3, a Frobenius lift exists iff I={0,1,…,a}. On that chain there are exactly two, t↦±D_2(t), where D_2(t)=t²−2.
* For a≤2, a singleton has the identity lift; any two-chart subset has its two constant selections; the full triple has exactly the two lifts ±D_2.
* On a full chain with a≥2, either lift needs exactly a iterations to reach its marked rational constant. Both signs have the same generic kernel, the top-chart-only ideal, so their divided difference is **not** enough to reconstruct an arbitrary top-chart input.

## Local choices at the high levels

For j≥2 the degree of t_j is d_j=2^(j−2), and f_j=D_(d_j) is monic: applying it to t_j gives the trace of a primitive fourth root, namely zero. All t_j reduce to 0 in their normalization residue field. For j≥3, v_2(t_j)=1/d_j, by writing it as ζ_(2^j) times 1+ζ_(2^(j−1))^(-1). The generic generator image of a lift must be a root of the selected polynomial on each chart. For j≥4 the target congruence x_j≡t_j² mod 2 gives valuation exactly 2/d_j<1. This forces level j−1 to be selected, and x_j to be a conjugate of t_(j−1).

At a primitive dyadic level i≥3 two distinct traces can agree modulo 2 only if they are negatives. Indeed factor their difference as
    (ζ^k−ζ^h)(1−ζ^(−k−h)).
For odd k,h, exactly one of k±h has 2-adic valuation one and the other has valuation s≥2. When s≤i−2, the resulting trace difference has valuation at most 2^(−(i−2))+1/2<1 (there is no such case at i=3). When s=i−1 the two traces are negatives. Negatives do agree mod 2. As D_2(t_j)=t_(j−1), the high-chart choices are therefore precisely x_j=±D_2(t_j).

## Higher carries synchronize the sign

Because x≡D_2(t) mod 2 A_I, put b=(x−D_2(t))/2 *in the glued ring*. At each selected j≥4 it evaluates either to zero or to −D_2(t_j). Suppose consecutive levels j−1,j are both at least four. The polynomial for b, reduced by the monic f_j, is accordingly zero or −D_2. Evaluating lower at t_(j−1) compares these choices mod 2, since f_j(t_(j−1))=−2. The two results are distinct there because D_2(t_(j−1))=t_(j−2) has valuation below one. Thus every high chart must take the same sign.

With a≥4 the downward rule forces all levels 3 through a. At level 3 the possible values of x_3 are rational roots 0,±2; its trace roots themselves have valuation 1/2 and cannot lift the reduction. Since b has common normalization residue on every chart and that residue is zero at each high chart, b_3=x_3/2 must be even. Hence x_3=0 and level 2 is forced. Subtract the common signed polynomial ±D_2 instead and divide by 2, calling the result b'. It vanishes on levels 3 through a, so its polynomial representative is a multiple of prod_(j=3)^a f_j. At any selected rational chart, all these factors evaluate to ±2. Thus b' is divisible there by 2^(a−2)≥4. Its possible nonzero rational values are only ±1 or ±2, forcing b'=0 everywhere. Now the signed D_2 image of level 2 forces one sign chart (0 or 1), and its image forces the other. The whole chain is necessary. Conversely both signed polynomials preserve the full chain and lift Frobenius.

## The low levels

If a=3, at level 3 the rational candidate x_3 gives b_3=x_3/2. Subtract this constant and divide the representing polynomial by f_3=t²−2, which is possible because the value on that chart is zero. On the rational charts its value is (b_i−b_3)/2 at levels 0 and 1, and (b_2−b_3)/(−2) at level 2; these values must have common residue mod 2.

If x_3=±2, at least one ±2 chart is present. Since the residues of b itself are then odd, all present rational outputs must be zero, requiring level 2 as well. At the ±2 charts b_i=−1 and at level 2 b_2=1. After subtracting b_3=±1 and dividing by f_3, their residues differ, impossible. Thus x_3=0, requiring level 2. The divided polynomial b/f_3 has value either zero or −1 on each rational chart, with the same residue forcing the same choice throughout. This makes x=±D_2, and again forces both rational sign charts.

For a≤2, any two distinct rational chart values give the congruence fibre product of depth v_2 of their difference, so the [two-chart classification](harmonic_weighted_chart_glue_frobenius_overlap_contractions_20261210.md) gives the two constant selections. On the full triple, the generator image must be a quadratic polynomial h with h≡t² mod 2. The normalized difference (h−D_2)/2 has common residue. If odd it forces all three outputs to be zero, incompatible with h≡t². Otherwise all three outputs are ±2. Because the linear coefficient of h is even, h(2)−h(−2) is divisible by eight, so those outputs agree. The quadratic coefficient (h(2)−h(0))/4 must be odd, forcing h(0) to have the opposite sign. This gives ±D_2.

## Iteration and the limit of divided readings

Since D_2 is even, the kth iterate of either signed lift is ±D_(2^k), with the same exterior sign. It becomes the constant ±2 after a iterations. Before then, the special fibre F_2[t]/t^(2^(a−1)+1) detects its nonconstant monomial t^(2^k). Both signed choices generically read all charts below a (possibly interchanging a sign) and never read the top chart. Their common kernel is the top-chart-only ideal, generated in the polynomial board by prod_(j<a) f_j. Therefore taking both lifts, or any divided difference of them, still leaves that ideal unseen. This differs from the separate unramified norm glue where the two projections together recover both charts.

The classification concerns the unscaled pure 2-power trace coordinate. It does not identify lifts on scaled or mixed p-free packets, or provide an absolute shtuka.
