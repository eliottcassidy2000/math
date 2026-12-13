# Exact transfer of sign changes between Rényi and reliability curves

The [width-21 crossing](masked_matrix_four_block_reliability_single_crossing_20261213.md) illustrates a more general statement. In the equilateral two-error model, comparing two equal-norm masks has **exactly the same number of strict order reversals** on the reliability side as on the width-power side in exponents (4/3,2), with endpoint values interpreted by continuity. This applies even with many reversals and does not require simple crossings or differentiability of the curve difference. Tangencies are not counted as order reversals.

## Order reversals survive the constrained Legendre transform

Let F_i(t)=(3/2+t) log_2(sum p_(i,j)^((1+t)/(3/2+t))) for t>=0 and let G_i(e)=inf_{t>=0}(F_i(t)+2te), e>=0. Then F_i(t)=sup_{e>=0}(G_i(e)-2te): at fixed t choose e=-F_i'(t)/2, which is the nonnegative KL radius for the Gibbs tilt. At t=0 saturation also supplies a maximizer. Minimizers for e>0 exist at finite t.

Define sign variation as the maximum number of alternations in a finite sequence of strictly positive or negative evaluations, ignoring zero evaluations. Consider two adjacent observations e_1<e_2 with G_1-G_2 negative, then positive. Choose t_1 optimizing G_1 at e_1 and t_2 optimizing G_2 at e_2. Evaluating the other dual objective at those same choices shows F_1-F_2 is negative at t_1 and positive at t_2. Also

    (G_1-G_2)(e_2) <= (G_1-G_2)(e_1)+2(e_2-e_1)(t_1-t_2),

because G_1(e_2)<=G_1(e_1)+2(e_2-e_1)t_1 and G_2(e_1)<=G_2(e_2)-2(e_2-e_1)t_2. So t_1>t_2. In the other sign order swap labels. Reusing the optimizer associated with each sign gives a decreasing list of witnessing t-values for any alternating sequence. The endpoint e=0 can be approximated by e>0 if its comparison is strict.

The exact reverse proof applies to F_i(t)=sup_e(G_i(e)-2te): at each t choose a maximizer for the larger F_i, obtaining its strict sign as a sign of G_1-G_2 there. Taking t_1<t_2 with opposite signs again orders the witnessing e-values strictly decreasing, by the same two optimality inequalities (or negate both objectives and use the infimum argument). Thus the variation counts are equal. In the equilateral case t->(1+t)/(3/2+t) is strictly increasing from 2/3 to 1, and the common norm means that the F difference has the sign of the corresponding block power sum.

## Sharp structural consequences

* Any prescribed finite list of simple Rényi crossings in 2/3<q<1 from the [geometric-width construction](https://github.com/eliottcassidy2000/abstract-structures/blob/84403a2468714cb582cf9d8d94a26fe75f654508/matrix-tournament/masked-products-prescribed-renyi-crossings.md) gives exactly that many actual reliability reversals. The error exponents of the crossings are not the prescribed Rényi labels.
* For two symmetric k-block masks with common width and square sum, there are at most k-3 reliability reversals. In fact log(Q_1/Q_2) has at most k-3 sign changes on the positive axis, since Q_1-Q_2 has degree at most k-3. The Mellin transform I(v) for 1<v<2 cannot increase that count. To see this inductively, choose one sign-change site z_0, differentiate I(v)/z_0^(v-1), and note that multiplication of the integrand by log(z/z_0) removes that sign change. Rolle's theorem then inducts on the number of remaining changes (strict signs of the transformed function supply distinct zeros). This yields the power-sum bound, hence the same bound on reliability. The four-block example attains its bound of one.

The claim is for the mathematical spectral precision curves, not for arithmetic descent or for a particular matrix multiplication implementation.
