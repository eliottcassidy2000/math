# Complete Frobenius overlap for every truncation, including K < q

This finishes [the K≥q spectral law](./absolute-shtuka-frobenius-overlap-all-truncations-above-q.md). The remaining truncations have an exact recursion, and the only delicate seam is dyadic. Its correction is generally nonzero, but strictly raises order on the residue overlap.

Set q=p^a, K≥1, N=K−1, and G_i=((1+X)^(p^i)−1)/X, with G_0=1. The free constant slot splits off. Present the remaining module as multiplication by G_i in the N-dimensional space R[X]/X^N. Record N Smith slots, including zeros, so intermediate stages can price formerly trivial directions. If N=0 there is nothing to compute. At i=0 all N exponents are zero. At i≥1 set e_i=(p−1)p^(i−1), s_i=p^(i−1)−1.

* If N≤e_i, compute the i−1 list with the same N and add one to **all N** slots. Indeed G_i=F_i G_(i−1), and F_i=Φ_(p^i)(1+X) becomes p times a unit modulo X^N, because its only coefficient not divisible by p is its leading coefficient.
* If N>e_i, use the full seam formula: for each h=1,...,i, divide N−s_h=e_h t_h+r_h, 0≤r_h<e_h. At h record e_h−r_h slots of exponent i−h+t_h and r_h of exponent i−h+t_h+1. Discard or append zero slots to obtain a list of length N. The nonzero slots are unchanged in the two presentations.

Thus p=2,q=8,K=4 has exponents 2,2,5 and one free slot (there are no extra finite slots). For p=2,q=8,K=6 the finite list is 1,1,2,3,8. The seam formula at N≥p^i−1 was already proved; it remains to justify e_i<N<p^i−1. This interval is empty for i=1.

## The seam at the leftover truncations

Use the same integral fiber product and notation as in the K≥q note: d=p^(i−1), e=e_i, s=d−1, O the upper cyclotomic DVR with uniformizer x, L=B_(i−1), M=X^N on L, and J the lift of polynomials of degree <s. Put N=e+u with 1≤u<s. In the split module O⊕L the top output is x^(N−s)[x^s u_0+T v], where T=J−x^(−N)JM, and the bottom output is Mv. It suffices that T induce an isomorphism L/p→O/(x^s), and that M be divisible by p^ceil((N−s)/e). Under those hypotheses the top kernel projects onto pL; the bottom output on the top splitting extends across x^(N−s)O, so clearing it leaves the lower map pM.

For odd p, the lower spectral formula at N≥d−1 gives divisibility of M by p^(p−1), since floor((N−s_(i−1))/e_(i−1))≥p−1. As N+s≤2e, the correction is already zero mod x^s and both requirements follow.

For p=2, e=d. Set M_0=X^(d−1) in L as an element. The defining monic relation G_(i−1) shows M_0 is divisible by 2; after division, its reduction is a unit times X^(d/2−1) (among the subleading binomial coefficients only binomial(d,d/2) has valuation 1). Consequently X^(d/2) M_0 is divisible by 4 in L. For the input monomial X^j, 0≤j<s, we have M(X^j)=X^β M_0 with β=u+1+j.

* If β<d/2, the leading possible mod-2 position after dividing by 2 is d/2−1+β. In O this gives J(M(X^j)) valuation at least min(d+d/2−1+β,2d). Subtracting N leaves at least min(d/2+j,d−u)>j.
* If β≥d/2, divide first by 4 using X^(d/2)M_0, then multiply its reduction by X^(β−d/2) in F2[X]/X^s. The valuation of J(M(X^j)) is at least min(2d+β−d/2,3d). Subtracting N leaves at least min(d/2+1+j,2d−u)>j.

These bounds also hold when the indicated mod-2 term vanishes. Thus x^(−N)JM is integral and on the residue overlap strictly increases monomial order. The identity minus that correction is invertible. The second requirement is just divisibility by 2, since N−s=u+1<d, and follows from M_0 being divisible by 2. The lower map is again pM. The choice of T uses each marked degree separately, which is what makes this argument work even when the correction does not vanish outright.

This completes the finite local overlap for all levels and truncations. It still does not assert the global arithmetic height inequality.
