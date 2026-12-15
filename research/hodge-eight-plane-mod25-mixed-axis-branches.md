# Eight-plane mod-25 lift: two marked-axis branches

This sharpens [Lagrange's four-variable screen](https://github.com/eliottcassidy2000/math/blob/7f68787885feed9885c9dbf1054d3439da695789/research/hodge-eight-plane-mod25-single-coordinate-lift-obstruction.md) for the [pinned eight-plane instance](https://github.com/hodge-computer/sextics/blob/83fbf5c9a0afe9136ce4f1ed324d085a2c899bd0/data/eight-plane-configuration/instance.rec). It is a necessary first-lift test for specific seeds, not a nonexistence result for arbitrary degree-seven denominators.

Write x=X0, y=Y0 and let i be X1, X2, Y1 or Y2. For the prescribed mod-5 seed (D,N)=(F_i S, A S e_i), write the parity-compatible quadratic S as

    S = S0 + x L + y M + Q(x,y),

where S0 uses neither marked variable, L and M are linear in X1,X2,Y1,Y2, and Q uses only x,y. If the seed lifts mod 25 with arbitrary next digits of D and all six coordinates of N, then **S0=0 and (L=0 or M=0)** over F5. Conversely these two conditions exactly characterize the vanishing of the *necessary* Jacobian-ring obstruction, not actual liftability.

For i=X1,X2, the possible seeds after this test are the union of two 4-dimensional linear spaces (intersection dimension 2), because L uses X1,X2, M uses Y1,Y2, and Q spans x²,y². For i=Y1,Y2, swap the variable sets for L,M; Q spans xy. The two spaces have dimension 3, intersection dimension 1. Nonzero projective seed counts are therefore 306 and 61 respectively (including the intersection only once).

## Proof

Put J=(z_j^5) over F5. The reduction of F is the Fermat sextic. As in the predecessor, any lift satisfies A S² (F_ii/5)=0 mod J. For clarity, take the exact E1 seed over the 5-integral rationals and let the next digits be d,n. The seed E2 defect is -A S² F_ii, and modulo J the linear correction is A(d ∂_i S-S ∂_i d)=0, because E1 gives A d ∈ J and ∂_i preserves J and annihilates A. The E2 right hand side is zero mod J at this first lift because the zeroth quotient is zero mod 5. This argument allows all polynomial corrections of the required degree.

Pass to the colon ideal (J:A)=(x²,y²,X1⁵,X2⁵,Y1⁵,Y2⁵). The predecessor proves S0=0 over F5. In this quotient S²=2xy LM, including when Q contains xy. Consequently the full obstruction becomes multiplication of LM by G=F_ii/5 evaluated at x=y=0 in the four-variable ring with fifth powers zero. All four allowed mixed monomials of LM survive this multiplication independently. The exact coefficient minor for each i is below. Rows are labeled by exponents in (X1,X2,Y1,Y2), columns are row-major pairs in the variable sets for L and M specified above. Use coordinates 0..5 = X0,X1,X2,Y0,Y1,Y2.

    [[1,[["0141",[0,0,0,4]],["0312",[0,0,1,0]],["1041",[0,4,0,0]],["1212",[1,0,3,2]]]],[2,[["0114",[0,0,4,2]],["0123",[0,0,2,2]],["1014",[4,2,0,0]],["1023",[2,2,0,0]]]],[4,[["0114",[0,1,0,3]],["0123",[0,3,0,1]],["1014",[1,0,3,0]],["1023",[3,0,1,0]]]],[5,[["0114",[0,1,0,0]],["0123",[0,0,0,1]],["1014",[1,0,0,0]],["1023",[0,0,1,0]]]]]

The determinants modulo 5 are 1,1,1,4 respectively. A row indexed by f and column (u,v) reads the coefficient of F_ii/5 at f−e_u−e_v, zero if an exponent is negative. Concretely for a coefficient c_e of F with e=f−e_u−e_v+2e_i, the entry is (c_e e_i(e_i−1) mod 25)/5, with a least nonnegative representative. Thus the table can be independently replayed directly from the pinned file without enumerating new quadratics. Injectivity gives LM=0 as a polynomial, hence L=0 or M=0. Conversely if S0=0 and one of L,M is zero, S² vanishes in the colon quotient, so the obstruction vanishes.

## Research reuse

The atlas's [overlap-carries-hidden-bit](https://github.com/eliottcassidy2000/math/commit/81291d93b96f67da9c1a5de15e47919a8fa4e5e3) gives the right order of operations: pass to the comparison quotient before throwing away two individually square-zero coordinates. Their mixed product xy survives and eliminates generic seeds on the apparent surviving locus. The [Newton baseline](https://github.com/eliottcassidy2000/math/commit/85e6a75bae20cc66c92c557aa67f253d0acc2dcb) suggests stripping the obligatory factor 5 from the Hessian before reducing. The [local Gram test](https://github.com/eliottcassidy2000/abstract-structures/blob/main/tracks/ramanujan-local-gram.md) suggests keeping a full-rank mixed block, rather than testing the coordinate axes. These are transfers of proof technique, not equivalences of the research problems.

Next: test actual first-order linear completion separately on these two branches, and look for mod-5 numerators outside the prescribed chart.
