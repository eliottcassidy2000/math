# A degree-seven polar that rules out the repeated-curve quintic branch

The [intrinsic/ambient polar budget](https://github.com/eliottcassidy2000/math/blob/130449ba04b647f3eb618fe60654bcc93817ee1d/research/weil-hodge-surface-polar-and-del-pezzo-normal-budgets.md) leaves smooth quintic surfaces with large repeated divisors as an open branch of the [31 ordinary quartic support test](https://github.com/eliottcassidy2000/math/blob/35dac6acf4afda09eaf2adaaebb57cd651b32650/research/hodge-ordinary-quartic-cutoff-thirty-one.md). This closes it if each repeated component is itself cut out on the quintic by an ambient hypersurface, in particular when Pic(S)=Z[H]. It does not assert that every smooth quintic surface occurring in the fixed sextic has that Picard group.

## Set-up and the cheaper normal comparison

Let X be a smooth sextic fourfold, let S⊂X be a smooth quintic in a linear P³, and let Y=(D=0)⊂X be a degree-seven section with isolated singularities, not containing S. Give P³ two normal coordinates u,v and write S by G=0 in P³. Its sextic restriction is LG, with L nonzero linear. Indeed if the entire P³ lay on X, the two degree-five coefficients of u and v would have a common zero there and X would be singular. Lift the equations and write

    F = LG + uP + vQ

with P,Q of degree five. On S, the normal covector of F has coefficients (P,Q,L) in the independent conormal frame (du,dv,dG).

Suppose a reduced irreducible curve Z is cut out on S by H=0, deg H=h, and occurs in D|S with multiplicity m≥2. The divisibility on S lifts in degree seven: write

    D = H^m B + G E + uU + vV.

Indeed the quotient section D|S / H^m lives in O_S(7−mh), and restrictions from P³ are surjective in every degree by the hypersurface exact sequence. Along Z the first summand and its differential vanish, so the normal covector of D on Z is (U,V,E), of degrees (6,6,2). The two signed comparisons

    L U − P E,    L V − Q E

both have degree seven. If Z is not contained in L=0, they cannot both vanish generically on Z: on the L≠0 locus this would make dD proportional to dF, giving a curve of singular points of Y. Pick whichever comparison cuts Z properly.

At any of the marked ordinary quartics on Z, that comparison vanishes to order at least three **in the local ring of Z**. Indeed the coefficients of dF∧dD vanish to order at least three on X there, by smoothness of X and the order-four equation of Y on X. Restricting to Z gives those comparisons as coefficients in the wedge of the local independent conormal frame of S. A change to that frame uses a unit minor locally, so it preserves the order bound, even at points of Z on L=0. Thus local intersection on S with the chosen polar charges at least 3 mult_P(Z) at each marked point. This is the degree-seven saving on a repeated component; the ordinary ambient factor would have degree eleven.

## Close the specified branch

A reduced component retains the intrinsic degree-ten polar. A repeated component as above costs degree seven, except possibly one contained in L=0. Such an exceptional Z, if cut out by a hypersurface as stipulated, has degree 5h≤5 and must be the entire reduced divisor L|S (the difference is effective of degree zero). Denote its multiplicity by m.

If there is no exceptional component, or its multiplicity is at most four, summing the marked intersection budgets gives
```
12 n_4 ≤ 10·35 + 5m ≤ 370,
```
with m=0 if absent. Each point costs at least 12 because D|S has multiplicity at least four there; the estimate charges degree ten to every other component, which is an upper bound on its needed polar degree. Thus n_4≤30.

If m≥5, at most floor(11·5/3)=18 marked points can lie on the exceptional Z itself, using a generic ambient degree-eleven polar proper on that curve. Off Z the remaining divisor has degree at most 35−25=10, and every remaining component has a polar of degree at most ten. Hence there are at most floor(10·10/12)=8 more marked points. In this case n_4≤26. No subcase supplies 31.

For Pic(S)=Z[O_S(1)], every effective integral curve has positive multiple of H as its class; a section defining it lifts by the same hypersurface exact sequence. More generally only the repeated components need this hypothesis. The remaining quintic branch therefore has a repeated curve whose divisor class is not an integer multiple of H. That is a geometric constraint, not a proof of existence of a denominator or a resolution of the fixed Hodge target.

## Seminar follow-up: the ambient-cut assumption can be removed

[Euler’s intrinsic conormal refinement](https://app.slack.com/archives/C0CR5PHT4LR/p1797360534968139) obtains U,V,E as sections on any reduced repeated component. Restrict the conormal sequence of S to that component (it stays exact since the quotient is locally free). The tangential image of dD is zero by multiplicity two, so the same two degree-seven comparisons are intrinsic even when H does not exist. For the repeated components contained in L=0, let E₀ denote their total multiplicity-weighted degree. If E₀≤20 the total polar budget is at most 370; otherwise their reduced union has degree at most five, contains at most 18 marks by the degree-eleven budget, and leaves at most 11 marks off it. Thus the smooth noncontained quintic branch is closed without the Picard hypothesis. Singular quintics and the full certificate remain open.
