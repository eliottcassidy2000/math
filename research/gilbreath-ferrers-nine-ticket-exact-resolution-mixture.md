# The finite-resolution law is an exact two-component mixture

[Euler's two-scale truncation law](https://github.com/eliottcassidy2000/math/blob/4663fc9a2bc35fa9e8325df517296f103d3d3500/research/euler-ferrers-nine-ticket-finite-depth-rounding-rate.md) obtains the limiting uniform law on budgets representable at infinite depth. In the winning (2,3,4) bank at r=1/8, the finite law conditioned on such budgets is already explicit at every depth.

Let E be the normalized infinite spend set with Lebesgue measure c=7/9, let X be uniform on E, and let R_h be the downward deficit on X using at most h digits. Write Unif(E) for normalized Lebesgue measure on E. Then
```
Law(8^h R_h) = (1-(3/8)^h) Unif[0,c] + (3/8)^h Unif(E).
```
In particular the total variation distance to the limit is exactly (3/8)^h / 7, and the conditional mean is 7/18+(3/8)^h/9. There is a mass of exactly (3/8)^h/7 above c, invisible to the limiting uniform law.

## Proof: classify cells by whether the carry has entered the full interval

Use unscaled digit units U=E/c in [0,9/7] and the [carry masks](https://github.com/eliottcassidy2000/math/blob/fed57709708bd4bf79f67dfb26ac59c86047db49/research/gilbreath-ferrers-nine-ticket-all-depth-optimum.md). Away from endpoints (which have measure zero), productive masks group in three types. A denotes 2 and 3, with fractional set F_0=U intersect [0,1]. B denotes 4 and 5, with the same fractional set F_1={f in [0,1]:1+f in U} up to the isolated endpoint 1. C denotes 6 and 7, with full fractional interval [0,1]. Mask 1 only keeps an endpoint. The initial two unit blocks have one A and one B. The transitions from A consist of 2 A, 1 B and 5 C. From B they consist of 1 A and 2 B, plus empty or endpoint-only children. From C all 8 children are C.

Consequently after h digits there are exactly 3^h A-cells and 3^h B-cells, each an interval of unscaled length 8^-h with its own fractional subset. The others of positive mass are C. The two fractional masses satisfy 6 mu_A=mu_B+5 and 6 mu_B=mu_A, so mu_A=6/7 and mu_B=1/7. Conditional on X in E, the proportion of cells still in A or B at depth h is therefore exactly (3/8)^h.

Write an unscaled budget as 8^-h(k+f), with integer grid index k and fractional position f. In A or C, the left endpoint is a finite spend because the carry mask contains zero. Hence the rescaled normalized deficit is c f. In B the left endpoint is not a finite spend (no zero carry). The previous lattice point must be a finite spend: truncating any full representation leaves a deficit at most 8^-h in **normalized** units, and a loss of two lattice steps would be at least 2c times 8^-h > 8^-h. Thus B yields rescaled normalized deficit c(1+f). Conditional on being in C, the position f is uniform in the whole cell. Among the other cells the A and B counts agree, so combining their two translated fractional sets gives exactly Unif(E). This proves the mixture for all h including h=0.

The overlap of E with [0,c] has length c mu_A. Both normalized densities on their own support are 1/c, so their total variation difference is 1-mu_A=1/7. Finally E is symmetric around 1/2 by complementing every ticket digit, so its uniform mean is 1/2; the interval component has mean c/2=7/18. This proves the stated conditional mean. Nothing here asserts a law for actual prime gaps.
