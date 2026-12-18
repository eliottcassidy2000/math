# A named basis at the first order-75 Witt weight

At depth three, p=5 and e=2, impose raw order at least 75 in all three original local sectors. The [analytic boundary proof](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7ca205c320d5c81787f2e687fd0590282313eacb/sources/witt-order75-shear-degree113-excluded-first-degree114.md) and [independent exact rank calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/0f289f1020067bc432434d728a0df0901ce31fff/sources/witt-depth-three-order75-three-sector-cap50.md) put the first common weight at 114 and give its dimension as two. An independent residual calculation reconfirmed rank 2590 out of 2590 at 113. Here is the missing named second direction: it uses **only first tails**, not the second tails or the extra repair coordinate. Both original slot caps must be at least 76 if one wants a survivor *at weight 114*.

Write x,y for heads, A,B for first tails, and u=x−y. A basis at weight 114 is the head form (xyu)^38 and the following polynomial over F5:
```
G =  A x^35 y^38 u^35 (2x−y)
   + B x^38 y^35 u^35 (x−2y)
   +   x^39 y^39 u^36.
```
These are written in the original X and Y slots of the [Lean sector matrices](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-13/src/P/M34780.lean#L14-L37), with the shear coordinate U=X−Y.

## Three checks and the role of carry

The first two checks hold termwise: a first tail contributes 5 raw orders to its own sector, and a head power contributes twice its exponent. Therefore the first tail paired with head exponent 35 contributes exactly 75; the other slot has head exponent at least 38. The head correction passes both sectors as well.

In the U,Y chart, x=u+y and A=U1+B+C(u,y), where
```
C(u,y)=−u y^4−2u²y³−2u³y²−u⁴y.
```
The U1 coefficient is divisible by u^35, as required. The coefficient of the spectator B is divisible by u^38: after removing x^35 y^35 u^35 it is
```
y³(2x−y)+x³(x−2y)=(x−y)^3(x+y).
```
For the scalar coefficient, remove x^35 y^38 u^36. The remainder is
```
(2x−y)C(u,y)/u + x^4 y.
```
Its constant and linear coefficients in u are zero, by substituting x=y+u. Hence the scalar coefficient is divisible by u^38. All conditions hold in the genuine Witt chart. Without the last head term, the same two tail terms pass the *linearized* chart; in the actual chart their scalar coefficient starts at u^36 with a nonzero coefficient and fails at raw order 72. The carry therefore matters for the named representative, even though the bivariate tail data alone do not show it.

For how to find G, first enforce the necessary x,y,u powers on each single-tail coefficient in total weight 114. The remaining factors are linear forms L_A,L_B. Requiring u³ | y³ L_A+x³ L_B fixes (L_A,L_B) proportional to (2x−y,x−2y), by matching three coefficients on y=1. The scalar carry then has just two missing jet conditions; x^39 y^39 u^36 supplies both. This is the high-order analogue of the [first-band carry splitting](https://github.com/eliottcassidy2000/math/blob/9d67a2e74ee0063d8e4d3fa21a5e12f7f9a19515/research/witt-depth-three-three-sector-low-cut-hilbert-series.md): one must repair the original representative without breaking the opposed tests. It is not an extension of that low-band Hilbert formula.

## Original slot caps at the first weight

The largest individual X and Y degrees of the head line are both 76, apparent in its extreme terms. For G, the A coefficient gives a term of X-degree 76 with nonzero coefficient, and the B coefficient gives a term of Y-degree 76 with nonzero coefficient. No term in G exceeds these degrees. Neither marked term can cancel against the head line. Since the exact uncapped space at 114 has dimension two, the weight-114 space has dimension two if both caps are at least 76 and zero otherwise. This fixed-weight result does not assert the minimum slot cap at arbitrary total weight.
