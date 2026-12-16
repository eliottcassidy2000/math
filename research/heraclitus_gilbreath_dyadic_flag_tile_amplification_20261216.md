# Dyadic tiling amplifies a local Gilbreath height obstruction

Extend [the odd-run flag bill](https://github.com/eliottcassidy2000/math/commit/f9b4b13c) and [the strict local height obstruction](https://github.com/eliottcassidy2000/math/commit/d8ac2db3). A visible flag is a decrease whose absolute difference is odd. For \(D=2^r\), consider a nonnegative integer seed row of length \(2D-1\), odd only at its center, of width at most \(B\). Let \(F_D(B)\) be the minimum number of visible flags in the first \(D-1\) differencing rounds, with all flags addressed by both depth and column. This is an isolated-pulse result, not a claim about arbitrary prime gaps.

## A dyadic macrostep contains independent flag budgets

Write \(D=2^mL\) with \(L\) dyadic. At time \(qL\), Lucas's rule gives odd entries exactly at
\[
 j-pL,\qquad p\ \text{a binary submask of }q,\qquad 0\le q<2^m ,
\]
where \(j=D-1\) is the original central address. Thus at time \(qL\) around each of those odd entries one can crop a length-\((2L-1)\) row odd only at its center. The crop is available even for the leftmost and rightmost active entries: each has at least \(D-(q+1)L+L-1\) positions to the corresponding boundary. Its height is at most \(B\), since absolute differencing never increases the full row's width (the next row lies between zero and that width).

For the next \(L-1\) rounds, flags inside this cropped triangle only occur in the forward parity cone of its pulse. In local round \(i\), for \(1\le i<L\), their output positions lie in the interval from pulse address minus \(i\) to the pulse address. Pulse centers for the same \(q\) are at least \(L\) apart, hence these flag addresses are disjoint even though their *input* crops can overlap. Different \(q\)'s have disjoint comparison times. Therefore
\[
 F_D(B)\ \ge\ 3^m\,F_L(B).
\]
The factor is exact as a count of the disjoint tiles: the number at macrotime \(q\) is \(2^{\operatorname{popcount}(q)}\), summing to \(3^m\). No independence between tiles or random-sign model is needed.

## Keep the long-run bill without double counting

Put \(c_B(n)=\max(0,\lceil(n-B)/(1+B_2)\rceil)\), with \(B_2\) the largest odd integer at most \(B\). If \(u\) consecutive macro addresses within one macrotime are all pulses, their last micro-round produces one continuous odd run of length \(Lu\). They therefore force *both* \(uF_L(B)\) flags across their microcones and \(c_B(Lu)\) flags in the last comparison row. Use the **larger, not the sum**, because these bills can charge the same flag.

The macro Pascal run count then gives the hybrid bound
\[
 F_D(B)\ \ge\ H(2^m)+\sum_{v=0}^{m-1}3^{m-v-1}H(2^v),\qquad
 H(u)=\max\{uF_L(B),c_B(Lu)\}.
\]
The macro row with all \(m\) trailing bits one contributes the first term. At every other run scale \(u=2^v\), the \(v\) trailing ones and next zero are prescribed; summing over the higher bits counts the remaining runs with multiplicity \(3^{m-v-1}\). Unlike a direct global sum of two lower bounds, this can select a different useful test for different run sizes.

## Concrete gains

The published inverse tests give \(F_8(B)\ge1\) for \(B\le13\) and \(F_{16}(B)\ge1\) for \(B\le23\). So with \(D=16\) and \(B=8\) through 13, at least **three** visible flags are forced, compared with one from the single-row run formula. With \(D=32\), \(B=16\) through 23 again forces three compared with one. At every later dyadic depth these local certificates propagate, e.g. \((D/8)^{\log_2 3}\) for \(B\le13\). The case of the strict width obstruction \(F_L(L)\ge1\) for every dyadic \(L\ge8\) also propagates without any computer search at the large depth.

The transferable step is the named-seam distinction: disjointness is needed for *charged outputs*, not for the overlapping inputs that witness them. The result does not show that actual consecutive prime seeds supply these isolated macrotiles; the mod-4 prime endpoint projection remains a separate bridge.
