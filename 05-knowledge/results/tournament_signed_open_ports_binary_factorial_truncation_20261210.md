# Signed open tournament ports have exact finite support at fixed binary precision

The [open Pfaffian port report](tournament_open_port_pfaffian_cofactor_matching_products_20261210.md) retains the skew-only weighted path sum before the scalar join. Its coefficients obey a size-dependent binary divisibility theorem, independently of the mod-16 identity for the endpoint-summed report.

On a set \(S\) of \(n\ge2\) vertices, fix distinct endpoints \(i,j\). For integer weights \(w_{ab}\) on each ordered comparison \(a\ne b\), let \(Q_{ij}\) be the sum of the products of step weights over every listing of \(S\) starting at \(i\) and ending at \(j\). If every \(w_{ab}\) is odd, put \(r=n-2\). Then
\[
 \boxed{\displaystyle
 v_2(Q_{ij})\ge r-\lfloor\log_2(r+1)\rfloor.}
\]
Use \(v_2(0)=+\infty\). This applies to the pure skew phase \(w_{ab}=A_{ab}\in\{\pm1\}\) of a tournament, not to the directed path count, whose zero weights are even. In particular, skew open ports vanish modulo 16 on every support of size at least 8. For each fixed precision, only bounded-size open subsets can contribute; large-subset signed information need not be represented at that precision.

## Expand selected comparisons, then contract their path pieces

Write \(w_{ab}=1+2b_{ab}\) and expand each path product. Group the terms by their \(k\) selected directed comparisons, rather than by the positions at which they occurred. Any contributing selection is a disjoint union of directed chains (including unselected singleton vertices as chains of length zero), on \(n-k\) blocks. It requires \(i\) to start its block and \(j\) to finish its block. If \(0\le k\le n-2\), these blocks must be different: a first block that is also last cannot coexist with any other block. For every admissible selection, exactly \((n-k-2)!\) mutually compatible full listings extend it, by permuting all blocks except the fixed first and last. No other comparisons are constrained by this summand. The contribution is therefore a multiple of \(2^k(r-k)!\). When \(k=n-1\) there is just one block and the contribution is divisible by \(2^{n-1}\). Legendre's factorial identity gives
\[
 \min_{0\le k\le r}\big[k+v_2((r-k)!)\big]
 =r-\max_{0\le t\le r}s_2(t)
 =r-\lfloor\log_2(r+1)\rfloor.
\]
The last equality holds because the smallest number with \(h\) binary ones is \(2^h-1\). If \(r=2^h-1\), the minimum is attained only at \(k=0\). In that case the *first* potentially nonzero port bit is universal:
\[
 Q_{ij}\equiv r!\pmod {2^{r-h+1}}
\]
for every odd weight system. It is the next bit that can carry comparison information. For example at five vertices \(Q_{ij}\equiv2\bmod4\), for every skew tournament and all distinct ports.

## Sharpness and an independent tangent-number check

For unrestricted odd ordered weights the bound is sharp at every size. In the variables \(b_{ab}\) the report is a multilinear polynomial. At any minimizing \(k\le r\), choose the selected comparisons to form a \(k\)-edge chain starting at \(i\), avoiding \(j\). Its coefficient is exactly \(2^k(r-k)!\). If every evaluation at \(b_{ab}\in\{0,1\}\) were divisible by one more factor of 2, the same would hold of every coefficient by the finite-difference extraction on the Boolean cube, a contradiction. For skew tournaments at the orders \(n=2^h+1\), the congruence above already proves sharpness for *every* tournament and every distinct endpoint pair.

For a check from a different perspective, in a transitive tournament take the first and last vertices as ports. The signed sum is the Eulerian polynomial of the \(r\) internal vertices at \(-1\). Its exponential generating function is \(1+\tanh x\), from the Eulerian generating function (inserting the largest label yields the Eulerian recurrence). For \(r=2m-1\) the absolute value is the tangent number \(2^{2m}(2^{2m}-1)|B_{2m}|/(2m)\). By [von Staudt–Clausen](https://dlmf.nist.gov/24.10.E1) its valuation is \(2m-2-v_2(m)\); for \(r=2^h-1\) this is exactly \(r-h\), agreeing with the universal port bit. The factorial contraction explains why the bit persists even after leaving the transitive class.
