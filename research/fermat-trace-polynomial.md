# A single trace polynomial and a forbidden gap between repeats

**PROVED.** Use [the two trace coordinates](fermat-trace-pair.md) with \(n\ge3\), \(k=2^n\), \(m=k/2\), \(Q=2^m\), \(P=2^k+1\), \(L=2^{k-n-2}\). A repeat at date \(j\) means a coordinate of \(\Phi^j y\) equals the same coordinate of \(\Phi^{j+1}y\). The starting pair \(y\) can be any two trace-one elements of \(\mathbb F_Q\).

* Every repeat in **either** coordinate excludes repeats in **both** coordinates for the next \(\lfloor\log_3 m\rfloor\) steps.
* For each initial choice of which coordinate repeats, all but at most \(3^{H+1}-3-2H\) initial repeat states have no repeat in either coordinate at dates \(1,\ldots,H\).
* For \(n\ge33\) the first exclusion covers the next 20 steps on every orbit. The second covers at least the next **2,709,822,654** steps on a majority of repeat states.

Neither exclusion reaches the predicted date \(L\). We give a single-polynomial target there, including the formal derivative needed to distinguish the two coordinates.

## How many seeds have a repeat?

Put
\[
 \mathcal C=\{c\in\mathbb F_Q^\times:\operatorname{Tr}_m c=\operatorname{Tr}_m(1/c)=1\}.
\]
The [norm criterion](fermat-trace-pair.md#a-compulsory-repeat-in-one-coordinate) parametrizes the first-coordinate repeat set by \((c,1/c^2)\) and the second by \((1/c,c)\), each with \(c\in\mathcal C\). These sets are disjoint, since a common member would require the trace-one first coordinate to be one. The twisted swap \(D(u,w)=(w,u^2)\) exchanges the sets and commutes with \(\Phi\).

There is an exact elementary counting recurrence
\[
 |\mathcal C|=\frac{Q+1+K_m}{4},\qquad K_1=1,\quad K_{2s}=2\cdot 2^s-K_s^2,
 \qquad |K_m|\le2\sqrt Q.                                      \tag{1}
\]
Indeed with \(\chi_s(a)=(-1)^{\operatorname{Tr}_s a}\), let \(K_s=\sum_{x\ne0}\chi_s(x+1/x)\) on the field of size \(2^s\). Expanding the two trace-one indicators gives the count. In \(K_s^2\), group ordered pairs \(x,y\ne0\) by \(a=x+y,b=xy\). In \(K_{2s}\) use \(x\ne0\) and its conjugate \(y=x^{2^s}\). In both sums the contribution of a pair is \(\chi_s(a+a/b)\). Each \(a,b\) with \(b\ne0\) occurs twice altogether. The quadratic \(T^2+aT+b\) either splits distinctly, is irreducible, or has a repeated root counted once on each side. Summing over \(a\) leaves only \(b=1\), proving (1). The bound follows by induction since \(m\) is dyadic.

## Reciprocal trace and norm

Take a lift \(x\) of \((u,w)\) as in [the split](fermat-trace-pair.md#split-the-power-of-two-into-two-ordered-coordinates). Let \(\tau=1/x\). The field permutation on \(\tau\) is
\[
                   f(T)=T^3+T,\qquad f(Z+Z^{-1})=Z^3+Z^{-3}.
\]
For two roots with sum \(S\) and product \(V\), applying \(f\) to both gives the simultaneous update
\[
                 (S,V)\longmapsto
              \big(S(S^2+V+1),\ V(V+S+1)^2\big).                 \tag{2}
\]
Use \(\tau,\tau^Q\) for these roots. Then \(S=u/(u^2w)\), \(V=1/(u^2w)\). A first-coordinate repeat means \(V=1\), and a second-coordinate repeat means \(S=1\).

In particular for the second-coordinate seed \((1/c,c)\) the initial trace and norm are \((1,c)\). Define \(S_j(C),V_j(C)\) by (2) from the polynomial pair \((1,C)\), using the capital argument as an indeterminate. Every \(c\) in the seed set gives the primality test
\[
  \boxed{\quad P\text{ prime}\ \Longleftrightarrow\quad
     V_L(c)=1\quad\text{and}\quad S_L(c)\in\{c^{2^r}:0\le r<m\}.\quad}  \tag{3}
\]
Indeed when the reciprocal norm is one, its trace is the original first coordinate, so this is exactly the one-coordinate predictor.

Only the **one polynomial** \(S_j\) and its ordinary formal derivative are necessary:
\[
         V_j=C\left(S_j^2+S_j S'_j+C(S'_j)^2\right).          \tag{4}
\]
To see this, write \(R=f^{\circ j}\) and substitute \(C=T^2+T\). Then
\(S_j(C)=R(T)+R(T+1)\). Every power in \(R\) is odd, hence \(T R'(T)=R(T)\). Differentiation gives
\[
         R(T)=T S_j(C)+C S'_j(C).
\]
The product of this expression at \(T,T+1\) proves (4). In particular one can recover \(R\) from \(S_j\), compose it with itself and add the evaluations at \(T,T+1\) to obtain \(S_{2j}(T^2+T)\). Reducing the polynomial to its values on the seed set *before* differentiating may lose the required derivative.

## Each new trace factor is irreducible

**PROVED.** The degrees of \(S_j,V_j\) are \((3^j-1)/2,3^j\), respectively, by (2). Every quotient
\[
                      S_{j+1}/S_j=S_j^2+V_j+1
\]
is irreducible of degree \(3^j\) over the binary field.

Take \(\omega\) a primitive \(3^{j+1}\)-st root in the algebraic closure and put \(Y=\omega+\omega^{-1}\). The degree of \(Y\) is \(3^j\). Indeed the first positive \(r\) with \(2^r\equiv\pm1\bmod 3^{j+1}\) is \(3^j\), by \(v_3(2^{3^i}+1)=i+1\) from cubing, and the order of the image modulo signs divides \(3^j\). The same degree holds for \(Y+1/Y\) since the possible relative degree is at most two and \(3^j\) is odd.

Choose a nonzero root \(Z\) of
\[
                  (1+\omega)Z+(1+\omega^{-1})Z^{-1}=1 .
\]
The quantities \(T=Z+Z^{-1}\) and \(T'=\omega Z+(\omega Z)^{-1}\) add to one. Squaring that equation yields \(\omega Z^2+\omega^{-1} Z^{-2}=1/Y\), so \(TT'=Y+1/Y\). After \(j+1\) iterations of \(f\), the values at \(T,T'\) coincide. Thus \(Y+1/Y\) is a root of \(S_{j+1}\). It cannot be a root of the lower-degree \(S_j\), and its degree exhausts the quotient. This also exhibits a limitation. Beyond the initial factor \(C\), none of these factors has any root in the dyadic extension \(\mathbb F_Q\). The decision in (3) uses the norm and the **value** of the trace, not vanishing of the trace.

## Proof of the gap

It suffices to treat a new first-coordinate repeat. For a second-coordinate seed we require \(V_j(c)=1\), a polynomial condition of degree \(3^j\). At the formal value \(c=1\), the pair \((1,1)\) is fixed by (2). Removing this root leaves a polynomial of degree \(3^j-1\) since \(1\notin\mathcal C\).

For a first-coordinate seed start (2) at \((c,1)\). At \(j\ge1\) its norm has degree exactly \(3^j-1\). Indeed substitute \(c=T+T^{-1}\). The norm becomes \(R(T)R(T^{-1})\), whose greatest Laurent exponent is \(3^j-1\) since \(R\) is monic of degree \(3^j\) with linear coefficient one. Again a new repeat requires norm one. By the swap symmetry these bounds also cover a new second-coordinate repeat with either starting coordinate.

Every member of \(\mathcal C\) has degree exactly \(m\), since every proper subfield of \(\mathbb F_Q\) has even relative degree and its elements have trace zero. This excludes all the stated repeats when \(3^j\le m\). For a fixed initial coordinate and any positive \(j\), at most \(2(3^j-1)\) seeds give a repeat in either coordinate. Summing proves the bound.

For \(n\ge33\), \(m\ge2^{32}>3^{20}\). At \(H=2{,}709{,}822{,}654\) we have \(3^{H+1}<Q/16\), certified by \(3^{79335}<2^{125743}\) and \(125743(H+1)\le79335(2^{32}-4)\). By (1) the exceptional count is less than half the seed set. The argument still allows widely spaced repeats, including a synchronized one at \(L\).

## Reproduction

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/fermat_trace_polynomial.py`. The [checker](../04-computation/experiments/fermat_trace_polynomial.py) uses the [field arithmetic](../04-computation/experiments/fermat_trace_pair.py) from the pair test. It checks (4), trace reconstruction and irreducibility through \(j=6\), including the quotient of degree 729. For \(m=4,8,16\) the seed counts per coordinate are \(4,72,16272\), respectively. Both initial coordinates are tested at every seed through date six. At \(m=8\) exactly 16 of the 144 starts have a repeat at date two and exactly 16 at date five. No other repeat at dates one through six occurs in this finite experiment. The two inequalities certifying the large numerical cutoff are checked as integer comparisons.
