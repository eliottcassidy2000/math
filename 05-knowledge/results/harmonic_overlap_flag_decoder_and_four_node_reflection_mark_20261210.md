# Ordered overlap flags and the four-node reflection mark

December 10, 2026. Use [the residue rank-flag idea](harmonic_hermite_small_characteristic_rank_flag_smith_decoder_20261210.md) to read local-to-global defects after testing any chosen family of subsets. In length three this identifies the precise four-node symmetry picked up by [Gauss's premature mode](https://app.slack.com/archives/C0CR5PHT4LR/p1796878941344109).

## The all-subset decoder

Let \(O=k[[t]]\), nodes \(x_i=t^w a_i\) with distinct \(a_i\in k\), jet lengths \(r_i\), and total \(N\). Let \(A\) be the global polynomial image and \(P_{\mathcal S}\) the data passing the polynomial test on every subset in a chosen covering family \(\mathcal S\) (the subsets need not be the same size). Let \(F_d\subset V=k^N\) be the span of rescaled Hermite columns of degrees \(0,\ldots,d\). For every subset \(I\), let \(F^I_b\) be the corresponding degree-\(\le b\) image just on that subset. Put \(G_b=\bigcap_{I\in\mathcal S}\operatorname{pr}_I^{-1}(F^I_b)\). For each \(d=0,\ldots,N-1\), define \(\beta_d\) to be the earliest \(b\) for which
\[
 \dim(F_d\cap G_b)-\dim(F_{d-1}\cap G_b)=1 .
\]
Then the exact orders of \(P_{\mathcal S}/A\), including zeros, are \(w(d-\beta_d)\).

Indeed multiply each original derivative data slot of order \(j\) by \(t^{wj}\). In each series coefficient of \(t^n\), the scaled global lattice then requires membership in \(F_{\lfloor n/w\rfloor}\). The scaled testing lattice requires membership in \(G_{\lfloor n/w\rfloor}\), because passing each restriction is coefficientwise. Choose \(v_d\in F_d\cap G_{\beta_d}\setminus F_{d-1}\). These form a simultaneous basis of the two filtrations: independence is triangular in \(F\), and the number born by level \(b\) telescopes to \(\dim G_b\). Thus the two lattices in that basis are given by multiples \(t^{wd}v_d\) and \(t^{w\beta_d}v_d\); since \(F_b\subset G_b\), the orders are nonnegative.

There is no Hermite inverse to compute. On the polynomial columns of degrees \(0,\ldots,d\), form a matrix of the coefficients of degrees \(>b\) of the remainders modulo \(\prod_{i\in I}(X-a_i)^{r_i}\), one family of rows for every tested subset \(I\). Then \(\beta_d\) is just the first \(b\) for which appending the degree-\(d\) column does **not** increase its rank. This applies in any characteristic and gives a complete joint readout of the overlap family in constant charts.

## Four equal jets of length three: an exact reflection criterion

Take four distinct \(a,b,c,d\), characteristic other than 2 and 3, and test all six pairs. The nonzero orders of the pairwise/global quotient are
\[
 \begin{cases}
 (1,2,3,4,6,6)w,&\text{one pair sum equals its complementary pair sum},\\
 (1,2,3,4,5,7)w,&\text{no such equality}.
 \end{cases}
\]
The first condition means the four positions are symmetric under reflection about their average. It is an equality of opposite edge marks in the complete four-site comparison board, not a change in any of the six valuations.

The pair tests through degree three already force global degree \(\le3\). To see this, fix a degree-\(\le3\) interpolant on two nodes and subtract it. At any other node a residual jet would have to be proportional both to the jet of \((X-a)^3\) and to that of \((X-b)^3\). Their value-to-first-derivative data are not proportional because the test node and \(a,b\) are distinct and 3 is nonzero. All residual jets vanish. At degree five the pair tests impose no conditions.

At degree four each pair \((x,y)\) contributes its coefficient of \(X^5\) in the degree-five remainder. For the degree \(5+j\) column that coefficient is
\[
 H_j(x,y)=[z^j](1-xz)^{-3}(1-yz)^{-3}.
\]
In lexicographic pair order, let \(D\) be the determinant of the six columns \(j=0,\ldots,5\). Then
\[
 D=-162\,\prod_{x<y}(x-y)^2
       (a+b-c-d)(a+c-b-d)(a+d-b-c)
\]
(the product is over the six pairs in the chosen label order). To verify the factorization, a transposition of labels permutes the six rows evenly, so \(D\) is symmetric. When two labels coincide there are at least two duplicate row pairs, proving divisibility by each squared difference. The quotient has homogeneous degree \(15-12=3\) and is invariant under translating all labels, since translating the \(H_j\) adds triangular combinations of earlier columns. Such a symmetric cubic over \(\mathbb Q\) is a scalar multiple of the centered third elementary symmetric function, proportional to the three opposite-sum differences above. Evaluation at \((0,1,2,4)\) gives \(-5598720\) versus \(34560\) for the displayed unsigned product, fixing the factor. This is an integer polynomial identity, hence reduces in any characteristic. Away from the reflection locus the first six columns are independent. The only extra degree-four mode is then born at column degree 11 instead of 5, shifting the last ordinary order \(6w\) to \(7w\).

On the reflection locus center the nodes at \(-u,-v,v,u\), with \(uv(u^2-v^2)\ne0\). Opposite rows split into even and odd \(j\). The odd columns \(j=1,3\) are independent on the two nonzero-sum row pairs: after dividing each row by its nonzero \(3m\), the two second entries differ by \(16uv/3\). There are only two odd rows, so \(j=5\) is dependent. The even columns \(j=0,2,4,6\) are independent on the four even rows. One check: put \(U=u^2,V=v^2,M=U+V,P=UV\); combine the two nonzero-sum rows by their mean and by their difference divided by \(2uv\). Together with the two zero-sum rows the four rows are
\[
\begin{pmatrix}
1&3U&6U^2&10U^3\\
1&3V&6V^2&10V^3\\
1&6M&15M^2+6P&28M^3+6MP\\
0&9&30M&63M^2-26P
\end{pmatrix}.
\]
Taking the difference of the first two rows, dividing by \(U-V\), and eliminating the second column leaves a two-by-two determinant \(3(U-V)^4\) and a pivot 3, hence a unit in the residue field. Therefore the first five columns are independent, \(j=5\) is dependent, and \(j=6\) independent of those five. Here the extra order shifts the \(5w\) slot to \(6w\), not the \(6w\) slot to \(7w\). This proves the exact two spectra over every allowed residue field.
