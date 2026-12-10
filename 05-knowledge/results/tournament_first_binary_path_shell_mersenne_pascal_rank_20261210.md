# The first visible binary shell has a complete Mersenne–Pascal decoder

The [sharp binary cutoff](tournament_signed_path_sharp_binary_content_all_orders_20261210.md) specifies an exponent \(e(n)\). This note identifies exactly what appears after division by \(2^{e(n)}\) and reduction mod two, how many independent bits the common-phase report retains there, and why every bit pattern actually occurs. In contrast to a generic linear lower bound, this is an exact image calculation on tournaments themselves.

Put \(M=\lfloor n/2\rfloor\), \(b=n\bmod2\), \(k=\lfloor\log_2 M\rfloor\), and define
\[
 \mathcal W(n)=\{\,2(M-h)+1:0\le h<M,\ s_2(h)=k\,\}.
\]
These are precisely the minimizing odd cycle lengths at order \(n\). Set \(j_w=n-w+1\) for \(w\in\mathcal W(n)\); the number of independent bits has the closed form
\[
 d(n)=|\mathcal W(n)|
     = k+1-\left\lceil\log_2(2^{k+1}-M)\right\rceil.
\]
For \(M=2^k\) only \(w=3\) is selected. At \(M=2^{k+1}-1\), there are \(k+1\) bits, with selected cycle lengths \(2^{r+1}+1\), \(0\le r\le k\). Indeed the \(h<M\) with \(k\) ones are exactly \(2^{k+1}-1-2^r\) with \(2^r\ge2^{k+1}-M\). Thus orders \(2M\) and \(2M+1\) have exactly the same length menu.

## The polynomial shell

Write \(L(t)=\sum_{a\ge1}t^{2^a-1}\) over \(\mathbb F_2\), and define the homogeneous polynomials
\[
 B_j(y,z)=[t^j]\frac{L(zt)/z}{1-yL(zt)/z}.
\]
Then in \(\mathbb F_2[y,z]\),
\[
 \boxed{\frac{S_Q-S_{\rm tr}}{2^{e(n)}}\bmod2
       =\sum_{w\in\mathcal W(n)}
            (c_w(Q)\bmod2)\,z^{w-1} B_{j_w}(y,z).}
\]
The lower-order binary shell has **no** disjoint multi-cycle packing terms. For such a collection with used size \(w\) and cardinality \(r\ge2\), use residual index \(j=n-w+r\). Its lower bound on valuation is \(w+v_2(j!)\). A single hypothetical odd cycle of length \(w-r+1\) has the *same* residual index and saves \(r-1\) powers of 2. This odd length is at least three and at most \(n\). Thus the multi-cycle term is always strictly above the first shell, including the cases with odd \(w\) and odd \(r\).

The normalized Eulerian factor \(E_j(y+z,y-z)/2^{v_2(j!)}\) reduces to \(B_j\), because first dividing by \(j!\) changes reduction only by an odd unit. To compute this reduction directly, put \(U(t)=(e^{2t}-1)/2\bmod2\). Its coefficients are nonzero precisely at powers of two, so \(U+U^2=t\). Thus the reduction of \(\tanh t=U/(1+U)\) is \(U^2/t=L(t)\). In other words each of the ordered composition parts contributing to a residual coefficient is forced to have Mersenne length. This explains the all-order form of the binary report without any Pfaffian expansion.

## Exact rank and constructive surjectivity

The polynomial \(B_j\) has highest \(y\)-degree term \(y^{j-1}\), with coefficient one, since \(L(zt)/z\) starts at \(t\). As the \(w\)'s are distinct, so are \(j_w-1\). Read the coefficients of \(y^{j_w-1}z^{w-1}\) in descending \(j_w\) and subtract the already known contributions. This is an explicit triangular decoder over \(\mathbb F_2\). It recovers exactly the selected cycle parities, not just their sum.

The [antipalindromic apex](tournament_oddcyle_parity_pascal_realization_and_integral_basis_20261210.md) realizes all parities for lengths available at \(n\) independently. For odd \(n\) use its exact-size construction. For even \(n\) append a universal source to one of order \(n-1\); the set of available odd lengths is unchanged. Projecting onto \(\mathcal W(n)\), we obtain every bit pattern in the stated polynomial shell. Hence its image has exactly \(2^{d(n)}\) elements, and \(d(n)\) bits are necessary and sufficient even with nonlinear encoding.

For illustration, at \(n=14\) or \(15\) the lengths \(3,5,9\) first become visible together: \(M=7\), \(k=2\), and \(h=6,5,3\). By contrast at \(n=16\) or \(17\) only length \(3\) survives at the new first shell. This collapse is caused by a change in the residual factorial's binary digit sum, not by any uniform restriction on the attainable cycle parities.
