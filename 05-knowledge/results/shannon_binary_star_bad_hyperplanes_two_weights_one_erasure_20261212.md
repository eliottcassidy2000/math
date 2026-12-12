# Fixed binary star probes: all bad hyperplanes, exact two-weight budgets, and one erasure

Use [Lagrange's fixed-star model and one-star formula](https://github.com/eliottcassidy2000/math/commit/6ebc5c19c2e3e29b49a6a9ada2de6a5ad01384b8) on \(n\ge2\) labeled old vertices. A star is a binary vector \(x\); repeated probe slots are allowed unless stated otherwise. The full-star gcd is the forced divisor \(D\). The question is universal recovery over all old alternating binary matrices, by gcd or its fault-tolerant valuation variant.

## Complete obstruction classification

Every nonempty zero set on the binary cube of an irreducible extra factor in a residual report is contained in one of these hyperplanes, and each listed hyperplane is itself the exact zero set of such a factor for a physical board:
\[
\begin{array}{c|c}
n\ {\rm even}& x\cdot w=0\text{ or }1,\quad w\ne0,\quad |w|\text{ even}\\
n\ {\rm odd}& x\cdot w=0,\quad w\ne0;\qquad x\cdot w=1,\quad |w|\text{ odd}.
\end{array}
\]
Consequently for even n the bank must affinely span the quotient by the all-ones vector. For odd n it must linearly span the cube, and if contained in an affine hyperplane its unique offset-one normal must have even weight. In particular an optimal n-probe odd bank is exactly a basis whose common offset-one normal has even weight. These criteria include nonoptimal-size banks.

**Upper direction.** Write the residual as \(M+x^\top N\), with \(M\) the reduced denominator of \(R\mathbf1\), \(N=MR\mathbf1\), \(R=(XI-B)^{-1}\) and \(\mathbf1^\top R\mathbf1=(n\bmod2)/X\). For a root \(\alpha\) of the proposed irreducible, if \(M(\alpha)=0\), then \(N(\alpha)\ne0\) by denominator reduction. Expand its coordinates in an extension basis; each nonzero binary coefficient vector gives a homogeneous equation, with even weight in even order because \(\mathbf1^\top N=0\). If \(M(\alpha)\ne0\), expand \(N(\alpha)/M(\alpha)\) in a basis containing 1. In even order every coefficient has even weight, giving an offset-one equation at the 1 coordinate or a homogeneous equation at another coordinate (if the zero set is nonempty the 1-coordinate coefficient is nonzero). In odd order any non-binary coefficient gives a homogeneous equation. If the vector is wholly binary, its dot product with \(\mathbf1\) is \(1/\alpha\), forcing \(\alpha=1\) and an odd-weight normal.

**Physical witnesses.** For zero offset and even \(w\ne\mathbf1\), choose a unit vector \(v\) outside its support. The alternating board \(B=wv^\top+vw^\top\) gives \(B\mathbf1=w\), \(Bw=0\), and \(N(0)=w\). For even \(w=\mathbf1\) take the zero board. In odd order with odd \(w\), use an alternating matrix zero on \(\langle w\rangle\) and invertible on \(w^\perp\) (a nondegenerate even-dimensional dot-product space, on which one may choose a nondegenerate alternating form). The pole's residue is exactly w, hence again the zero set at \(X=0\) is the stated hyperplane. For even order and even \(w\ne0\) at offset one, choose an invertible alternating matrix pairing \(w\) with \(z\) by \(\mathbf1^\top z\). Construct it on the plane of \(w\) and any \(v\) with \(\mathbf1^\top v=1\), then on a complementary even-dimensional space in \(\ker\mathbf1^\top\). This gives \((R\mathbf1)(0)=w\). Finally in odd order and for odd \(w\), put \(d=\mathbf1+w\) and \(B=dw^\top+wd^\top\). Here \(d\cdot d=d\cdot w=0\), \(w\cdot w=1\), \(B^3=0\), and \((I+B)w=\mathbf1\). Therefore \((R\mathbf1)(1)=w\), and \(X+1\) has precisely the required offset-one hyperplane as its residual zero set. All obstructions are thus attained at only \(X=0\) or \(1\).

## Exact fault margin and the single-erasure premium

The fault margin \(\delta\) of a chosen bank is the fewest slots outside any listed hyperplane. Ordinary gcd survives every s erasures iff \(\delta\ge s+1\). With up to e arbitrary wrong reports and s erased ones, take the \((e+1)\)-st smallest valuation for each irreducible of the reported polynomials (zero reports have infinite valuation). This procedure works universally iff \(\delta\ge2e+s+1\): at least \(e+1\) good reports still give the true minimal valuation, and at most e can lie below it. For sharpness erase up to s minimal reports for a realized hyperplane and alter up to e more to have higher valuation; when \(\delta\le2e+s\), at most e truthful reports remain at the minimum, or the order statistic is undefined. This is a statement about that trimmed gcd decoder.

For exactly one arbitrary erasure with distinct slots whenever possible, the minimum is \(n+1\) in odd order and \(n+2\) in even order. For odd n take a basis on an even-normal offset-one hyperplane and append its sum. The sum stays on that hyperplane and every n-subset is a basis, since the unique relation uses all \(n+1\) vectors. For even n homogenize quotient stars as \((\overline x,1)\) in dimension n. With \(n+1\) slots, one-erasure tolerance would force the only relation to involve all \(n+1\) vectors, impossible from their last coordinate. To attain \(n+2\), start with an affine basis and append the sums of two odd-sized subsets of its homogenized basis covering all n indices. Losing any original probe can then be repaired by one surviving extra, since there is only one erasure. For \(n\ge4\) choose two distinct triples covering four indices at n=4, and a partition into subsets of sizes 3 and \(n-3\) otherwise. At n=2 use repeats in the two quotient classes (all four literal stars may be distinct).

## Reading at only two Hamming weights

Assume two allowed weights, \(0\le a<b\le n\). If their parity is the same, no bank works, by the zero old board. For opposite parities:

* In even order the optimum is n probes.
* In odd order it is n probes if both weights are interior, \(1\le a<b\le n-1\). It is \(n+1\) if exactly one weight is an endpoint, and impossible if both are endpoints.

A non-extreme fixed-weight layer affinely spans its parity hyperplane, since swapping a chosen and unchosen site gives all differences \(e_i+e_j\). This proves the even case by adjoining any star at the opposite parity, then projecting to the quotient and selecting an affine basis. It also supplies the odd \(n+1\) endpoint upper bound without projection. The odd endpoint lower bound follows because a basis cannot use the zero vector, or, for endpoint n, no even-normal offset-one hyperplane contains \(\mathbf1\).

For the odd interior case try \(w=e_1+e_2\). On its offset-one hyperplane choose exactly one of sites 1,2 and a tail of weight \(a-1\) or \(b-1\). If at least one tail weight is interior among the \(n-2\) tail positions, its differences span the even tail; a cross-weight difference supplies the missing odd tail, and the first two sites can be swapped. This gives full affine span on \(x\cdot w=1\), hence an n-vector basis. The sole exception to the tail-interior argument is \(\{a,b\}=\{1,n-1\}\). Choose \(w\) of weight \(n-1\); the vectors \(e_i\) and \(\mathbf1+e_i\) for \(i\in\operatorname{supp}w\) are allowed and linearly span.

Matching-parity replay on all boards of orders two through five: 33,864 literal extension outputs, 4,650 nonempty irreducible zero-set containment checks, and all 74 predicted hyperplanes physically present. No arithmetic positivity claim is needed for this finite comparison result.
