# The anchored Singer cubic: complete fixed-characteristic classification

December 11, 2026. Continue [Euler's exact Singer obstructions](https://app.slack.com/archives/C0CR5PHT4LR/p1796949834045459) for the patterns in [Niu's search](https://arxiv.org/html/2604.25214v1), and [the first bounded-tower observation](https://app.slack.com/archives/C0CR5PHT4LR/p1796949870552399). This concerns the Desarguesian Singer construction, not general cyclic perfect difference sets or the full integer Sidon-extension problem.

**Theorem.** Fix a characteristic \(p\) and a positive dilation \(d\). The Singer line with initial marks \(0,d,3d\) can carry a fourth fixed mark \(nd\), for arbitrarily large \(q=p^k\) with primitive Singer parametrization, precisely at the following positive exponents:
\[
\begin{array}{c|l}
p=2 & n=2^j-1,\ j\ge1\\
p=3 & n=3^j,\ j\ge0\\
p\ge5 & n=1,\ 3 .
\end{array}
\]
Repeated exponents \(1,3\) in the statement merely echo the anchors. Moreover, in all three cases one can make the exact growing **\(d\)-grid** prefix up to exponent \(n\le q^\rho\), any fixed \(\rho<1/2\), consist of zero and those listed marks. Thus characteristic two has arbitrary growing Singer repunit prefixes, characteristic three the Frobenius powers, and no other fixed characteristic has a new fixed fourth mark on this anchored progression.

## The carry test for every exponent

Work in \(\mathbb F_{q^3}\), with a primitive class \(h\) in the projective quotient of order \(N=q^2+q+1\), and put \(x=h^d\) using a representative. For large \(q\), this has degree three and \(x^3\) is not scalar (its projective order is \(N/\gcd(N,d)>3\)). Its minimal polynomial is \(X^3-uX-v\) because \(x^3\in \langle1,x\rangle_{\mathbb F_q}\); both \(u,v\ne0\). In the residue basis \(1,x,x^2\), the \(x^2\)-coefficient of \(x^n\) is
\[
 C_n(u,v)=[T^n]\frac{T^2}{1-uT^2-vT^3}
 =\sum_{2i+3j=n-2}\binom{i+j}{i}u^i v^j .
\]
For \(n\ge2\) it vanishes identically in characteristic \(p\) iff \(m=n-2\) cannot be written as \(\sum_{\nu\ge0} s_\nu p^\nu\) with \(s_\nu=2a_\nu+3b_\nu\) and \(a_\nu+b_\nu\le p-1\). This is exactly the no-carry condition in Lucas's criterion, and the monomials for different \((i,j)\) are distinct. For a single digit the allowed set is \(\{0,2,3,\ldots,3p-3\}\), because fixed \(a+b=c\) gives the integer interval \([2c,3c]\), and these intervals touch or overlap.

For \(p\ge5\), every nonnegative \(m\ne1\) is representable by induction. If the lowest ordinary digit \(r\) is not 1 choose \(s=r\), unless the remaining quotient is 1, in which case choose \(s=r+p\). If \(r=1\) and \(m>1\), choose \(s=p+1\); if that leaves quotient 1, choose \(s=2p+1\le 3p-3\). At \(p=3\), the nonrepresentable integers are exactly \(3^j-2\) for \(j\ge1\): only digit 4 has residue 1, so that case reduces to \((m-4)/3\); the other residues have two consecutive choices of quotient and at most one is missing, by induction. At \(p=2\), the digit set is \(\{0,2,3\}\); every even integer is representable by the two consecutive choices, and an odd integer must reduce through \((m-3)/2\). The missing integers are exactly \(2^j-3\) for \(j\ge2\). Translating back to \(n\) and adding \(n=1\) gives the table.

## A nonidentity cannot persist in a fixed \(p\)-tower

If \(C_n\) is not the zero polynomial modulo \(p\), factor an extreme monomial \(u^Iv^J\). Solutions with units \(u,v\) are then controlled by a nonzero polynomial in \(\tau=v^2/u^3\), of degree at most \(\lfloor(n-2)/6\rfloor\), because consecutive possible \((i,j)\) differ by \((-3,2)\). If \(\tau\) is a root of degree \(r\) over \(\mathbb F_p\), the normalized element \(z=xu/v\) satisfies
\[
 \tau z^3-z-1=0.
\]
This cubic stays irreducible over \(\mathbb F_q\), so is already irreducible over \(\mathbb F_{p^r}\), and \(z\in\mathbb F_{p^{3r}}\). Since \(\mathbb F_{p^r}\subseteq\mathbb F_q\), the projective order of \(x\), equal to that of \(z\), divides \(p^{2r}+p^r+1\). But it is \(N/\gcd(N,d)\), which gives \(k\le r+\frac12\log_p(3d)\); when \(d=1\) strictly increasing projective orders give \(k=r\). This handles every nonidentity exponent, not just a specified residue class of \(n\bmod3\).

## Existence and the exact growing prefix

The projective trace-zero line contains \(q+1\) classes \(x\). Each nontrivial character of the projective group sums to absolute value \(\sqrt q\) there: lift it to \(\mathbb F_{q^3}^{\times}\) trivial on \(\mathbb F_q^\times\), expand the trace constraint by additive characters, and use the full-field Gauss sum of absolute value \(q^{3/2}\). The \(q-1\) identical nontrivial additive terms cancel the factor \(q-1\) used to count projective representatives, leaving \(q^{3/2}/q\). Order inclusion–exclusion gives \(q^{1-o(1)}\) of these classes of order \(N/\gcd(N,d)\), exactly the classes \(h^d\) for primitive \(h\). For such \(x\), its trace-zero cubic gives \(0,d,3d\) on the line \(\langle1,x\rangle\), and each zero-polynomial exponent in the table is legal.

For each other \(n\), the nonzero polynomial in \(\tau\) has \(O(n)\) roots, and each root accounts for at most three projective \(x\), since the normalized equation has at most three roots. Rejecting all accidents up to \(n\le q^\rho\) therefore removes \(O(q^{2\rho})\) classes, less than the primitive-compatible pool. Finally any projective line here gives a perfect difference set: a nonidentity projective multiplier \(g\) sends its two-dimensional vector subspace to a distinct plane (an element outside \(\mathbb F_q\) cannot preserve a proper nonzero \(\mathbb F_q\)-subspace of the degree-three field). The intersection has dimension one, giving exactly one ordered difference for \(g\). Taking ordinary representatives preserves Sidon and gives \(q+1\) marks in a window of length \(N\). The exact avoidance claim in this note is on the dilated grid, not on all intervening ordinary exponents.
