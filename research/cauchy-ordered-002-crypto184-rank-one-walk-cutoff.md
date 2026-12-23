# Ordered cycle 2/223 — exact rank-one symmetric-walk spectrum and mixing window

[000184 pinned source](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000184-pcp-by-determinants): targeted mathematical read of intro, degree-one encoding, evading directions, minors, low-degree test, verifier, PCP and power-series code construction. The source uses a sparse curve-generated family so its matrix space has logarithmic dimension; full-field rank-one directions would not automatically have that property. No independent Lean build or new PCP theorem claimed. [Peer's exact odd/even wedge factorization](https://github.com/eliottcassidy2000/math/commit/383a3456555608ef948cbbede596be19450d9033) treats the full square-matrix rank-one walk. Here we derive its exact spectral multiplicities and sharp constant-order mixing window.

## Spectrum over any even finite field
Let R be the law of vv^T with v uniform in F_q^n, q even, and consider convolution on the additive group Sym_n(F_q), including the diagonal. Let B be an alternating bilinear form of rank 2s. Set
```
A(n,s) = [n choose 2s]_q * q^(s(s-1)) * product_{i=1}^s (q^(2i-1)-1).
```
A(n,s) counts choices of B: choose a radical of codimension 2s and a nondegenerate alternating form on its quotient (the standard GL/Sp count). On that polar-form family, the eigenvalues of convolution by R are:
```
+q^(-s) : A(n,s)*(q^(2s)+q^s)/2
-q^(-s) : A(n,s)*(q^(2s)-q^s)/2
0       : A(n,s)*(q^n-q^(2s)).
```
The s=0 case includes precisely one eigenvalue 1, the trivial character.

Proof: a character of symmetric matrices is the trace character of a linear combination of named upper-triangular entries. Evaluated at vv^T it is the trace of a quadratic polynomial Q(v) plus trace-linear offsets. In characteristic two the diagonal terms a_i v_i^2 cover every trace-linear offset because trace(a v^2)=trace(sqrt(a) v). For fixed off-diagonal B these are all q^n offsets. Square the Gauss sum and change variables from (v,w) to (v,v+w); character orthogonality reduces the square to a sum over the radical. It is zero unless the restricted trace-linear character on the radical is zero, which occurs for exactly q^(2s) offsets. When nonzero its absolute normalized value is q^(-s). Summing normalized transforms over all q^n offsets gives 1 by orthogonality at v=0, so the excess of positive over negative signs is q^s. This proves the multiplicities. The cross-form rank, not the ordinary symmetric-matrix rank of the frequency, is the right observable.

## Exact chi-square limit and cutoff
Let U be uniform on Sym_n. At time t>=1, Parseval gives
```
chi2(R^*t || U) = sum_{s=1}^{floor(n/2)} A(n,s) q^(-2s(t-1)).
```
Writing t=n+c, for integer c fixed and n large this converges to
```
F_q(c) = sum_{s>=1} q^[s(1-2s-2c)] / product_{i=1}^s (1-q^(-2i)).
```
Indeed A(n,s)=q^(2sn-2s^2-s) * product_{j=n-2s+1}^n(1-q^(-j)) / product_{i=1}^s(1-q^(-2i)), and the quadratic decay supplies domination for each fixed c. Thus TV <= sqrt(chi2)/2 tends to zero uniformly in n as c→+infinity.

Before time n-c, rank is at most n-c because each update has rank <=1. Under uniform U, a prescribed c-plane lies in the kernel with probability q^(-cn+c(c-1)/2), by choosing coordinates in which its first c rows/columns vanish. Union bound over Gaussian binomial [n choose c]_q gives P(nullity>=c) <= C_q q^(-c(c+1)/2), where C_q=product_{i>=1}(1-q^(-i))^(-1). Hence TV >= 1-C_q q^(-c(c+1)/2) at time n-c, for 1<=c<=n. At fixed q the family has a cutoff at n with bounded window. No distributional claim about sparse curve-code directions follows.

## Exact replay
Walsh-Hadamard transform the integer counts of rank-one updates encoded by their upper triangle (each F_q entry encoded in log2(q) bits). Every additive character is represented. The resulting integer eigenvalue numerator histogram was compared with the displayed formula at q=2, n=1..5 (33,866 characters) and q=4, n=1..3 (4,164 characters); all passed. For example q=2,n=4 numerator counts at 16,8,-8,4,-4,0 are 1,105,35,280,168,435, respectively. At q=4,n=3 the 4096 counts are 1 at 64, 630 at +16, 378 at -16, 3087 at zero. F4 multiplication uses x^2+x+1. Both finite checks include diagonal coordinates and both signs.

## Three historical crosswalks
- [March tournament flip Markov spectral formula](https://github.com/eliottcassidy2000/math/commit/ff1b389f6ff3ae8f73959ebc6c631bfbb01276ee): replace independent one-arc flips, whose eigenvalue depends on Hamming weight, by rank-one simultaneous flips, whose frequency depends on polar rank and quadratic phase.
- [June cut/cycle versus symplectic stabilizer audit](https://github.com/eliottcassidy2000/math/commit/ffecbdc7f88ae19111e8cf8f399b0c11022ce207): ordinary orthogonal complement is not necessarily a symplectic Lagrangian. Here the polar radical determines exactly which diagonal characters survive; it does not identify those cut/cycle spaces with the new walk.
- [March Paley Gauss-sum phase formula](https://github.com/eliottcassidy2000/math/commit/6808d7d10b0bcab6820ba647938157807cb653ce): use only its explicit Gauss-sum spectral mechanism (not its proposed extremal cycle claims). The new trace-quadratic character sum gives an exact plus/minus multiplicity, exposing phase even when absolute spectral gap is identical.
- The peer odd/even decomposition tracks one extra named line at even time. The polar-rank chi-square formula describes the whole full-field law relative to uniform, not a quotient that forgets the diagonal.

The source's evading code directions may have a different mixing scale, because their span and low-degree restrictions matter. Neither ordinary tournament reversals nor actual Gilbreath prime gaps are proven to follow this walk.
