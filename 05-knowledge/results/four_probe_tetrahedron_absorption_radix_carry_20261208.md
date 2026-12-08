# Four probes on a tetrahedron: absorption at the bottom, radix lift at the top

Continuation of the [integer bucket atlas](metagraph_natural_bucket_atlas_even_odd_20261208.md), the [harmonic sphere corner](harmonic_sphere_corner_tetrahedron_20261207/README.md), and the [earlier Collatz arithmetic audit](collatz_mod6_20260917_scaffolding_audit.md). This gives exact carrier changes, not a claim the four operations automatically coincide.

## The four metagraph probes and two tetrahedra

Let \(C\) complement the free chord bits of a fixed spine, and let \(R\) reflect their positions. They commute. The outer chord is fixed by \(R\), making \(Rt=Ct\) impossible. The user's four probes are therefore:

- \(B\): a blue line \(\{t,Ct\}\) with both presentations fixed by \(R\);
- \(M\): a mirror loop in the *reflection relation*, namely \(\{t,Rt\}\) after folding its endpoint by converse. It is not reflection exchanging the two ends of one physical complement line.
- \(K\): a black twin pair of literal complement lines, counted once;
- \(X\): among black twins joining two paired buckets, how many cross rather than go straight, measured in chosen converse sheets.

Each moving flag orbit is a literal four-set \(\{t,Ct,Rt,CRt\}\). Its six pairings are the three opposite-edge matchings of a tetrahedron: the \(C\)-edges are literal lines, the \(R\)-edges are mirror pairs, and the \(CR\)-edges are diagonals. At a blue orbit the \(R\)-direction collapses and only one two-ended line remains. On any collection closed under both moves, if \(M\) counts all moving mirror pairs after folding converse, then \(M=2K\) and the number of flags is \(2B+4K\). If mirror pairs are counted only when their two presentations are in the same **ordinary** class before merging, the count instead is \(2K_{\rm fixed,fixed}+K_{\rm fixed,paired}\). \(X\) is not another disjoint category: it refines \(K\), and \(X\) and \(K-X\) are exchanged by changing a sheet mark at one of two distinct paired endpoints. This is why cycle parity is needed if the marks are dropped.

There is also an actual tournament on the **four probes as four vertices**, as distinct from the tetrahedron on four flags. Use the prior [harmonic determinant construction](harmonic_sphere_corner_tetrahedron_20261207/README.md) with the explicit code
\[
(K,B,X,M)\longleftrightarrow(\infty,0,1,-1).
\]
For \(p\equiv3\bmod4\) orient a pair by whether the determinant of the two chosen homogeneous columns is a nonzero square. Take columns \((1,0),(0,1),(1,1),(-1,1)\) respectively. \(K\) is a source. The remaining fixed arrows are \(X\to B\to M\); the closing arrow \(M\to X\) occurs iff \(2\) is nonsquare. Thus for \(p=3\) it is a source plus directed triangle (three Hamilton paths, automorphism group \(C_3\), largest possible on four *unmarked* vertices). For \(p=7\) it is transitive (one Hamilton path and trivial automorphism group). The rule is a chosen concrete code, not an intrinsic relation among these four counts. Fixing all four role labels kills automorphisms in either model. The two disjoint switches of the [four-class square](disjoint_duad_square_six_vertex_bypass_20261208.md) can optionally produce the other two underlying classes as well.

## Literal f: off the diagonal it is absorption

Use left association and positive integer inputs. Read the literal equation as
\[
 f(A,1)+f(B,1)=f(f(f(A+B,1),A),B).
\]
Assume \(1\) is a two-sided identity, and \(f\) is commutative and nondecreasing in each variable in the usual order. Then \(f(x,y)\ge\max(x,y)\). Taking \(x=A+B\), the right side must stay equal to \(x\); any increase at an intermediate stage could not be undone. Hence \(f(x,A)=x\). Every pair \(x>y\ge1\) occurs this way by \(A=y,B=x-y\), so **\(f(x,y)=\max(x,y)\) off the diagonal**. On the diagonal monotonicity gives \(x\le f(x,x)\le x+1\) and \(f(1,1)=1\). The equation cannot read these tie values: all comparisons with the intermediate sum are strict. If associativity is also imposed, the promotion \(f(x,x)=x+1\) is permitted only at nonconsecutive indices. Necessity: comparing \((x f x) f (x+1)\) and \(x f (x f (x+1))\) requires \(f(x+1,x+1)=x+1\). Sufficiency follows by taking the maximum of three inputs: if unique, only a repeated lower value one below it can catch it, and that promotion forces the maximum to be idempotent; with repeated maxima both associations give the same promoted or unpromoted value. Thus any isolated set of tie promotions gives an associative solution. The simplest is \(\max\). If one asks for a unit-one f strictly increasing in the second argument, the original identity is impossible.

This is a concrete symmetric/asymmetric distinction: all unequal inputs forget the smaller one under literal f, whereas the untested diagonal is precisely where a new state can hide. It is not the multiplication-based fusion below.

## The multiplication-based fusion and the missing divisor address

For the intended mixed term use a second, pointed fusion
\[
F(A,B)=(A+1)(B+1)-1=A+B+AB.
\]
It is associative with identity \(0\), because \(1+F\) converts fusion to multiplication. Think of the four terms \(1,A,B,AB\) as the four buckets selecting neither, left only, right only, or both. The two independent choices have rank-one count matrix \(\left(\begin{smallmatrix}1&B\\ A&AB\end{smallmatrix}\right)\). In contrast, the converse-sheet count matrix \(\left(\begin{smallmatrix}s&c\\c&s\end{smallmatrix}\right)\), with straight count \(s\) and crossed count \(c\), has determinant \((s+c)(s-c)\). Its hidden difference is literally a second leg:
\[
(s+c)^2+(s-c)^2=2(s^2+c^2).
\]
At fixed total \(M=s+c\), symmetry means \(s=c\) and determinant zero (closest imbalance one if \(M\) is odd); maximum asymmetry puts all \(M\) on one alignment and gives determinant \(\pm M^2\). Reversing one sheet flips the sign but not the magnitude.

With \(N=A+B+2\), \(a=A+1,b=B+1\), the triangular identity is the actual cut of \(\binom N2\) pair slots:
\[
T(N-1)=T(A)+T(B)+ab.
\]
The unknown pair at fixed fusion is literally a divisor address of \(1+F\); both legs \(A+B,AB\) instead determine the unordered inputs by a quadratic. Its discriminant is \((A-B)^2\), and the remaining orientation mark picks its sign. This makes forgetting an operation measurable: at \(1+F=126=3^2\cdot2\cdot7\) there are six unordered positive factor pairs
\((1,126),(2,63),(3,42),(6,21),(7,18),(9,14)\);
exclude the first if both pointed factors must be nontrivial. The same sixfold ambiguity holds for every \(p^2qr\) by its divisor count, independent of the names of the primes.

At fixed \(N\) the cross rectangle is largest for equal or nearest sizes, since \(ab=(N^2-(a-b)^2)/4\), and smallest for \(a=1,b=N-1\). With strict \(A<B\), an even-\(N\) maximum is one below the equal-size maximum. At exact equality there are \(a\) fixed cells under transposing the \(a\times a\) cross rectangle and \(\binom a2\) exchanged pairs. This is a genuine square-to-triangular fold, not a claim that balanced sheet counts occur automatically on a symmetric block cut.

## A nontrivial g keeps the two coordinates

As stated, the integer equation \(g(A,B)=AB\,g(A,B)\) forces \(g=0\) for \(AB>1\); reducing modulo \(AB\) again gives only the zero fixed residue. Replace the fixed-point equation by the typed **lifting map** \(g_M(r,k)=r+kM\), \(0\le r<M,\ k\ge0\). This is a bijection onto nonnegative integers, with inverse Euclidean division. If \(M=ab\), refine the local coordinate as \(r=u+av\), \(0\le u<a,0\le v<b\). Or use simultaneous residue addresses mod \(a,b\): if \(d=\gcd(a,b)\), there are \(ab/d\) compatible pairs (equality mod \(d\)), each standing for \(d\) distinct residues mod \(ab\). Record one local fiber coordinate of size \(d\) before the unbounded carry. For equal factors \(a=b\), a whole \(a\)-choice coordinate is hidden by the two identical residue readings. For coprime factors, including the maximally unbalanced nonempty cut \(a=1,b=N-1\), no local coordinate is hidden. The carry remains independent. Maximum rectangle capacity and maximum independence are therefore different optimizations.

The loop among the four operations is exact at the operator level. Write \(T_M(x)=x+M,\ S_a(x)=ax\) on rational or real coordinates. Then
\[
T_M^k(r)=r+kM,\quad T_M^{k+\ell}=T_M^kT_M^\ell,\quad (T_M^k)^\ell=T_M^{k\ell},\quad
S_aT_bS_a^{-1}=T_{ab}.
\]
Multiplication changes the translation scale, addition advances the address, and exponentiation survives as iteration rather than as a power of the scalar address. For recursive reblocking \(k=v+bj\) gives
\(g_a(u,k)=g_{ab}(u+av,j)\).
Likewise ordinary multiplication uses the hidden carry explicitly:
\((r+Mk)(s+M\ell)=rs+M(r\ell+sk+Mk\ell)\);
extracting the further carry in \(rs\) gives the normalized digits. Pointed fusion supplies the new block size, and the typed lift, not the zero fixed-point equation, returns to the ordinary arithmetic.

## The projective 3+1 is a genuine two-scale test

For the four requested forms the quotient at \(0/0\), the quotient at \(\infty/\infty\), and \(0\cdot\infty\) are resolved by keeping one ratio of local coordinates. But at \(\infty-\infty\), set \(a=1/x,b=1/y,t=b/a\). Then \(x-y=(t-1)/(at)\). At an asymmetric first direction \(t\ne1\) the result is infinity. At the symmetric direction \(t=1\) the first mark no longer decides: with \(t=1+ka\) the value tends to \(k\). This is the physical second exceptional coordinate from the [archive's blowup model](harmonic_sphere_corner_tetrahedron_20261207/README.md); complex \(\infty+\infty\) has a corresponding exceptional direction \(t=-1\). It is not the same carry operation as Euclidean division. The exact shared principle is that first-order equality can hide a finite second coordinate, so removing that coordinate early makes a later evaluation impossible.
