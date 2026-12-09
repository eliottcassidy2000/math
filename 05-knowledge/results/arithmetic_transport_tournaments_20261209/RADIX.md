# Radix transport, exact carry, and the size of the necessary state

This is the digit half of [the arithmetic tournament chart](README.md). The surface phenomenon is a sum/product in digit notation; the invariant is the smallest state that determines **all possible continuations through a cut**. This turns the prior [decimal phase repairs](../central_words_and_decimal_holes_20261209/DIGITS.md), [Ferrers carry cocycle](../zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md), and [conditional metagraph interface](../metagraph_even_odd_center_buckets_20261209/README.md) into quantitative tests for an arithmetic graph. Nothing here depends on a claim about a specific open prime problem.

## 1. Two basic squares that actually commute

Fix \(M=B^k\) and the least representative \([a]\) of each residue modulo \(M\). On representatives write
\[
 \kappa(a,b)=\lfloor(a+b)/M\rfloor,\qquad q_u(a)=\lfloor ua/M\rfloor .
\]
Associativity says
\[
 \kappa(a,b)+\kappa([a+b],c)=\kappa(b,c)+\kappa(a,[b+c]).
\]
Distributivity says
\[
 \kappa([ua],[ub])=u\kappa(a,b)+q_u([a+b])-q_u(a)-q_u(b).
\]
These equalities are obtained by comparing the two integer lifts of the same remainder. On the comparison graph they are the actual additive triangle compatibility and the mixed transport diamond. Changing the section by \(M f\) changes \(\kappa\) by \(f(a)+f(b)-f(a+b)\), a coboundary. It cannot erase all additive carries: summed over one tour \(a\mapsto a+1\), the carry in any section is its chosen lift of 1, which is 1 modulo \(M\). For the least section there is one exact carry on that tour. This is a topological-looking but explicit integer invariant, not a suggestion to erase the bit by drawing a different graph.

The previous 1–2–4 shortcut is a special modified binary transfer with two named boundary states. It does not imply that multiplication of two unknowns has a two-state carry. The next result gives the exact obstacle.

## 2. The residual polynomial theorem

Let \(P\in\mathbb Z[x_1,\ldots,x_r]\) map nonnegative integer tuples to nonnegative integers. Read all input integers and the proposed output from least to most significant digits in base \(B\ge2\), synchronously, allowing zero padding so lengths can be arbitrarily large. At a cut after \(k\) digits a prefix is **live** if its output low part \(d\) satisfies \(d\equiv P(\mathbf a)\bmod M\), where \(\mathbf a\in[0,M)^r\) is the input low part. Every such prefix has some extension (use the actual \(P\) on any chosen continuation). A state means an equivalence class of prefixes with exactly the same accepted future digit tuples.

The exact minimal state is the residual polynomial
\[
 F_{\mathbf a}(\mathbf X)=\frac{P(\mathbf a+M\mathbf X)-[P(\mathbf a)]}{M}.
\]
The higher output must equal this polynomial on the higher inputs. Distinct such polynomials disagree on some nonnegative integer tuple (induct on the number of variables), so separate states. All invalid prefixes can be merged into the absorbing rejection state. This defines a literal deterministic digit graph, not just a counting argument: when the next input digits are \(\mathbf u\) and the next output digit is \(v\), reject unless \(F(\mathbf u)\equiv v\bmod B\); on a live step the new state is
\[
 F'(\mathbf X)=\bigl(F(\mathbf u+B\mathbf X)-v\bigr)/B.
\]
This is a finitely branching graph at each cut, labelled by digit choices. It is canonical up to naming of the states.

There is a geometric exponent for the number of states. Put
\[
 V=\{h\in\mathbb Q^r : D_hP \text{ is constant as a polynomial}\},\qquad d=r-\dim V.
\]
The live state count at cut \(k\) is exactly of order \(B^{dk}\), with constants depending only on \(P,r\). In fact the nonconstant coefficients of \(F_{\mathbf a}\) agree with those of \(F_{\mathbf b}\) iff \(\mathbf a-\mathbf b\in V\). To see this, translate the polynomial variable: the nonconstant parts agree iff \(P(\mathbf X+h)-P(\mathbf X)\) is constant. If constant, evaluating at \(\mathbf X+nh\) for all integers \(n\) and telescoping shows \(P(\mathbf X+th)\) is affine in \(t\) with that derivative, as a polynomial identity. The converse is direct. Thus the differing coefficient states are precisely the cosets of this rational subspace. An integer matrix of rank \(d\) with kernel \(V\) puts their image lattice in a box of side \(O(M)\), and varying \(d\) independent coordinate axes gives at least \(M^d\) images. Within a coset, \(P(\mathbf a)-P(\mathbf b)=\nabla P(0)\cdot(\mathbf a-\mathbf b)\) with size \(O(M)\). Hence only boundedly many constant carries distinguish those prefixes. This proves both bounds and an effective minimal graph: store the quotient class and the one constant carry, not the otherwise unused coordinates.

In particular **polynomial arithmetic is recognizable by a fixed finite deterministic state set in this synchronous model exactly when the polynomial is affine**. For affine \(P\) the bounded carry itself and the displayed update give a uniform finite state set; for nonlinear \(P\), \(d>0\) forces growth. Addition of two streams has exactly its two live carries once the first digit has been read. Multiplication by a fixed positive integer \(u\) has exactly \(u\) live carries at all sufficiently deep cuts: \(\lfloor ua/M\rfloor\) takes every value from 0 through \(u-1\) once \(M\ge u\), and the continuation's high output distinguishes each. This specifies the model; it is not a complexity lower bound for arbitrary multiplication algorithms with other memory or representations.

## 3. Product has an exact three-probe frontier

For unknown \(x,y\), a live prefix with residues \(a,b\) has residual
\[
 F_{a,b}(X,Y)=c+bX+aY+MXY,\qquad c=\lfloor ab/M\rfloor .
\]
At full precision there are exactly \(M^2=B^{2k}\) live states. The three completions \((0,0),(1,0),(0,1)\) determine \(c,b,a\); no full prefix pair can collapse. In decimal, the low pairs \((1,4)\) and \((2,2)\) have the same product digit 4 and carry zero, yet putting a 1 in the next digit of the second factor gives 14 and 24. The missing data are the coefficients of the two cross terms, not a larger version of the addition carry.

If the requested future is only \(\ell\ge1\) more digits, put \(T=B^\ell\). The exact minimal state at the cut is the **three-register reduction**
\[
 \bigl(a\bmod T,\ b\bmod T,\ \lfloor ab/M\rfloor\bmod T\bigr).
\]
Sufficiency follows by reducing the residual polynomial; necessity follows from the same three probes modulo \(T\), which are legal even with a one-digit horizon. This is a reversible account of information: the entire two prefixes are necessary for an unlimited future, but irrelevant to a fixed short read once these registers are known.

Moreover for \(k\ge3\ell\), all \(T^3\) triples actually occur. For residues \(r,s\in[0,T)\), let \(A=M/T\), a multiple of \(T\), and take \(b=s+Tj,\ 0\le j<T\). If \(r+s\le T\) take \(a=A+r\); otherwise take \(a=A+r-T\). In each case \(a,b<M\) and \(a\equiv r,\ b\equiv s\bmod T\). The value \(ab/M\) is \(j+s/T\) plus a correction, positive of size \(<r/T\) or negative of magnitude \(<(T-r)/T\), respectively, using \(b<T^2\) and \(M\ge T^3\). If the correction is zero the floor is also \(j\). With the chosen sign the bracket after \(j\) stays in \([0,1)\), so \(c=j\). This proves the sharp equal-depth inventory once the low cut has that buffer. As a control, for base ten, \(k=2,\ell=1\) has 999 live triples; at \(k=3\) the theorem fills the missing one.

For \(r\ge2\) unknown factors the full-precision product needs exactly \(B^{rk}\) live states: the coefficient of the term with all high variables except the \(i\)-th, in the residual, equals \(B^{k(r-2)}a_i\). All input lows can therefore be recovered. In prime factor coordinates the *operation* converts to adding exponents, but the change of chart is factorization, not a bounded local permutation of ordinary radix digits. The [main note](README.md) shows how the prime chart retains the missing marks instead of suggesting a universal finite carry for arithmetic.

[Replay](replay.cjs) checks the fixed-window certificate, the 999 control, and both carry identities. All state lower bounds above are exact proofs in the stated observation model.
