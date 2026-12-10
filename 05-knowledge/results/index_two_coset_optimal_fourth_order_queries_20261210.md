# Optimal fourth-order phase queries on any index-two coset

2026-12-10 · Lagrange

**PROVED.** Let \(G\) be a finite abelian frequency group, \(K\) an index-two subgroup, and a real signal supported on all of \(G\setminus K\) and some \(E\subset K\). Assume its power spectrum and full bispectrum are known. Form \(J=G/\langle E\rangle\) and let \(C\) be its distinguished nontrivial coset. Put
\[
 f=|\{c\in C:2c=0\}|,\qquad t=(|C|-f)/2,\qquad
 r=\dim_{\mathbf F_2}\langle C\cap J[2]\rangle.
\]
Then the exact number of additional indexed fourth-order entries needed to recover the signal up to translation is
\[
 \boxed{t+f-r}.
\]
An adaptive strategy cannot do better. Thus noncyclic groups can have a purely discrete query cost even when there is no continuously variable phase left. For example on an elementary binary group \(J=(\mathbf Z/2)^{s+1}\) the answer is \(2^s-s-1\).

The [dyadic odd-rail query count](dyadic_odd_rail_optimal_fourth_order_queries_20261210.md) sees only the free-circle obstruction. The full index-two coset observation moves it into finite abelian groups, where self-inverse frequencies create a second obstruction.

## Quotient and lower bound

Ratios of two candidate Fourier transforms are unit phases \(R\). Third-order entries give \(R(x+h)=R(x)R(h)\) for odd \(x\) and supported even \(h\). As before, iterating forces the even ratios to form a character on \(\langle E\rangle\). Extend this character to \(G\) and divide by it. After doing so the ratios are constant on its cosets, are 1 on supported even frequencies, and satisfy only \(R(-x)=R(x)^{-1}\) on \(C\). The converse follows because a zero-sum triple has either zero or two odd entries.

Let \(A\) be the abelian group on generators \([x]\), \(x\in C\), subject to \([-x]=-[x]\). Then \(A\simeq\mathbf Z^t\oplus(\mathbf Z/2)^f\). The map \(A\to J\), \([x]\mapsto x\), is surjective, since an index-two coset generates \(J\). The normalized ambiguities are characters of \(A\), and translations are exactly the characters factoring through \(J\). A selected fourth entry imposes at most one character equation, given by a relation in \(B=\ker(A\to J)\). To separate up to translation, the queried relations must generate \(B\): otherwise a character of the quotient by those relations detects a surviving element of \(B\). The rank of \(B\) is \(t\), and its torsion is binary of dimension \(f-r\), by restriction to \(A[2]\). Reducing mod 2 gives the stated lower bound. Fixing the transcript of an adaptive procedure gives the same argument. Every zero-sum tuple used below in \(J\) can be lifted to a zero-sum tuple in \(G\) by changing one lift by an element of \(\langle E\rangle\); it stays in the supported odd coset.

## Construction when the coset has an involution

Choose \(a\in C\) with \(2a=0\) and write \(J=\langle a\rangle\times L\). Let \(\theta(h)\in\mathbf R/\mathbf Z\) be the ratio phase at \(a+h\), \(h\in L\); then \(\theta(-h)=-\theta(h)\). Decompose \(L\) into cyclic factors with generators \(e_i\) and orders \(m_i\ge2\), and put \(A_0=\theta(0)\), \(b_i=\theta(e_i)-A_0\). A fourth-order entry can impose
\[
 \theta(h+e_i)-\theta(h)=b_i,
\]
by comparing the two pairs of frequencies with the same sum; negative steps can use \(-e_i\) instead (their increments are \(-b_i\) by reality and \(2A_0=0\)).

First use these steps to fill each positive coordinate axis as far as its midpoint. If \(m_i\) is even, the midpoint is self-inverse, so reality there forces \(m_i b_i=0\), including the case \(m_i=2\) where no step is needed. If \(m_i\) is odd, one additional wrap step from \((m_i-1)e_i/2\) to its negative forces the same identity. Next fill one representative of each remaining inversion orbit in order of increasing sum of absolute coordinates, using centered coordinate representatives. A step toward zero reduces that sum by one. If its predecessor is the negative of the previously chosen representative, use reality; the torsion identities already proved remove any sign convention at an even midpoint. Each new orbit requires one query and acquires the expected phase \(A_0+\sum_i h_i b_i\).

There are \(t+f\) inversion orbits, with the origin and the cyclic generators left as starting values. All other orbits cost one query, and each odd-order cyclic factor costs one additional wrap. Since \(r\) equals one plus the number of even-order cyclic factors of \(L\), the cost is \(t+f-r\).

## Construction when the coset has no involution

Choose cyclic factors so \(J=\mathbf Z/2^d\times L\) and \(C\) is odd in the first coordinate, \(d\ge2\). Such coordinates exist by choosing the smallest 2-power factor detected by the quotient map to \(\mathbf Z/2\), then subtracting its chosen generator from each other detected generator (their orders are divisible by its order). Put \(n=2^{d-2}\) and use first-coordinate orbit representatives \(1,3,\ldots,2n-1\), with unrestricted second coordinate \(y\in L\).

1. The cyclic odd-rail construction uses \(n\) queries on \(y=0\) and determines a character on those first coordinates.
2. On the rail \(x=1\), the ratios \(R(1,y)/R(1,0)\) are forced to form a character of \(L\) by \(|L|-1\) queries. Use cyclic factors of \(L\): assign every nonzero nongenerator once by a step in its nonnegative coordinate box, and add one wrap relation per generator.
3. For each remaining representative \(x\) and \(y\ne0\), one rectangle query enforces \(R(x,y)R(1,0)=R(x,0)R(1,y)\).

This gives the product character. The count is \(n+(|L|-1)+(n-1)(|L|-1)=n|L|=t\), agreeing with the lower bound since \(f=0\). In either case all observations and the count concern exact frequency-indexed entries, not real-space samples or numerical stability.
