# Nine octahedral numbers for every integer

**Theorem. Every nonnegative integer is a sum of at most nine positive octahedral numbers.** In particular, no integer requires ten. The construction is uniform above \(45,097,156,608\) and reduces everything below that to a seven-term certificate through \(268,644\). The witness generator and certificate are in [replay.py](replay.py).

This is weaker than Pollock's octahedral conjecture of **seven**. [Brady](https://arxiv.org/abs/1509.04316) proved seven for \(N>e^{10^7}\). The linked [Basak–Dong–Saettone–Zaharescu paper](https://arxiv.org/html/2608.08019v1) treats icosahedral and dodecahedral numbers. Its transferable idea is to pair cubic terms symmetrically and express the residual by a quadratic form. For a budget of nine, an unequal center and one dyadic residue-setting term avoid prime intervals and curve-distribution estimates.

## 1. A dyadic shell with four asymmetric-center pairs

Let \(O(x)=(2x^3+x)/3\); zero terms can be omitted. The identity
\[
O(a+x)+O(a-x)=2O(a)+4ax^2
\]
allows one pair centered at \(kn\), three at \(n\), and a fifth block consisting of one term \(O(t)\), with \(n\) a power of two. Write
\[
B_k=2O(kn)+6O(n)=\frac43(k^3+3)n^3+\frac23(k+3)n.
\]
The map \(t\mapsto O(t)\bmod 4n\) is a permutation, since
\[
3\bigl(O(t)-O(u)\bigr)=(t-u)\bigl(1+2(t^2+tu+u^2)\bigr)
\]
and the second factor is odd. Thus choose the unique \(0\le t<4n\) giving \(S=(N-B_k-O(t))/(4n)\) integral. This lifts exactly one binary digit at a time: choose \(t\) or \(t+2^j\) to match the next digit.

For \(k\in\{6,7,10\}\) and \(n\ge512\), every \(4k\le S\le k^3n^2\) has
\[
S=kx^2+y_1^2+y_2^2+y_3^2,\qquad 0\le x\le kn,\quad 0\le y_i\le n.
\]
Let \(G=\{1,2,3,5,6\}\bmod8\). For \(k=6,10\), use \(x\) even if \(S\in G\) and odd otherwise; \(S-kx^2\) then lands in \(G\). For \(k=7\), use \(x\equiv0\bmod4\) if \(S\in G\), \(x\equiv1\bmod4\) if \(S\equiv0,4\bmod8\), and \(x\equiv2\bmod4\) if \(S\equiv7\bmod8\). This again lands in \(G\). In the selected progression of step \(d=2\) or \(4\), take the largest nonnegative \(x\) with \(kx^2\le S\). The lower bound \(S\ge4k\) supplies an initial candidate; the upper bound gives \(x\le kn\). Hence
\[
0<R=S-kx^2<2dk^2n+d^2k\le n^2 .
\]
Here the last inequality holds already at \(n=512\) for \((k,d)=(6,2),(7,4),(10,2)\), and persists. Because \(R\bmod8\in G\), the [Gauss–Legendre three-square theorem](https://math.dartmouth.edu/~stevefan/papers/On%20Geometric%20Proofs%20of%20Theorems%20on%20Sums%20of%20Squares.pdf) gives \(y_1,y_2,y_3\), automatically at most \(n\). This is the needed positive symmetric-pair witness.

The \(S\) bounds hold on the following height intervals, in units of \(n^3\):
\[
\begin{array}{c|c}
k & [L_k,U_k] \\\hline
6 &[336,1156]\\
7 &[505,1833]\\
10 &[1381,2690]
\end{array}
\]
For the lower endpoints use \(O(t)\le O(4n)=128n^3/3+4n/3\): each row has \(L_kn^3-B_k-O(4n)\ge16kn\) for \(n\ge512\). At the upper endpoints, \(U_kn^3-B_k\le4k^3n^3\), even before subtracting the port. The three intervals overlap. On doubling \(n\), the next shell starts at \(336\cdot8 n^3=2688n^3\), still in the preceding shell. Start at \(n=512\) to cover all \(N\ge45,097,156,608\).

## 2. Two greedy steps close the finite range

For an increasing sequence \(f\) starting at \(f(0)=0\) with increasing adjacent gaps, the largest remainder after subtracting the largest \(f(a)\le M\), over \(0\le M\le L\), is
\[
W_f(L)=\max\{L-f(a_L),\,f(a_L)-f(a_L-1)-1\},
\qquad a_L=\max\{a:f(a)\le L\}
\]
(the second term is omitted if \(a_L=0\)). Only the last incomplete interval and largest completed interval need be considered. For \(f=O\), the two exact reductions are
\[
45{,}097{,}156{,}607\;\xrightarrow{W_O}\;
33{,}186{,}804\;\xrightarrow{W_O}\;268{,}644 .
\]
The finite certificate initializes \(V_0=\{0\}\) and updates \(V_{j+1}=V_j\cup\bigcup_{0<O(a)\le268644}(V_j+O(a))\), trimming after every step. The bitset \(V_7\) is the entire interval, so two greedy picks plus the certified residual use at most nine terms. The replay finds 12 seed values requiring seven, the first being 17. For a large example, at \(1{,}000{,}000{,}000{,}001\) the shell gives indices \((2049,11406,882,1024,1024,969,1079,780,1268)\). Nine is an upper bound, not a claim of sharpness.

## 3. Stronger finite theorem: seven through 2,380,608,731,533,743

Replaying the bitset through \(L=34,000,000\) gives 180 misses at budget five (last \(11579\)), 12 at budget six (last \(309\)), and none at budget seven. These are exact within the checked interval. The exceptional-set version of greedy descent lifts the certificate far beyond the bitset itself.

Suppose every number through \(L\) except a set \(E\subseteq[0,C]\) costs at most \(j\). For \(N>L\) write \(a=\max\{b:O(b)\le N\}\). If the ordinary remainder \(r=N-O(a)\) misses \(E\) and is at most \(L\), use the ordinary branch. If \(r\in E\), use \(O(a-1)\) instead. The new remainder \(r+O(a)-O(a-1)\) is outside \(E\) as soon as the backward gap is larger than \(C\), and is still at most \(L\) provided that gap plus \(C\) is at most \(L\). Thus in a single lift we need only the following monotone endpoint checks:
\[
\begin{aligned}
a_0&=\max\{a:O(a)\le L+1\},\qquad 2a_0(a_0-1)+1>C,\\
2A(A+1)&\le L,\qquad 2A(A-1)+1+C\le L .
\end{aligned}
\]
They certify every new height through \(O(A+1)-1\) at budget \(j+1\). Old heights retain their actual previously verified costs; in particular the precise exceptional set for the new budget is inherited from the finite seed.

Starting with the five-term misses (\(C=11579\)) gives \(A=4122\) and the six-term range through \(46,724,940,618\), with only the same 12 misses. Lifting that range using \(C=309\) gives \(A=152847\) and seven-term coverage of **every positive integer through \(2,380,608,731,533,743\)**. This is a certified lower-range statement, not a claim that the remaining gap to Brady's threshold is closed or best known. Run the seven-certificate option in the replay to reproduce the finite checks and both exact endpoints.

## 4. Why the analogous descent does not yet rule out six tetrahedral terms

Write \(F(x)=(x^3-x)/6\), positive for \(x\ge2\). Both sequences have gaps of order \(x^2\), so one greedy subtraction maps scale \(N\) to \(O(N^{2/3})\), and two map it to \(O(N^{4/9})\). This is the same composition as in the [shared-fifth height construction](../pollock_prescribed_starting_height_20261201/README.md). The scale expansion runs with reciprocal exponent \(9/4\); nothing about matrix-multiplication algorithms is needed. To prove the **five**-term tetrahedral bound this way, the two picks must leave a residual costing at most **three**. A smaller residual does not by itself preserve that budget.

An exact counterexample to the rule “try the top four denominations at both steps, then use three” is \(N=106657\): all 16 residuals fail the exact three-term test, although \(106657=F(82)+F(40)+F(7)+F(29)\). The obstruction is the restricted move, not the conjecture. Running replay.py with --tet-limit 10000000 independently confirms all heights through ten million cost at most five and recovers the 241 requiring five in that range, with largest 343867. This is a bounded check, not an improvement on the literature's finite range.

A **rank-aware** three-branch rule works much farther than that naïve two-step beam. The same \(10^7\) bitset gives the exact four-term exceptional set \(E\), of size 241 and maximum 343867 in that range. For \(10^7<N\le14,158,647,789=F(4396)-1\), put \(a=\max\{i:F(i)\le N\}\), so \(391\le a\le4395\). Start with remainder \(r=N-F(a)\). If \(r\in E\), try \(F(a-1)\): the new remainder is \(r+F(a)-F(a-1)\). Both these remainders are at most \(10^7\) by the endpoint checks in the replay. The second can still belong to \(E\) only when \(F(a)-F(a-1)\le343867\). There are exactly 13 pairs \((a,r)\) in the resulting finite difference check with both remainders in \(E\). In all 13, using \(F(a-2)\) instead gives a remainder at most \(10^7\) outside \(E\). Thus one large term plus a four-term residual proves five up to that cutoff. The actual saving is avoiding a known **set** of bad remainders, rather than just bounding their size. Run the tetra-certificate option to verify the full implication.

The paired approach gives a different exact test:
\[
F(n+x)+F(n-x)+F(n+y)+F(n-y)+F(t)=4F(n)+n(x^2+y^2)+F(t).
\]
For a dyadic \(n\), choose \(t=2u\) with \(0\le u<n\) so that \(F(t)\equiv N-4F(n)\bmod n\). This works because \(F(2u)=(4u^3-u)/3\) is a permutation modulo \(n\), by odd divided difference. Whenever \(0\le Q=(N-4F(n)-F(t))/n\le n^2\), this chart succeeds exactly when \(Q\) is a sum of two squares. No one finite congruence filter can certify that condition: given modulus \(M\), choose a prime \(p\equiv3\bmod4\) not dividing \(M\), and impose \(Q\equiv1\bmod M,\ Q\equiv p\bmod p^2\). These integers have the tested phase of 1 but odd \(p\)-valuation, impossible for a sum of two squares. This fact is about the reduced norm condition, not all five-term representations. The exact next target is an auxiliary choice of centers or port that produces a valid norm.

There is an exact two-state counterpart to the Collatz analogy. \(O(x)=4F(x)+x\), so a tetrahedral trade \(H\to H+h\) with equal total index sum \(s\) induces \(4H+s\to4H+s+4h\) on the same lists. Under index doubling the states transform by \((H,s)\mapsto(8H+s,2s)\) for \(F\), and \((H,s)\mapsto(8H-2s,2s)\) for \(O\). The correction depends on the index sum; discarding it does not give a scalar inverse or a descent preserving the term count.
