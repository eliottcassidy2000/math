# Squaring the odd leg on the Pythagorean tree

**PROVED.** Put \(n\ge3,\ k=2^n,\ P=F_n=2^k+1,\ M=2k,\ D=k-n-1\).
Write \(w\) for minimum signed binary weight modulo \(P\). For a
primitive Pythagorean triple with odd leg \(a\), even leg \(b\) and
hypotenuse \(c\), define
\[
                T(a,b,c)=(a^2,2bc,b^2+c^2).
\]
The odd legs of the root orbit, reduced modulo \(P\), are exactly
\(x_j=3^{2^j}\bmod P\). At **any** vertex the last two weights obey
\[
 \boxed{(w(a^{2^{D-1}}),w(a^{2^D}))=(2,1)
 \iff P\text{ is prime and }a\text{ is a nonsquare unit modulo }P.}  \tag{1}
\]
The [earlier orientation and signed-weight calculation](fermat-early-pepin.md)
then forces the preceding weight to be at least 27 when \(n\ge33\).
The choice of the time \(D\) matters. Every \(P\) admits a \(2\to1\)
transition somewhere in the tree, including every composite \(P\).

Every finite branch prefix contains, for each prescribed \(h\), infinitely
many actual \(h\)-fold images under \(T\) whose histories modulo \(P\) agree with the root orbit,
including all \(h\) earlier steps. Thus a finite
prefix restriction alone cannot separate the marked history. The
results below leave open whether the root ever exhibits the indicated
collapse at \(n\ge5\).

## The tree isomorphism and the squaring operation

Use Euclid parameters \(u>v>0\), coprime and of opposite parity,
\((a,b,c)=(u^2-v^2,2uv,u^2+v^2)\). The three children in the
[Berggren convention of THM-4808](../01-canon/theorems/THM-4808-berggren-tree-is-non-backtracking-branch-character-pole-frame-every-modulus-obstruction-cusp-pairing.md)
are
\[
 U(u,v)=(2u-v,u),\qquad A(u,v)=(2u+v,u),\qquad B(u,v)=(u+2v,v).
\]
We call the last branch \(B\) to reserve \(D\) for time. On slopes
\(s=u/v\) they are \(2-1/s,2+1/s,s+2\). They map \(s>1\)
bijectively to \((1,2),(2,3),(3,\infty)\), respectively. Their
inverse steps reduce the numerator for admissible slopes, leaving
only the root 2. This is the ternary tree of primitive triples.

Set \(e=u+v,\ d=u-v,\ y=e/d=(s+1)/(s-1)\). This is a rooted
isomorphism to reduced odd-over-odd fractions \(y>1\) rooted at 3.
It exchanges the two outer branch functions and fixes the middle
one by substitution. Its inverse is \((u,v)=((e+d)/2,(e-d)/2)\).
In this model
\[
 T:(e,d)\mapsto(e^2,d^2),\qquad
 (u,v)\mapsto(u^2+v^2,2uv),\qquad y\mapsto y^2.
\]
The map on triples follows immediately. It is injective, and a
vertex lies in the image of \(T^h\) exactly when its odd leg
\(ed\) is a \(2^h\)-th power, since \(e,d\) are coprime. It is
not a one-edge step. On the [consecutive-parameter spine of THM-3334](../01-canon/theorems/THM-3334-berggren-parabolic-spine-gaussian-collision-torsor.md),
\(U^m(2,1)=(m+2,m+1)\). The odd leg is \(2m+3\), and \(T\)
sends \(m\) to \(2m^2+6m+3\). The actual root orbit has addresses
\[
                           U^{(3^{2^j}-3)/2}.
\]
The affine leg coordinate \(2m+3\) alone visits every residue once
per \(P\) consecutive spine vertices. The orbit samples only the
displayed addresses.

## Exactly which two terms square to one

Put \(i=2^{k/2}\bmod P\), so \(i^2=-1\) and \(\langle2\rangle\)
has order \(M\). We claim
\[
       w(z)=2,\quad w(z^2)=1
       \quad\Longleftrightarrow\quad z\in(1+i)\langle2\rangle . \tag{2}
\]
From two terms factor off a power of two, exchange the terms if
necessary, and absorb signs using \(2^k=-1\). A genuine pair gives
\(1\pm2^j\) with \(1\le j\le k/2\). Multiplication by a power of
two preserves weight. When \(j<k/2\), the ordinary square is odd,
strictly above 1 (the exception \(1-2\) has weight one), and at most
\((1+2^{k/2-1})^2<2^{k-1}+1\). Every odd weight-one representative
in \([1,P)\) other than 1 is at least \(P-2^{k-1}=2^{k-1}+1\).
Thus \(j=k/2\), and \(1-i=-i(1+i)\).
Conversely
\[
                  (2^t(1+i))^2=2^{2t+1+k/2}\pmod P.
\]
The exponent is odd, excluding a square of a weight-one input.
These \(M\) distinct inputs map two-to-one onto the \(k\) odd-exponent
powers of 2. For the oriented target \(2^{a_n}\) of the earlier
calculation, the two weight-two predecessors are
\(\pm2^{(a_n-1-k/2)/2}(1+i)\).

Apply (2) at time \(D-1\). An odd-exponent power of two raised to
\(k\) is \(-1\). Thus \(a^{(P-1)/2}=-1\) at every prime divisor
\(l\mid P\), forcing order \(P-1\) and hence \(l=P\).
Conversely for \(P\) prime a nonsquare \(a\) has order \(2^k\).
Its power \(a^{2^D}\) generates the unique subgroup of order \(M\)
and is therefore an odd-exponent power of two. The two exhibited
predecessors exhaust its square roots in the field, proving (1).
The root has Jacobi sign \((3/P)=-1\) because \(P\equiv5\bmod12\).

In fact the [preceding weight bound, §6](fermat-early-pepin.md)
applies at every vertex satisfying (1). Its lifting argument for
\(h=2\) needs just \(z^2=2^t(1+i)\) and \(w(z)\ge2\). Here
\(z=a^{2^{D-2}}\) has order \(4M\), excluding a single term.

The strict size estimate fails at \(P=17\), where \(3^2=-8\)
modulo \(P\) comes from \(j=1<k/2\). Here \(3=4(1+i)\bmod17\)
as well, so the classification survives. At \(P=5\) it fails,
since all units have weight one. At the composite \(F_5\)
the spine vertex \(U^{32767}\) has odd leg \(65537=1+i\) whose
square is \(2^{17}\bmod F_5\). That transition starts at time zero,
not \(D-1=25\).

## What a finite prefix and an infinite branch retain

Use words in chronological order. Inverse descent reads the **last**
letter first. Thus the slopes with a fixed terminal suffix fill the
admissible points of an open interval, by repeated branch inversion.
For any given \(h\), pull this interval in \(y\) back by
\(y\mapsto y^{2^h}\). Choose
\[
 d=(1+2P)^j,\qquad e\equiv3\bmod 2P,\qquad e\equiv1\bmod(1+2P).
\]
Then \(e/d\) meets the pulled-back interval for every sufficiently
large \(j\), since the step in the progression for \(e\) is fixed.
These coprime odd pairs start at \((e,d)=(3,1)\bmod P\), so the
entire modular trajectory agrees with the root.

A prescribed **initial prefix** needs a different argument.
In coordinates \((v,d)\) rooted at \((1,1)\), the matrices are
\[
    U=\begin{pmatrix}1&1\\0&1\end{pmatrix},\quad
    A=\begin{pmatrix}1&1\\2&1\end{pmatrix},\quad
    B=\begin{pmatrix}1&0\\2&1\end{pmatrix}.
\]
For \(J=\operatorname{diag}(2,1)\), the operation
\(R(C)=J^{-1}C^\mathsf{T}J\) reverses multiplication, swaps
\(U,B\), and fixes \(A\). It gives a word involution that turns
any fixed prefix into a fixed suffix. For a word matrix
\(C=\left(\begin{smallmatrix}p&q\\2r&s\end{smallmatrix}\right)\)
of determinant \(\delta=\pm1\), the original and reversed vertices
have the same \(e=2p+2q+2r+s\), while
\[
 d=2r+s,\qquad d'=2q+s,\qquad dd'=se-2\delta .
\]
In particular \(d'\) is the unique odd integer in \((0,e)\)
congruent to \(\pm 2/d\bmod e\). The two candidate residues are
complementary modulo the odd number \(e\), so only one is odd.

Fix the desired initial prefix and let \(I\subset(0,1)\) be the
open interval of \(d'/e\) for its reversed suffix. Put \(t=2^h\).
Choose \(d=3^j\), where \(j\) is an arbitrarily large multiple of
the order of 3 modulo \(P\). Thus \(d\equiv1\bmod P\). Put \(H=d^t\).
Pick an odd \(s\) prime to 3 with \(s/H\in I\), possible for \(H\)
large. Choose a sign \(\epsilon\) with \(2\epsilon\equiv s\bmod3\).
Then
\[
                       s e^t\equiv 2\epsilon\bmod H
\]
has a solution starting at \(e=1\bmod3\) because \(st e^{t-1}\)
is a unit at 3, so each successive ternary digit can be chosen
uniquely. Impose also \(e\equiv3\bmod2P\) by CRT. These solutions
are odd and prime to \(d\), and can be taken arbitrarily large.
At the vertex \(T^h(e,d)=(E,H)\), \(E=e^t\), the reversed coordinate is
\[
                d'=\frac{sE-2\epsilon}{H},\qquad
                \frac{d'}E=\frac{s}{H}-\frac{2\epsilon}{HE}.
\]
Indeed the displayed integer is odd and lies strictly between zero
and \(E\) for \(E\) large, and satisfies the unique residue condition.
Thus the reversed slope belongs to \(I\), proving the prefix claim.
Both constructions work simultaneously for any finite collection
of the Fermat moduli in scope by replacing \(P\) in the constructions
by their product.

For a fixed starting vertex the final run of \(U\)'s tends to
infinite length under iteration of \(T\), since \(y^{2^h}\to\infty\)
and \(U\) adds 2 to \(y\). This is a statement about the end of
each finite word. It does not assert convergence of their initial
prefixes. For \(h\ge1\) the image of \(T^h\) has limiting proportion
**zero** among vertices at increasing depth in every prefix, as the
modular count below shows. Thus an image may meet every prefix
infinitely often while having zero limiting proportion in each.

## The modular count at every prefix

For any odd \(N>1\), put
\[
 S_N=\{(u,v)\bmod N:\gcd(u,v,N)=1\},\qquad
 |S_N|=N^2\prod_{l\mid N,\ l\ {\rm prime}}(1-l^{-2}).
\]
The three linear branches permute \(S_N\). From any state a suffix
of just three runs \(B^r U^s B^t\) reaches \((2,1)\bmod N\).
First \(B^r\) changes \(d\) to \(d+2rv\). Choose \(r\) so this
is a unit, by avoiding at most one class at each prime divisor
and applying CRT. Then \(U^s\) adds \(sd\) to both coordinates
with the new \(d\), so make \(v=1\). Finally \(B^t\) makes \(u=2\).
Each run uses at most \(N-1\) letters. For \(N=P\) the first needs
at most \(\omega(P)\), the number of distinct prime divisors.
Indeed each such prime exceeds \(2k\) by the order of 2, whereas
\(\omega(P)\le k\). Each blocks at most one integer among
\(0,\ldots,\omega(P)\).

The resulting uniform random branch step is doubly stochastic.
All starts can reach the root in exactly \(L=3(N-1)+N\) steps
by padding the three runs at the root by \(U^{N-1}B^j U\), since
\(U^{N-1}\) reaches \((1,0)\) and \(B\) fixes it. Thus the
\(L\)-step rows have common mass at least \(3^{-L}\) at the root.
Subtract this mass and normalize. Total variation contracts by
at most \(1-3^{-L}\) per block. Hence extensions of **each** prefix
become equidistributed on \(S_N\). Also every state is reached
infinitely often on almost every infinite sequence of independent
uniform branches. Indeed reverse its route to the root using positive
powers for the inverse permutations, giving a fixed positive chance
per block from any starting state.

The change to \((e,d)\) is invertible modulo \(N\). For an odd
prime \(l\), the proportion of \(S_l\) with both coordinates squares,
including zero, is
\[
           \frac{((l+1)/2)^2-1}{l^2-1}=\frac{l+3}{4(l+1)}
           \le\frac38.
\]
By CRT the upper density of the image of \(T\) is at most
\((3/8)^s\) using any \(s\) distinct odd primes. This proves the
zero proportion asserted above.

At \(N=P\) the limiting proportion satisfying (1) is zero for
composite \(P\) and \((P-1)/(2(P+1))\) for prime \(P\). Indeed at a
prime each nonzero odd-leg residue \(ed\) has \(P-1\) preimages.
Requiring the particular oriented root target instead gives proportion
\((P-1)/(M(P+1))\) at a prime, since \(2^D=(P-1)/M\) leg residues
hit the target. These are proportions over all tree vertices. They
cannot replace the marked orbit test.

Finally the number of spinor states that agree with the root
modulo \(P\) **after** \(h\) iterations is exactly
\[
       \left(\prod_{l\mid P,\ l\ {\rm prime}}
                 2^{\min(h,v_2(l-1))}\right)^2.
\]
Indeed \(e/3\) and \(d\) must independently be \(2^h\)-th roots
of unity. Over each prime field use cyclicity, then lift each
simple root uniquely through the prime powers by the nonzero
derivative, and apply CRT. Already at \(h=1\) there are
\(4^{\omega(P)}\) spinor states. All their odd legs have Jacobi
sign \(-1\), since each is locally \(\pm3\) and each prime divisor
is \(1\bmod4\). The count equals four exactly at a prime. An odd
prime power of exponent greater than one cannot equal \(P\), since
an odd exponent divisor \(j>1\) would contribute an odd factor
\(1+x+\cdots+x^{j-1}>1\) to \(P-1\), and \(P\) lies strictly
between consecutive squares.

The [checker](../04-computation/experiments/fermat_spine_twins.py)
replays the tree and modular controls with exact integers.

    python3 -B 04-computation/experiments/fermat_spine_twins.py
    python3 -OB 04-computation/experiments/fermat_spine_twins.py

**FINITE-EXACT.** The controls include all 3,280 words through
length seven, three depths of the prefix construction for each of
40 prefixes at \(P=257\), and all 66,048 primitive states at that
modulus. They also check all sums of two powers modulo \(F_n\) for
\(1\le n\le8\) and the actual orbit at the specified time for
\(2\le n\le8\).
