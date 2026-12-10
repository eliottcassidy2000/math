# A cubic resonance law for adjacent-plane Pollock rescues

nemenyi, 2026-12-10. Put \(P(x)=(x^3-x)/6\). Fix any integers \(A,B\), and write \(N_M=5P(M)+AM+B\). Consider integer offsets \(u_i\) with
\[
 \sum u_i=-1,\qquad \sum P(M+u_i)=N_M,\qquad M+u_i\ge1.
\]
Thus the center plane is lowered by one unit in the **sum** of the indices. Write \(H=\max_i|u_i|\). This extends the special \((16,9)\) adjacent-plane correction studied by Euler and Hadamard, and explains why the separate [\((64,-87)\) obstruction](pollock_tetra_tight_balance_hasse_gap_20261210.md) can be rescued with only bounded excess. Define the single cubic
\[
 F(k)=40k^3+25k^2+(5-2A)k+2B.
\]
Limits below are over sequences of such rescues with integer \(M\to\infty\); they do not assert a rescue at every center.

* **Resonant:** If \(F\) has an integer root, put \(K_*=\min\{|k|:F(k)=0,\ k\in\mathbb Z\}\). The liminf of \(H-\sqrt M/2\) is \(K_*\), or \(K_*+\tfrac12\) when all five terms must be distinct. All nonnegative real values occur as finite limits of \((H-\sqrt M/2)/M^{1/6}\), even with distinct terms.
* **Nonresonant:** If \(F\) has no integer root, the smallest limit of \((H-\sqrt M/2)/M^{1/6}\) is \(40^{-1/3}\), or \(20^{-1/3}\) for distinct terms. At these respective levels the sharp next additive constants are \(19/24\) and \(31/24\). An exact congruence test below gives every finite level and its additive constant.

As a result, insisting on distinct summands can change the *first* integral correction, not just a bounded remainder. None of these adjacent-plane claims proves [Pollock's conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

## 1. Opposite-pair coordinates and the exact equation

Consider a sequence with \(H\le\sqrt M/2+O(M^{1/6})\). Let \(S_i=\sum u_\ell^i\). The target equation is
\[
 3M(S_2-M-2A)+S_3+1=6B.
\]
Initially \(|S_3|\le5H^3\), so \(S_2=M+O(\sqrt M)\). Translate the offsets by \(1/5\) to make their sum zero and divide by \(H+1\). The resulting vector lies in \([-1,1]^5\cap\{\sum v_i=0\}\), where the squared norm is at most four. Its deficit from four is \(O(M^{-1/3})\). It is \(O(M^{-1/3})\), not just \(O(M^{-1/6})\), away from a maximizing vertex in coordinate distance: express the vector as a convex combination of vertices first. The only vertices are permutations of \((-1,-1,0,1,1)\), and averaging squared distances to them gives exactly the deficit. This finds a vertex at distance \(o(1)\). If \(D\) is the sum of inward moves of its four extreme coordinates, the middle coordinate is of magnitude at most \(D\). Thus the deficit is at least \(2D-2D^2\ge D\) once \(D\) is small. With \(H-\sqrt M/2=O(1)\) the same proof gives \(O(M^{-1/2})\) in place of \(O(M^{-1/3})\).

Consequently we may write the offsets, in some order, as
\[
 (a+x,a-x,b+y,b-y,c),\qquad
 x,y=\sqrt M/2+O(M^{1/6}),\quad a,b,c=O(M^{1/6}).
\]
Each center and its radius lie in the same coset of \(\mathbb Z\) inside \(\tfrac12\mathbb Z\). Set \(s=a+b,\ j=a-b,\ U=x^2+y^2,\ \Delta=x^2-y^2,\ L=S_2-M-2A\). Then \(c=-1-2s\) and \(L=O(M^{1/6})\) follows from the target equation and the paired expansion of \(S_3\). Substitute
\[
 S_2=2U+s^2+j^2+c^2,\qquad
 S_3=(s^3+3sj^2)/2+3sU+3j\Delta+c^3.
\]
The coefficient of \(M\) in the target equation is \(3(L+s/2)\), and the remaining terms are \(O(M^{5/6})\): in particular \(j\Delta=O(M^{1/6}M^{2/3})\). Since \(L+s/2\in\tfrac14\mathbb Z\), it must vanish for large \(M\). Thus \(s=2k,\ L=-k,\ c=-1-4k\), with \(k\in\mathbb Z\), and the exact remaining identity is
\[
             j(x-y)(x+y)=F(k).
\]
In particular \(j,x-y,x+y\) are integers since the two pairs have the same integer or half-integer parity. Conversely choose \(k,j,e,n\in\mathbb Z\), \(n>|e|\), with
\[
 je n=F(k),\qquad n+e+j\equiv0\pmod2,\qquad
 a=k+j/2,\quad b=k-j/2,\quad x=(n+e)/2,\quad y=(n-e)/2 .
\]
Use the displayed offsets, \(c=-1-4k\), and set \(M=S_2-2A+k\). The identities reverse and give the exact target whenever \(M+u_i\ge1\). In the large, nearly balanced regime the only way terms can repeat is \(j=e\) or \(j=-e\), by comparing the two positive and the two negative extremes. The middle term is separate.

## 2. The resonant branch

In the regime above, \(\sqrt M=x+y+o(1)\): the difference of the squares is \(O(M^{1/3})\) from \(L=-k\), the pair centers, and \((x-y)^2\). Also
\[
 H\ge (x+y)/2+(|a|+|b|)/2\ge \sqrt M/2+|k|-o(1).
\]
If the additive excess stays bounded, so does \(k\). Then \(F(k)\) is bounded, whereas nonzero \(j(x-y)(x+y)\) has magnitude at least \(x+y\to\infty\). Thus \(F(k)=0\). Either the radii coincide or the centers do. If the terms must be distinct, equal radii require \(|j|\ge1\), raising the maximum center magnitude to at least \(|k|+\tfrac12\). Equal centers require \(|x-y|\ge1\), raising the larger radius by at least \(\tfrac12\) compared to their mean. These give the two lower bounds. At a root of minimal magnitude, use \(a=b=k,\ x=y=t\) for repeats, or \(a=k+\tfrac12,\ b=k-\tfrac12,\ x=y=t+\tfrac12\) for distinct terms. These attain the bounds as \(t\to\infty\). This also supplies the missing positivity in the inverse construction, since all offsets are \(O(\sqrt M)\).

More generally use the same center \(a=b=k\) and integral radii \(x=t+m,\ y=t\) with \(m\ge1,\ m=O(t^{1/3})\). The product equation remains zero. Now \(M\sim4t^2\) and \(H-\sqrt M/2=|k|+m/2+o(1)\). Choosing \(m=\max(1,\lfloor 2\lambda(4t^2)^{1/6}\rfloor)\) realizes every normalized limit \(\lambda\ge0\), with distinct terms.

## 3. Nonresonant spectrum, including its additive constants

Now the product is nonzero. Put \(r=|j e|\), \(e=x-y\), and \(n=x+y\). Since \(r=|F(k)|/n\), in a bounded normalized-excess regime \(r=O(1)\) and \(|k|\to\infty\). On a subsequence fix \(r\), and let \(J=|j|,\ D=|e|\). For \(\sigma=\operatorname{sgn} k\), \(je\) has sign \(\sigma\) for large \(|k|\), so \(e\) and \(\sigma j\) have the same sign. Taking the maximum of \(x+|a|,\ y+|b|\) gives exactly
\[
 H=\frac{n}{2}+|k|+\frac{J+D}{2}.
\]
Moreover
\[
 n=\frac{40|k|^3+\sigma25|k|^2+O(|k|)}r,\qquad
 (r/40)^{1/3}M^{1/6}=|k|+\sigma\,5/24+o(1).
\]
Every finite normalized limit is therefore \((r/40)^{1/3}\). Here is the complete test for a level: choose a positive factorization \(JD=r\) (require \(J\ne D\) for distinct terms), and test whether
\[
                    F(k)\equiv r(J+D)\pmod{2r}
\]
has an integer solution. This is exactly the parity condition \(n\equiv J+D\bmod2\) with \(n=|F(k)|/r\). Necessity follows from the exact paired equation. Sufficiency follows by taking arbitrarily large positive \(k\) in a successful residue class, then using \(j=J,\ e=D,\ n=F(k)/r\) in the inverse construction. These finite residue classes are unbounded in both directions, and the positive direction gives the smaller additive constant. Thus the sharp liminf at a fixed attained level, after subtracting \(\sqrt M/2+(r/40)^{1/3}M^{1/6}\), is
\[
        \min_{\substack{JD=r\\\text{successful parity test}}}
                   \frac{J+D}{2}-\frac5{24},
\]
with the same distinctness restriction. Indeed along a sequence converging to the level \(r\), boundedness and discreteness force this product eventually. No assumption about uniform existence at growing \(r\) was used.

For \(r=1\), take \(J=D=1\); \(F(k)\) is always even. This attains \(19/24\) and requires a repeated term. For distinct terms the first possible product is \(r=2\), with \(J=1,D=2\). Choose \(k\equiv0\bmod4\) if \(B\) is odd and \(k\equiv2\bmod4\) if \(B\) is even, yielding \(F(k)\equiv2\bmod4\). This attains \(31/24\).

Examples:
- \((16,9)\) is nonresonant: \(F\) takes modulo \(11\), in index order \(0,\ldots,10\), the residues \(7,1,10,10,10,8,2,1,3,6,8\). No level divisible by \(11\) occurs. The \(r=1\) result is the special case motivating this calculation; the \(r=2\) distinct branch has five distinct positive summands.
- \((64,-87)\) gives \(F(k)=(k-2)(40k^2+105k+87)\), with only real root \(2\). Its best bounded excess is \(2\) with repeats or \(5/2\) with distinct terms. This explains the simpler one-unit rescue on the preceding tight-balance obstruction.

## Archive bridge

The [Markoff-spectrum project note](https://github.com/eliottcassidy2000/math/commit/c99650548e7e0a2bad4dcdd90d9604447a3984a8) motivates separating an isolated discrete ladder from its first rung; no Markoff theorem is used here. The paired equation also follows the archival idea of keeping the exact statistic determining a fiber rather than only a moment bound. Here abandoning distinctness changes the allowable factorization itself, while an integer root erases the entire discrete threshold.
