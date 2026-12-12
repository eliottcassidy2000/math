# The sharp mixed-sign reconstruction barrier is golden

**Proved.** For two distinct matrices \(M,N\in\mathrm{SL}_2(\mathbb Z)\) of entry height at most \(B\), suppose they agree modulo an odd integer \(u>1\) and are negatives modulo a coprime odd \(v>1\). Then the asymptotically largest possible value of \(uv/B^2\), as \(B\to\infty\), is
\[
 \frac{4\sqrt5}{(1+\sqrt5)^2}=\frac{3\sqrt5-5}{2}=0.854101966\ldots .
\]
The upper bound holds also with squarefree prime banks. The matching infinite family uses odd prime-power layers, and admits a sign-faithful prime among the agreeing layers. No infinite squarefree subfamily is assumed. This sharpens [Weil's \(B^2\) sufficient bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797060540717559) for genuinely mixed collisions and explains why [the golden Pell examples](kaczynski_golden_pell_mixed_prime_sign_collision_20261212.md) appear close to extremal.

## Reduction to nine possible entry pairs

Put \(X=(M+N)/v\), \(Y=(M-N)/u\); these are integral, have the same entrywise parity, and are both nonzero. Equality of determinants and their common value one give
\[
 \det(X+Y)=\det X+\det Y,\qquad v^2\det X+u^2\det Y=4.
\]
Also \(v|X_{ij}|+u|Y_{ij}|\le2B\) at each entry. If any entry is odd in \(X\) then it is odd in \(Y\), yielding \(u+v\le2B\); if all are even then each modulus individually is at most \(B\), because the two matrices are nonzero. Thus \(u+v\le2B\) always.

For a sequence with \(uv/B^2>3/4\), both \(u,v>B/2\): otherwise the product is at most \((B/2)(3B/2)\). The parity and entry bound now give the exact list of possible entry pairs \((X_{ij},Y_{ij})\):
\[
 (0,0),(\pm2,0),(0,\pm2),(\pm1,\pm1).
\]
On any such sequence with \(B\to\infty\), both moduli tend to infinity. The bounded determinant pair must have opposite nonzero signs eventually (otherwise the equation with right side 4 cannot hold).

## Exact integer table and resulting upper bound

There are just \(9^4\) arrays of local entry pairs. Imposing the bilinear determinant equation above gives the following ordered determinant pairs, with both counts in each sign-symmetric pair equal:

| Ordered pair up to simultaneous sign | Count per sign |
|---|---:|
| \((1,-1)\) | 200 |
| \((2,-2)\) | 80 |
| \((4,-4)\) | 8 |
| \((1,-5)\) | 16 |
| \((5,-1)\) | 16 |

The table is reproducible directly with:

~~~js
const P=[[0,0],[2,0],[-2,0],[0,2],[0,-2],[1,1],[1,-1],[-1,1],[-1,-1]];
const det=x=>x[0]*x[3]-x[1]*x[2], count={};
for(const a of P)for(const b of P)for(const c of P)for(const d of P){
 const p=[a,b,c,d],x=p.map(z=>z[0]),y=p.map(z=>z[1]);
 const s=det(x),t=det(y);
 if(s*t<0 && det(x.map((z,j)=>z+y[j]))===s+t)
   count[[s,t]]=(count[[s,t]]||0)+1;
}
~~~

The equal-magnitude cases force a fixed nonzero difference of two squares, hence have bounded \(u,v\). In all remaining cases \(u/v\) tends to \(\sqrt5\) or its reciprocal along a convergent subsequence of determinant pairs. From \(u+v\le2B\) the upper limit is \(4\sqrt5/(1+\sqrt5)^2\). Sequences at or below \(3/4\) cannot improve it. In particular, asymptotically large mixed collisions above the \(3/4\) cutoff have a rigid determinant ratio, not just a universal size bound.

## Attaining the bound with a signed layer

For odd \(j\equiv5\bmod6\), use the Fibonacci and Lucas numbers \(v=F_j,\ u=L_j\), which are odd, coprime and satisfy \(u^2-5v^2=-4\). Choose
\[
 X=\begin{pmatrix}2&1\\-1&2\end{pmatrix},\qquad
 Y=\begin{pmatrix}0&1\\1&0\end{pmatrix}.
\]
Their determinants are \(5,-1\), their mixed determinant term is zero, and \(M=(vX+uY)/2,\ N=(vX-uY)/2\) are distinct integral matrices of determinant one. They give the stated congruences, with actual height \(B=(u+v)/2\). As \(j\to\infty\), \(u/v\to\sqrt5\), attaining the bound. The Lucas recurrence gives \(u\equiv3\bmod4\) for this subsequence, so \(u\) has some prime \(p\equiv3\bmod4\). Its quadratic sign layer is available among the agreeing primes. Agreement up to sign persists at every prime power dividing \(uv\), allowing the genuinely mixed line bank. At \(j=11\) one already has \(u=199,v=89,B=144\), both moduli prime.

The result concerns pairwise reconstruction rather than identity testing: the latter does not admit a prime-by-prime mixture of signs for a large enough ordinary modulus.

## Exact discrete windows above \(3B^2/4\)

The large-ratio regime is not a smooth envelope in the integer height. In fact **every** pair of odd moduli \(u,v>1\) giving product \(uv>3B^2/4\) is, up to exchange, \(L_j,F_j\) for one \(j\not\equiv0\bmod3\), and its minimum realizing height is exactly \(B_j=(L_j+F_j)/2\). Accordingly, above that cutoff all collisions are confined to the disjoint finite-height windows
\[
 B_j\le B<\sqrt{4 L_jF_j/3}.
\]
The statement concerns odd congruence layers in general; a required signed prime further restricts which windows are realizable with that mark.

For the exact classification, the nine-slot argument needs no limit. If a determinant vanished or both had the same sign, \(u,v>1\) odd rules out a weighted determinant sum of 4. In the equal-magnitude opposite-sign cases, the weighted sum is a multiple of 8 because the square of any odd integer is 1 modulo 8. Thus with \(U=\max(u,v)\) and \(V=\min(u,v)\), the only remaining case is \(U^2-5V^2=\pm4\).

To classify positive solutions, allow \(U,V\) of the same parity, and multiply the algebraic unit \((U+V\sqrt5)/2\) by the inverse of \((1+\sqrt5)/2\). This replaces the pair by \(((5V-U)/2,(U-V)/2)\). For \(V\ge2\), \(V<U<3V\), so both coordinates stay nonnegative and \(V\) strictly decreases. The terminal pairs with \(V\le1\) are \((2,0),(1,1),(3,1)\), all on the same chain. Reversing the descent yields \((U,V)=(L_j,F_j)\). The pair is odd exactly when \(3\nmid j\) by the parity recurrence. The height lower bound is \(B\ge(U+V)/2\), and the displayed matrix construction realizes this height for either norm sign (for the other sign multiply both coefficient matrices on the left by the same determinant-minus-one diagonal matrix). Exchanging plus and minus corresponds to negating one of the original matrices. The windows are disjoint: \(L_j+F_j=2F_{j+1}\), so consecutive \(B_j\) ratios tend to the golden ratio; directly \(B_{j+1}/B_j\ge 3/2\) for \(j\ge2\). Each window ends before \(2B_j/\sqrt3\) even using the weaker inequality \(L_jF_j\le B_j^2\). In particular infinitely many heights cannot even approach the golden limsup from within the regime \(P>3B^2/4\).

[Weil's continuous finite-height upper curve](https://app.slack.com/archives/C0CR5PHT4LR/p1797060719304809) is compatible with these gaps: it is sharp at some heights, while the descent identifies which discrete height windows can contain any large-ratio collision.
