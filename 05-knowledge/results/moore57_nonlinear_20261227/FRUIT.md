# A dyadic perimeter excludes every integral fruit score

**PROVED.** Let $a,b,c$ be **positive integer sides** of a nondegenerate triangle with $a+b+c=2^k$, $k$ an integer. There is **no integer** $N$ satisfying
$$
 2^k(ab+bc+ca)=2(N+3)abc. \tag{1}
$$
For the [fruit interpretation](../fruit_tetrahedron_smith_20261206/TETRAHEDRON.md) the sides are pair sums of the fruit variables. Thus three positive integral fruits whose sum is a power of two never give an integral score. The [polygon reading](../../../research/torus-fruit-collatz.md) also needs a separate triangle check before applying this result.

Both guards matter. The bare equation admits $(a,b,c,k,N)=(1,1,1,2,3)$ without the perimeter constraint. On the degenerate boundary $(2,1,1,2,2)$ works even with the perimeter constraint. Indeed this is the only degenerate solution up to scale and permutation. Write the sides as $b+c,b,c$ with $b+c$ dyadic and $\gcd(b,c)=1$ after division. Integrality of $1+(b+c)^2/(bc)$ forces $bc=1$.

## Three marked parents

Set $L=2^k$. Equation (1) exactly expresses the barycentric relation
$$
 \ell_1+\ell_2+\ell_3-1=0,\qquad
 (\ell_1,\ell_2,\ell_3)=\frac{L}{2(N+3)}(1/a,1/b,1/c).
$$
The point with these coordinates is the weighted average of three marked vertices. Equivalently the rectangles of widths $a,b,c$ and respective heights $\ell_i$ have common area $a\ell_1=b\ell_2=c\ell_3=L/(2(N+3))$. For a triangle the normalized side lengths $a/L,b/L,c/L$ must each be below $1/2$. Their values are recovered by normalizing $1/\ell_i$ to sum one. The simplex alone forgets scale and integrality.

## Recover the simultaneous congruences

Divide the sides by their common gcd, necessarily a power of two, reducing $k$ and leaving (1) unchanged. Exactly one side, say $a$, is even. At each odd prime dividing any side, the highest valuation must occur at least twice. Otherwise $1/a+1/b+1/c$ would have negative valuation there. The third side is a unit at this prime by the perimeter. Assign its full prime power to the corresponding pair of sides. We obtain
$$
 a=s yz,\quad b=zx,\quad c=xy,\quad s=2^u\ge2,
$$
where $x,y,z$ are odd positive pairwise coprime integers, $y\le z$. The valuation tie alone fails already on sides $2,3,3$ of perimeter eight. At prime three the unit numerators do not cancel.

Clearing the reciprocal sum, its odd denominator condition is
$$
 xyz\mid x+s(y+z).
$$
In particular $x\mid y+z$. The perimeter gives $s\mid y+z$ as well. Write $y+z=srx$ with $r>0$. Then
$$
 2^{k-u}=yz+rx^2,\qquad yz\mid 1+s^2r . \tag{2}
$$
Here $k>u$ since the perimeter exceeds $s$, and $r$ is odd. This is an exact local-to-global test in the primitive variables. Conversely given the displayed factorization, coprimality, perimeter and (2), the score plus three equals $2^{k-u-1}(1+s^2r)/(yz)$, an integer.

## The triangle removes the last possibilities

The strict inequality $a<b+c$ gives $yz<rx^2$. Since $z\ge srx/2$ and $yz\le1+s^2r$,
$$
 sy<2x,\qquad xy\le 2s+\frac{2}{sr},\qquad
 y^2<4+\frac{4}{s^2r}\le5 .
$$
Thus $y=1$. Now $z=srx-1$ divides $x+s$ since $x(1+s^2r)=x+s+sz$. It follows that $srx\le s+x+1$. For $x=1$, $z=sr-1\ge r$ contradicts $z<rx^2$. For odd $x\ge3$, $(s-1)(x-1)\le2$ forces $s=2,x=3,r=1,z=5$. The would-be power of two in (2) is 14, impossible. Only the linear bound $a<b+c$ on the even side was used.

## What the arithmetic analogies preserve

The coprime addition in (2) would give, **CONDITIONAL** on the usual abc conjecture,
$$
 2^{k-u}\le C_\epsilon\,\operatorname{rad}(2rxyz)^{1+\epsilon}.
$$
Indeed $\gcd(yz,rx^2)=1$ by (2) and oddness. This bound alone leaves a variable radical. The proof above uses the extra divisibility and the inequality instead. See the [repository's abc guidance](../../reference/CORE-PAPERS-ABC-IUT.md).

The [marked polynomial gluing model](../../../research/absolute-shtuka-marked-polynomial-gluing-smith-seam.md) motivates keeping the actual residues after identifying equal valuations. Here the residue to retain is $x+s(y+z)$ in $\mathbb Z/(xyz)$, equivalently the three components under the simultaneous Chinese remainder isomorphism. For $2,3,3$ it is $7\bmod 3$. This is a concrete divisibility comparison. No theorem about absolute shtukas is invoked or deduced.
