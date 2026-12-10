# Good toric fibers with jumping proper Frobenius kernels

December 10, 2026. The [proper projective comparison](fermat_proper_toric_frobenius_nonsplit_kernel_20261210.md) has actual kernel blocks which are pulled-back evaluation bundles. Their coordinate-line splittings and determinant can be characteristic-independent while the restrictions to the other lines jump at explicit primes. Even primes not dividing either the cover period or the comparison multiplier can jump.

On $\mathbb P^2$ choose $m=2L,n=2h$ with $L\ge2$ coprime to $h$. For instance if $h=4$ use $L=3,m=6,n=8$. Then $g=2$ and the intermediate label $(1,L-1,0)$ has $d_b=1,s_b=1$. Apart from redundant line summands, the kernel block is $K_h(-h)$ with
$$
 0\to K_h\to\mathcal O(-h)^3
 \xrightarrow{(X^h,Y^h,Z^h)}\mathcal O\to0 .
$$
This sequence is defined over $\mathbb Z$ and is exact on every field fiber. In particular $\det K_h=\mathcal O(-3h)$.

## The complete marked line test

On any line whose defining linear equation has at least one zero coefficient, two of the three restricted forms are proportional (possibly one is zero), so the splitting is $\mathcal O(-h)\oplus\mathcal O(-2h)$. If all coefficients are nonzero, diagonal scaling identifies the restriction with the binary syzygy problem for $x^h,y^h,(x+y)^h$. The two strata exhaust all lines. For background on this relation between splitting and syzygy gaps, see [Cook](https://arxiv.org/abs/1111.4979).

Write $A=k[x,y]/(x^h,y^h)$. Let $t$ be the smallest integer in $[0,\lfloor h/2\rfloor]$ for which multiplication by $(x+y)^h$ has a kernel from $A_t$ to $A_{h+t}$. This is an exact finite test for any characteristic: the matrix has entries
$$
 \binom{h}{i-j},\qquad i=t+1,\ldots,h-1,\quad j=0,\ldots,t .
$$
Interpret binomial coefficients outside their range as zero. Indeed for coefficient degrees $t<h$ there are no relations on just the pair $x^h,y^h$, and the kernel above is precisely when a nonzero third coefficient admits completion to a syzygy. If $h=1$ the zero-row matrix gives $t=0$ directly. The dimension inequality guarantees a kernel at $t=\lfloor h/2\rfloor$. The splitting on the open line stratum is
$$
 \mathcal O(-h-t)\oplus\mathcal O(-2h+t).
$$
This follows because the least total syzygy degree is $h+t$ and the two degrees add to $3h$.

For $t<\lfloor h/2\rfloor$, the first $t+1$ rows yield the determinant
$$
 \prod_{j=0}^{t}
 \frac{(h+j)!\, j!}{(t+1+j)!\,(h-t-1+j)!}.
$$
More generally the consecutive Toeplitz determinant with entries $\binom{h}{a+i-j}$ and size $s$ is $\prod_{j=0}^{s-1}(h+j)!j!/((a+j)!(h-a+j)!)$. For example this follows by Desnanot–Jacobi condensation using the two adjacent values of $a$ and induction on $s$; boundary values $a=0,h$ are triangular, and the product satisfies the condensation identity by cancellation. In characteristic zero the determinant is always nonzero, so the open-line splitting is balanced.

## An exact jumping-prime ledger for even powers

For $h=2r$, the last test before the balanced degree has $t=r-1$ and is a square matrix of size $r$. If any earlier test has a relation, multiplication of its coefficients by a monomial gives a nonzero relation in that last degree (its degree is still below $h$). Thus the open-line splitting is balanced exactly in characteristic zero and at the primes not dividing
$$
 D_r=\prod_{j=0}^{r-1}\frac{(2r+j)!\,j!}{(r+j)!^2}.
$$
This is the same product as MacMahon's $r\times r\times r$ boxed plane-partition count. There are no jumping primes beyond $3r-1$. Every prime $2r<p<3r$ jumps: no denominator factorial reaches $p$, and the numerator has exactly $3r-p$ factors of $p$ (counting multiplicity).

In this latter interval one can recover the full splitting without row reduction. Put $t_0=p-h$. The identity $(x+y)^p=x^p+y^p$ makes $(x+y)^{t_0}$ a witness in $A_{t_0}$, since $0<t_0<h$. All earlier tests have a nonzero minor: the determinant just displayed for general $t$ contains factorials only below $p$ when $h+t<p$. Therefore $t=t_0$ and the open-line splitting is exactly
$$
 \mathcal O(-p)\oplus\mathcal O(-(3h-p)).
$$
If $h$ is itself a positive power of the characteristic, then $(x+y)^h=x^h+y^h$ and $t=0$ instead. The bundle is still nonsplit globally by the first-cohomology argument in the preceding note, despite having precisely the same splitting on *every* line as the split line-bundle pair. In that case even unrestricted line-splitting types cannot certify global splitting.

For $h=4$, $D_2=20$. The open-line splits of $K_4$ are $(-6,-6)$ in characteristic zero, $(-5,-7)$ in characteristic five, and $(-4,-8)$ in characteristic two. The coordinate-boundary line type remains $(-4,-8)$ in every characteristic. In the actual comparison $m=6,n=8$, characteristic five divides neither parameter. Its distinguished block is obtained by twisting all these pairs by $-4$. The full marked line restrictions detect arithmetic hidden from the determinant, and the global bundle can hide information from all line-splitting types. These are proper toric comparisons, not asserted to be realized on Habiro.
