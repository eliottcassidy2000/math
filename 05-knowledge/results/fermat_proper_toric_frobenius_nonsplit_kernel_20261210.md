# Proper Frobenius comparisons: the first nonsplit kernels

December 10, 2026. [Shannon's noncoprime comparison on the projective line](https://github.com/eliottcassidy2000/math/commit/9af3d8d8f0fa3a4d2efe6232776c521b4739eb9c) splits the directions lost under dilation into line bundles. The finite-residue factorization extends to smooth toric varieties, but that kernel splitting does not. On projective space there is an exact replacement by evaluation bundles.

Let $P_m$ denote multiplication by $m$ on a smooth toric variety $X$ over $\mathbb Z$. Write $E_m=(P_m)_*\mathcal O_X$ and $C_m=E_m/\mathcal O_X$, the reduced module (quotient by the unit). The map
$$
 \alpha_{n,m}:P_n^* C_m\longrightarrow C_m
$$
is induced by the commuting square for the two multiplications. Set $g=\gcd(n,m)$, $L=m/g$, $h=n/g$.

## A canonical intermediate cover

Before removing the units, the map factors as
$$
 P_n^* E_m \ \xrightarrow{P_h^*\beta_{g,m}}\ P_h^* E_L
 \ \xrightarrow{\alpha_{h,L}}\ E_L\ \xrightarrow{\iota_g}\ E_m .
$$
On a smooth maximal toric chart write the base variables as $t_i$, and cover variables $z_i$ with $z_i^m=t_i$. Pulling back by $P_g$ replaces this relation by $z_i^m=t_i^g$. The intermediate chart has $w_i^L=t_i$, and $\beta_{g,m}$ sends $z_i$ to $w_i$. The last inclusion sends $w_i$ to $z_i^g$. These maps are maps of characters, so glue. The first arrow is surjective: each basis monomial $w^b$ with exponents in $[0,L)$ is the image of $z^b$. The last inclusion is the direct summand on labels divisible by $g$. The middle arrow is a permutation of $L$-residues with nonzero monomial entries, since $(h,L)=1$. Thus it is injective, its image abstractly is $P_h^*E_L$, and the same statements hold for the reduced modules. The kernel of the original comparison is exactly the pulled-back kernel of the first surjection.

The toric direct-image decomposition is classical [Thomsen](https://pure.au.dk/ws/files/428868227/imf_phd_1998_jft.pdf#page=83). Here the additional issue is the maps joining the decompositions, not the individual direct images.

## Whole kernel on projective space, block by block

For $X=\mathbb P^d$, use homogeneous residue representatives $b=(b_0,\ldots,b_d)$ with $0\le b_i<L$ and $\sum_i b_i=L d_b$. Its summand of $E_L$ is $\mathcal O(-d_b)$. Indeed a monomial in homogeneous coordinates of total degree divisible by $L$ is uniquely its residue monomial times a monomial in the $L$th powers; this is a free module with that grading shift before sheafification. Likewise use $a$ and $d_a$ at period $m$. In the row of $\beta_{g,m}$ for $b$, the source labels are $a=b+Lk$, $0\le k_i<g$, with
$$
 \sum_i k_i\equiv-d_b\pmod g,\qquad g d_a=d_b+\sum_i k_i.
$$
The entry from $\mathcal O(-g d_a)$ to $\mathcal O(-d_b)$ is $X^k$. This is the homogeneous version of replacing the cover variable by its intermediate variable: the excess $Lk$ becomes $k$ powers of the base coordinates.

Put $s_b=(-d_b\bmod g)$ in $[0,g)$. Every monomial of degree exactly $s_b$ occurs, since each exponent is then less than $g$. Every higher-degree entry is divisible by one of these minimal entries. Subtract appropriate global monomial multiples of minimal columns from higher-degree columns; the automorphism is triangular in the source direct sum. Thus the $b$-block of the kernel of $\beta_{g,m}$ is a sum of the redundant line bundles and
$$
 M_{s_b}\otimes\mathcal O(-d_b-s_b),\qquad
 M_s=\ker(H^0(\mathcal O(s))\otimes\mathcal O\to\mathcal O(s)).
$$
If $s_b=0$, the evaluation part is zero. In the reduced map the target $b=0$ is absent, so all its nonzero source labels instead contribute their entire line bundles. Pull every kernel summand back by $P_h$ to obtain the kernel of $\alpha_{n,m}$.

The cokernel still has a simple split description: unused residues of $E_m$ contribute their line bundles, while a nonzero used row $b$ contributes $\mathcal O(-d_c)|_{D_b}$, where $c_i=hb_i\bmod L$ and $D_b=\sum_i\lfloor hb_i/L\rfloor H_i$ with $H_i=(X_i=0)$. The coprime middle comparison maps the line $\mathcal O(-h d_b)$ into $\mathcal O(-d_c)$ by $\prod_iX_i^{\lfloor hb_i/L\rfloor}$; the divisor has degree $h d_b-d_c$. Here these are divisorial sheaves, not finite-length costs as on a curve.

## Sharp nonsplitting criterion

Over any field and $d\ge2$, the reduced kernel splits as a direct sum of line bundles **if and only if** $g=1$ or $L=1$. In those two cases it is zero or a direct sum of its source lines, respectively. Otherwise take $b=(1,L-1,0,\ldots,0)$, for which $d_b=1$ and $s_b=g-1>0$. After pullback by $P_h$ and twist by $\mathcal O(hd_b)$, its minimal evaluation-kernel summand is the kernel of
$$
 \mathcal O(-hs_b)^{\binom{d+s_b}{d}}\longrightarrow\mathcal O,
$$
given by all degree-$s_b$ monomials in $X_i^h$. They have no common projective zero. The target has a nonzero constant global section while the source has none, so the first cohomology of the twisted kernel is nonzero. Every sum of line bundles on $\mathbb P^d$ for $d\ge2$ has zero first cohomology in all twists. Since this is an actual direct summand of the full kernel, the full kernel cannot split. The argument applies on every field fiber and therefore also forbids a splitting over $\mathbb Z$.

For $d=2,m=4,n=2$, the row at $b=(1,1,0)$ is $(X_0,X_1,X_2,X_0X_1X_2)$, up to ordering. Its kernel is $\Omega^1_{\mathbb P^2}(-1)\oplus\mathcal O(-4)$. The higher source column is redundant; the other columns are the Euler sequence twisted by $-2$. In this example $h=1$, so the entire divisorial cost is zero, but the lost directions already form a nonsplit bundle. Thus the determinant and reduced rank do not suffice even in a proper integral toric model. No identification with the actual Habiro chart is claimed.
