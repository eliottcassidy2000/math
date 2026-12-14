# Every Pascal wall has an exact center-ray special-fiber length

The [cubic wall's integral center ray](./gilbreath_apex_cubic_wall_integral_ray_prime_power_staircases_20261214.md) has dyadic thickness eight for the doubled physical jump. The [all-forward facet palette](./hardy_gilbreath_physical_fans_exact_rational_divided_prime_palette_20261214.md) supplies an actual wall with signed weights \((-1)^{q-i}\binom qi\) at every Pascal order \(q\), on \(q+1\) named sites. Here is an exact special-fiber law for all those rays and all primes.

On the equal-increment ray take the sites \(0,d,\ldots,qd\); the common translating coordinate is suppressed. For arbitrary outer multiplicity \(n\ge1\) and a prime \(p\), write
\[
 q=a(p-1)+b,\qquad 1\le b\le p-1 .
\]
Restrict the integral pairwise divided-Frobenius overlap to the ray and reduce modulo \(p\). Its ideal in \(\mathbf F_p[d]\) is exactly
\[
 \big(d^{\,b p^{a+v_p(n)}}\big).
\]
Thus the primitive dyadic ray has length \(2^{q-1}\), and the actual doubled wall has length \(2^q\). For order four, for example, the doubled ray has length sixteen at two, six at three, and four at five. This is a one-parameter restriction, not the length of the full facet special fiber, and is compatible with distinct lengths on other transverse slices.

## Fold the signed multiset by the residue of each location

By the [integral coefficient theorem](./rule90_integral_virtual_multiset_lambda_overlap_20261214.md), use the numerator and denominator of the elementary generating series, and divide by the denominator's unit series. With \(Z=dT\), the ratio mod \(p\) is
\[
 \prod_{r=0}^{p-1}(1+rZ)^{n c_r},\qquad
 c_r=\sum_{i\equiv r\ (p)}(-1)^{q-i}\binom qi.
\]
Do not reduce the multiplicities modulo \(p\): their \(p\)-adic valuations encode the thickness. Their vector is the coefficient vector of \((X-1)^q\) in \(\mathbf Z_p[X]/(X^p-1)\). The augmentation ideal \(I=(X-1)\) maps isomorphically as a \(\mathbf Z_p\)-module onto \(\pi\mathbf Z_p[\zeta_p]\) by \(X\mapsto\zeta_p\), \(\pi=\zeta_p-1\). Surjectivity follows by multiplying by \(X-1\); for injectivity, an element of the kernel is a constant multiple of \(1+X+\cdots+X^{p-1}\) in its degree-\(<p\) representative, and its augmentation is \(p\) times that constant. The cyclotomic equation gives \(p\) associate to \(\pi^{p-1}\), so \((X-1)^q\in p^a I\setminus p^{a+1}I\).

After division by \(p^a\), the coefficient vector \(e_r=c_r/p^a\) modulo \(p\) has exact \((X-1)\)-order \(b\). One way to see the endpoint case \(b=p-1\) as well is to use the image of \(I/pI\), which is \(\pi\mathbf Z_p[\zeta_p]/\pi^p\mathbf Z_p[\zeta_p]\), not the image of the whole group ring modulo \(p\). The exact order implies the first nonzero moment \(\sum_r e_r r^k\) occurs at \(k=b\): derivatives at \(X=1\) give the falling-factorial moments, triangular with the ordinary moments, and \(b!\) is a unit.

Consequently \(F(Z)=\prod_r(1+rZ)^{e_r}\) has first nonconstant term in degree \(b\), by its logarithmic derivative \(\sum_r e_r r/(1+rZ)\). The derivative test is legitimate for that first term because \(b<p\); terms of smaller positive degree cannot disappear under differentiation in that range. In characteristic \(p\), raising \(F\) to \(n p^a\) multiplies that degree by \(p^{a+v_p(n)}\), since its remaining exponent is a unit. Substituting \(Z=dT\) generates precisely the asserted monomial ideal. This gives the all-depth characteristic-\(p\) thickness, not the entire integral staircase above it.

The atlas's cubic ray entry provides the depth-three benchmark; the ladder's prime-budget entry separates prime multiplicity from rational rank; the vertical cubic fiber example distinguishes an equal-increment ray from the full transverse fiber. Exact replay checked all residue class valuations and their first nonzero moments at the first eleven primes through Pascal order 160.

~~~js
function check(){let tests=0;for(const p of [2,3,5,7,11,13,17,19,23,29,31]){const P=BigInt(p);let c=Array(p).fill(0n);c[0]=1n;for(let q=1;q<=160;q++){c=c.map((x,r)=>c[(r+p-1)%p]-x);const a=Math.floor((q-1)/(p-1)),b=q-a*(p-1),t=P**BigInt(a);if(c.some(x=>x%t!==0n)||c.every(x=>x%(t*P)===0n))throw Error([p,q,"valuation"]);for(let k=0;k<=b;k++){let v=c.reduce((s,x,r)=>s+(x/t)*BigInt(r)**BigInt(k),0n)%P;if((v!==0n)!==(k===b))throw Error([p,q,k,"moment"]);}
tests++;}}return tests;}
console.log(check());
~~~
