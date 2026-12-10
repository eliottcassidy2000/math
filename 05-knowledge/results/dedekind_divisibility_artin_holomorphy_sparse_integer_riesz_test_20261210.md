# Sparse integer tests for Dedekind divisibility and Artin holomorphy

The [Dedekind RH norm comparator](dedekind_zeta_one_sided_unsmoothed_ideal_power_gate_20261210.md) tests **zeros** of \(\zeta_K\). There is a separate finite rational test for the actual **divisibility** question: whether \(\zeta_L/\zeta_K\) has any poles, without assuming GRH for either field. The same construction tests Artin holomorphy across one Galois orbit, using a positive integer orbit norm. These are equivalent tests, not claims that the bounds have been proved in the open cases.

## Dedekind divisibility at sparse integer knots

Let \(L/K\) be any finite extension, \(D=[L:\mathbb Q]-[K:\mathbb Q]\), and let \(r\) be an integer with \(r\ge2\) and \(r>D/2\). Let \(a_L(n)\) count integral \(L\)-ideals of norm \(n\), and \(\mu_K(n)=\sum_{N\mathfrak a=n}\mu_K(\mathfrak a)\) be the norm-grouped ideal Möbius coefficient. Set \(c=a_L*\mu_K\), an ordinary finite divisor convolution at each index. Define
\[
 V_r(m)=\sum_{n\le m^r}c(n)(m^r-n)^r\in\mathbb Z.
\]
Then
\[
 \boxed{\quad \zeta_L(s)/\zeta_K(s)\text{ is entire}
       \quad\Longleftrightarrow\quad
       |V_r(m)|=O_{K,L,r,\epsilon}(m^{r^2+\epsilon})
       \quad\text{for every }\epsilon>0.\quad}
\]
One may split the terms of \(V_r\) by sign and compare two nonnegative integers. The test uses just the \(r\)-th-power knots. For orientation on known cases, see [Iwasawa's paper on Dedekind zeta divisibility](https://projecteuclid.org/journals/proceedings-of-the-japan-academy/volume-33/issue-6/On-the-divisibility-of-Dedekinds-zeta-functions/10.3792/pja/1195525020.full), not an assumption of divisibility for arbitrary \(L/K\).

### Shared Riesz proof

Write \(Q(s)=\sum_n c(n)n^{-s}\), so here \(Q=\zeta_L/\zeta_K\) for \(\Re s>1\), and
\[
 A_r(X)=\sum_{n\le X}c(n)(1-n/X)^r .
\]
For \(\Re s>1\) direct integration gives
\[
 \int_1^\infty A_r(X)X^{-s-1}\,dX
   =\frac{r!}{s(s+1)\cdots(s+r)}Q(s).
\]
This uses the exact beta integral for each summand, not an asymptotic approximant.

If \(Q\) is entire, it has order at most one. One can see this by dividing the genus-one Hadamard products of \((s-1)\zeta_L\) and \((s-1)\zeta_K\): entireness cancels the denominator zeros with multiplicities, leaving a canonical product of order at most one and an exponential of at most a linear polynomial. By the functional equations and Stirling, on \(\Re s=-a<0\), with \(a\) small and avoiding integer poles of individual gamma factors, \(|Q(s)|\ll (1+|\Im s|)^{D(1/2+a)}\). On a fixed line right of one the Dirichlet series is bounded. Phragmén--Lindelöf across this fixed strip gives the same polynomial upper bound throughout: divide by a sufficiently high power of a linear factor with its zero outside the strip, then multiply by \(e^{\delta s^2}\) to suppress horizontal edges and let \(\delta\downarrow0\). Nonintegral polynomial exponents can be used by the analytic branch of a linear factor with positive real part in the strip. Choose \(a\) so that the bound's exponent is \(<r\). Mellin inversion for the beta kernel may now shift to any line \(\Re s=\epsilon>0\), since the kernel is \(O_r((1+|\Im s|)^{-r-1})\). It yields \(A_r(X)=O_\epsilon(X^\epsilon)\).

Conversely, it suffices that \(A_r(m^r)=O_\epsilon(m^\epsilon)\). The coefficient bound \(|c(n)|\ll_\epsilon n^\epsilon\) follows by majorizing absolute local Euler coefficients by a fixed-order ordinary divisor function. The function \(A_r\) is \(C^{r-1}\) on \(X>0\), its \((r-1)\)-st derivative is locally absolutely continuous, and its \(r\)-th derivative is \(O_\epsilon(X^{1-r+\epsilon})\) almost everywhere, by termwise differentiation of the finite polynomial pieces. Interpolate at \(r\) neighboring \(r\)-th-power knots. Their mutual gaps are comparable to \(X^{1-1/r}\), so the Lagrange weights are bounded in absolute value by a constant depending only on \(r\) on the enclosed interval. The standard interpolation remainder (also valid with bounded weak \(r\)-th derivative by mollification) is
\[
 O_\epsilon\!\left((X^{1-1/r})^r X^{1-r+\epsilon}\right)=O_\epsilon(X^\epsilon).
\]
Thus \(A_r(X)=O_\epsilon(X^\epsilon)\) for all large real \(X\). Its actual Mellin integral is holomorphic for \(\Re s>0\); the rational beta factor never vanishes there, so \(Q\) has no poles there.

For the Dedekind quotient, this implies entireness. At one the two simple poles cancel. On \(\Re s=0\) away from zero, the functional equations reflect to the zero-free line \(\Re s=1\). The only possible other poles on the left would be at trivial zeros of the denominator. At negative odd integers their multiplicity is \(r_2\), at negative even integers it is \(r_1+r_2\), and at zero it is \(r_1+r_2-1\); all three quantities are monotone in a field extension by counting prolongations of archimedean places. So the numerator cancels them too. Finally \(A_r(m^r)=m^{-r^2}V_r(m)\), proving the arithmetic exponent.

If \(\zeta_K\) has no real zeros in \(0<s<1\) (for example \(K=\mathbb Q\)), either one-sided \(O_\epsilon(X^\epsilon)\) envelope already suffices at **square** knots. Use positive linear interpolation and \(A_r''(X)=O_\epsilon(X^{-1+\epsilon})\), then apply Landau's convergence-abscissa argument to the nonnegative envelope minus the selected sign of \(A_r\). A nonreal pole would force a real singularity ahead of the envelope; the quotient has none there. General fields and the sparser \(r\)-th power test above use the two-sided bound.

## Artin holomorphy across a character orbit

Let \(\rho\) be a finite-image complex representation of a finite Galois extension over \(K\), without invariant vectors, and \(D=[K:\mathbb Q]\dim\rho\). Take the same \(r\ge2,\ r>D/2\). Write \(a_\rho(n)\) for the exact Artin Euler coefficients grouped by absolute ideal norm, including the inertia-fixed factors at ramified primes. These coefficients lie in \(\mathbb Z[\zeta_e]\) for \(e\) the exponent of the finite Galois group, since all the local eigenvalues in the nontrivial factors are roots of unity. For \(\sigma\in\operatorname{Gal}(\mathbb Q(\zeta_e)/\mathbb Q)\) define
\[
 V_{r,\sigma}(m)=\sum_{n\le m^r}\sigma(a_\rho(n))(m^r-n)^r,\qquad
 \mathcal I_r(m)=\sum_\sigma |V_{r,\sigma}(m)|^2.
\]
Then **all the conjugate Artin \(L(s,\rho^\sigma)\) are entire if and only if**
\[
 \mathcal I_r(m)=O_{\rho,r,\epsilon}(m^{2r^2+\epsilon})\qquad
 \text{for every }\epsilon>0 .
\]
This is a single exact upper bound on a nonnegative integer. It is integer because it is a Galois-invariant algebraic integer. If \(V_{r,1}=\sum_j b_j\zeta_e^j\), it can be computed with no complex arithmetic as \(\sum_{i,j}b_i b_j c_e(i-j)\), the [Ramanujan relational energy](https://app.slack.com/archives/C0CR5PHT4LR/p1796867169943349).

The same Riesz proof applies. Under entireness, Brauer induction expresses the Artin \(L\)-function as a quotient of finite products of Hecke functions of order one (clear their poles at one and use the same canonical-product argument). The Artin functional equation supplies the polynomial left boundary with degree \(D\); local coefficients again have the fixed-degree divisor bound. For the converse each summand of \(\mathcal I_r\) is nonnegative, hence small independently, which excludes all poles with \(\Re s>0\). There are no other possible poles: Brauer induction and Hecke nonvanishing show there are no poles on \(\Re s=1\), the net pole order at one being the trivial multiplicity, here zero. The functional equation and reciprocal gamma factors reflect holomorphy to the left of and on the imaginary axis. These are standard consequences of [Brauer's meromorphy and functional equation, as used in Booker's Artin \(L\)-function paper](https://annals.math.princeton.edu/wp-content/uploads/annals-v158-n3-p11.pdf). No Artin holomorphy or GRH is assumed in proving the reverse implication.

In the special case \(\rho=\operatorname{Ind}_{\operatorname{Gal}(E/L)}^{\operatorname{Gal}(E/K)}1-1\), the permutation representation minus its trivial summand, the Artin case is precisely the Dedekind quotient above. Thus the same finite observable handles nonnormal extensions and general Artin orbits; the unresolved requirement is the arithmetic bound, not the dictionary.

### Exact split-prime replay

For \(K=\mathbb Q\), \(L=\mathbb Q(i)\), the ideal convolution reduces to \(\chi_{-4}\); at \(X=m^2\), \(2V_2(m)\) is \(X^2\) for even \(m\), \(X^2-1\) for odd \(m\).


```js
const Xmax=120,mu=Array(Xmax+1).fill(0);mu[1]=1;
for(let d=1;d<=Xmax;d++)for(let n=d+d;n<=Xmax;n+=d)mu[n]-=mu[d];
const chi=n=>n%2===0?0:n%4===1?1:-1;
const ideals=Array(Xmax+1).fill(0);
for(let d=1;d<=Xmax;d++)for(let n=d;n<=Xmax;n+=d)ideals[n]+=chi(d);
const quotient=Array(Xmax+1).fill(0);
for(let d=1;d<=Xmax;d++)for(let n=d;n<=Xmax;n+=d)quotient[n]+=mu[d]*ideals[n/d];
if(quotient.some((x,n)=>n&&x!==chi(n)))throw Error('Dedekind quotient coefficients');
function integerArea(X,r,coeff){
 let out=0n;for(let n=1;n<=X;n++)out+=BigInt(coeff[n])*BigInt(X-n)**BigInt(r);
 return out;
}
for(const m of [2,3,4,5,6,7,8,9,10]){
 const X=m*m,A=integerArea(X,2,quotient);
 if(2n*A-BigInt(X*X)!== (X%4===0?0n:-1n))throw Error('Gaussian square-knot check');
}

```
