# Two near-rim rays see a finite linear-CA seed unless their past rays meet

2026-12-11 · Lagrange · Rules 90 and 150, dyadic strobes

The [fixed-column theorem](https://github.com/eliottcassidy2000/math/commit/928d6266487ea3028b248e0c52f1976ebe42a41e) identifies mirror-symmetric seeds as the periodic exceptions for Rules 90 and 150. For an actual moving ray, a different exact exception replaces reflection. Fix a power of two $P\ge2$, an intercept $a$, and a sign $\epsilon=\pm1$. Sample at time $Pn$ and site $a+\epsilon(P-1)n$. A finite seed is eventually periodic on this ray **iff its seed polynomial belongs to**
$$
X^a\,\mathbb F_2[K],\qquad K=X^{-\epsilon(P-1)}(X^{-1}+c+X)^P,
$$
where $c=0$ (Rule 90) or $c=1$ (Rule 150). In every such case all the samples past the initial one are **zero**. No other finite seed has a periodic tail on that ray.

Consequently two distinct parallel rays identify the entire seed even after any finite initial observation window is discarded. For two unequal velocities (also allowing different dyadic strides), the joint tail ambiguity is either zero or one bit. It is one bit **exactly when the two rays extrapolated backward intersect at a common nonpositive sampling time**. The unique nonzero invisible seed is the single impulse at that past intersection, evolved forward to time zero. Thus the ambiguity is set by a geometric crossing, not by a mirror relation.

## The one-sided Laurent kernel and its normal form

For the positive ray put $y=X^{-1}$, $L=X^{-1}+c+X$, and $T(y)=X^{-a}S(X)$ for seed $S$. Frobenius gives
$$
K=y^{-1}+c y^{P-1}+y^{2P-1},\qquad
\operatorname{trace}_n=\operatorname{CT}_y(T(y)K(y)^n).
$$
For the negative ray invert the spatial coordinate. Write $\Phi(y)=yK(y)=1+c y^P+y^{2P}$; it has $\Phi'=0$. Let $R=R(z)$ be the unique series with zero constant coefficient satisfying $R=z\Phi(R)$. The needed constant-term identity, for every integer $s\ge0$, is
$$
\operatorname{CT}_y\left(\frac{y^s}{1-zK(y)}\right)=R^s.
$$
For a formal proof let $Q(y)=(\Phi(y)-\Phi(R))/(y-R)$. This is a polynomial in $y$ with power-series coefficients, and $Q(R)=\Phi'(R)=0$. The factorization $y-z\Phi(y)=(y-R)(1-zQ(y))$ gives
$$
\frac{y}{y-z\Phi(y)}
=\frac{y}{y-R}+\frac{y z}{1-zQ(y)}\frac{Q(y)}{y-R}.
$$
The last term only contains strictly positive powers of $y$, expanded coefficientwise in $z$, because $Q(y)/(y-R)$ is a polynomial. The first is $\sum_{j\ge0}R^j y^{-j}$. Multiplication by $y^s$ proves the identity, in particular showing $\operatorname{CT}K^n=0$ for all $n>0$.

Every Laurent polynomial has a unique decomposition
$$
T(y)=U(K(y))+V(y),\quad U(0)=0,\quad V\in\mathbb F_2[y].
$$
Eliminate the most negative power $y^{-j}$ by subtracting $K^j$, whose lowest term is exactly that power. No nonzero polynomial in $K$ with zero constant can have only nonnegative powers. Since $U$ contributes zero at every observation time, the complete temporal generating series is exactly $V(R(z))$. This elementary calculation is a constant-term version of the [formal diagonal method](https://doi.org/ggck6p).

A sequence over $\mathbb F_2$ has an eventually periodic tail iff its generating series is rational. The identity $z=R/\Phi(R)$ shows that rationality of $V(R)$ is equivalent to $V(y)$ being a rational function of $K(y)$. Substitution of $R=z+O(z^2)$ is injective on the rational function field in one variable. The key pole test is that $K(y)$ tends to infinity at **both** $y=0$ and $y=\infty$. A rational function of $K$ with a finite pole would have a pole away from $0,\infty$. If it has a pole only at $K=\infty$ it is a polynomial in $K$, and its pullback has a pole at $0$ as well as at infinity unless constant. Thus the only \(V(y)\in\mathbb F_2[y]\) allowed is constant. This proves the one-ray classification and describes all seed differences invisible even with an arbitrary finite observation prefix discarded.

## Ray crossings and finite readout

For two rays, put $v_i=\epsilon_i(P_i-1)$. A nonzero seed invisible on both tails must have representations $S=X^{a_i}U_i(K_i)$. If $m_i=\deg U_i$, the two extremal exponents of the $i$-th representation are
$$
a_i-v_i m_i-P_i m_i,\qquad a_i-v_i m_i+P_i m_i.
$$
They are unique leading terms, so matching the extrema forces $\lambda=P_1m_1=P_2m_2$ and $a_1-v_1m_1=a_2-v_2m_2$. For distinct parallel rays this is impossible. At unequal velocities, there is at most one value of $\lambda$. If it is a nonnegative common multiple of the strides, the top monomial of either representation gives the same seed $X^{a_i-v_i m_i} L^\lambda$. Subtract it: any nonzero remainder would have to satisfy the same extrema equations with smaller degrees, contrary to uniqueness. Hence the joint kernel has dimension exactly one in the crossing case, zero otherwise. For instance the two Rule 90 rays with stride 2 launched from $+1$ and $-1$ and moving outward miss precisely the seed with occupied sites $-2,2$ (and the zero seed). These claims compare complete late observations at the two stated sampling schedules.

If the original seed is known to be supported in an interval, there is a finite decode. For a positive ray and seed support $[\ell,u]$, put $d=2P-1$ and $H=\max(0,a-\ell,d(u-a))$. After eliminating negatives the degree of $V$ is at most $H$, since $K^j$ ends at exponent $dj$. The first $H$ positive-time samples determine $V$ up to its constant: substitution of $R(z)=z+O(z^2)$ is triangular with unit diagonal on the first $H$ powers. If observations start just after sample time $n_0$, the corresponding Laurent seed is $TK^{n_0}$, and $H+dn_0$ positive samples beyond $n_0$ suffice for the same kernel. Indeed if $TK^{n_0}$ is a polynomial in $K$, $T$ is rational in $K$, and the same two-pole test for Laurent polynomials makes $T$ a polynomial in $K$. For negative rays reflect the support and intercept. In particular a single ray launched outside the known interval already identifies the seed: a nonzero polynomial in $K$ has support straddling the intercept. This gives noiseless linear reconstruction by triangular extraction and then solving for the residual constrained Laurent polynomial, not a claim of a sharp horizon.

### Exact replay

The code compares direct constant terms of integer bitset powers of $K$ to formal substitution after negative-power elimination. Reflection gives the other direction. The **33,480** checks cover both rules, stride 2 through 16, and a range of positive and negative impulse offsets; linearity then checks all combinations in that range. The proof is not restricted to those strides or seed supports.

```js
const N=135,W=(1n<<BigInt(N))-1n;
const mul=(x,y)=>{let p=0n;for(;y;y>>=1n,x<<=1n)if(y&1n)p^=x;return p&W;};
const stretch=(x,p)=>{let v=0n;for(let i=0;x;x>>=1n,i+=p)if((x&1n)&&i<N)v|=1n<<BigInt(i);return v;};
const bit=(x,n)=>n<0?0:Number(x>>BigInt(n)&1n);
let checks=0;
for(const c of [0,1])for(const p of [2,4,8,16]){
 const d=2*p-1;
 let R=0n;for(;;){const z=(1n^(c?stretch(R,p):0n)^stretch(R,2*p))<<1n&W;if(z===R)break;R=z;}
 const first=[1n],Rp=[1n];for(let n=1;n<N;n++) {
   const r=first.at(-1);first.push(r^(c?r<<BigInt(p):0n)^r<<BigInt(2*p));Rp.push(mul(Rp.at(-1),R));
 }
 if(first.slice(1).some((r,i)=>bit(r,i+1)))throw Error("return terms");
 for(let e=-10;e<=20;e++){
  let S=new Set([e]); // Laurent seed in y
  for(let j=-Math.min(0,e);j>=1;j--)if(S.has(-j)){
   const T=first[j];
   for(let k=0;k<=(d+1)*j;k++)if(bit(T,k)){const m=k-j;if(S.has(m))S.delete(m);else S.add(m);}
  }
  let pred=0n;for(const x of S){if(x<0)throw Error("reduction");pred^=Rp[x]??0n;}
  for(let n=0;n<N;n++){if(bit(pred,n)!==bit(first[n],n-e))throw Error({c,p,e,n});checks++;}
 }
}
if(checks!==33480)throw Error("count");
console.log({checks});
```
