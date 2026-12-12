# Distance of the graph half-characteristic law from uniform

Let $P$ be the half-characteristic polynomial of a uniform symmetric zero-diagonal edge matrix over an even field $\mathbb F_q$ on $2m$ or $2m+1$ labels. Let $U_m$ be uniform monic of degree $m$. Start from [Cauchy's binary graph-polynomial law](https://github.com/eliottcassidy2000/math/commit/d8bf41291ebb9d08e82ceb9077aeb3feab61a40d) and [Fermat's even-palette extension](https://github.com/eliottcassidy2000/math/commit/55f38c5ad091dd6af6e061f444869cd4aabf598b). For independent $E_f$ with $\Pr(E_f\ge j)=q^{-j\deg f}$, set
$$C_q=\prod_{j\ge1}(1-q^{-2j}),\qquad W_q=C_q\prod_f\prod_{j=1}^{E_f}(1-q^{-2j\deg f})^{-1}.$$
The product runs over all monic irreducibles over the palette field. Then
$$\lim_{m\to\infty}d_{\rm TV}(P,U_m)=\delta_q=\mathbb E[(W_q-1)_+].$$
The binary limit is about **0.09123** (numerical evaluation with the cutoff errors below). Thus a tight-degree multiplicative correction does not make the full polynomial asymptotically uniform. The limiting binary likelihood ratio is bounded between $0.6885375\ldots$ and $1.6416326\ldots$; both endpoints belong to its support.

## Limit and a finite-degree rate

The finite-degree likelihood ratio has the same product with actual valuations of $U_m$ and with $C_q$ stopped at $m$. The deterministic product without the normalization is bounded by $\prod_{j\ge1}(1-q^{1-2j})^{-1}$, from the monic-polynomial Euler product. Finitely many valuations converge jointly to the independent geometric law, since divisibility by a fixed monic polynomial of degree $\le m$ has probability $q^{-\deg}$. The geometric law also has this fixed-product bound. Upper and lower endpoints are approached with positive probability by taking finitely many valuations large or zero; the remaining log-product has a deterministic tail tending to zero as the degree cutoff grows.

For a quantitative binary approximation clip the valuations of irreducibles of degree $d\le K$ at $\lceil2K/d\rceil$. Reading all such clipped valuations requires just the residue modulo the product of these prime powers, of total degree at most $\sum_{d\le K}(2K+d)I_d=O(2^K)$, where $I_d\le2^d/d$ counts the irreducibles. Once this fits in $m$ the clipped model is exactly independent by the polynomial CRT and uniformity of the residue of a uniform monic polynomial. The total log-error from clipping is at most $(8/3)4^{-2K}$, using $-\log(1-x)\le2x$ on this range. By the first moment the expected log-error from all degrees $d>K$ is at most $(8/3)\sum_{d>K}4^{-d}/d$, uniformly in $m$ and in the limit. Boundedness of all likelihoods and the Lipschitz positive part then give
$$d_{\rm TV}(P,U_m)=\delta_2+O(m^{-2}/\log m).$$
Indeed take $2^K$ a sufficiently small absolute constant times $m$, up to rounding.

## Large palettes: just count distinct linear factors

Write $L$ for the number of distinct linear factors of $U_m$, with $m\ge1$. Uniformly in $m$ as $q$ grows,
$$d_{\rm TV}(P,U_m)=q^{-2}\Pr(L=0)+O(q^{-4}),\qquad
\Pr(L=0)=\sum_{j=0}^{\min(q,m)}(-1)^j\binom qj q^{-j}.$$
In fact the event $L\ge2$ achieves the leading distance. The log-likelihood is $q^{-2}(L-1)$ up to $O(q^{-4})$ in $L^1$: the normalization is $-q^{-2}+O(q^{-4})$, the first linear-factor term is $q^{-2}+O(q^{-4})$, and repeated linear factors and all degrees $\ge2$ contribute expected $O(q^{-4})$ by $\Pr(f\mid U_m)\le q^{-d}$. The log-likelihood has second moment $O(q^{-4})$ since $\mathbb E L^2\le2$ and the deterministic contribution beyond the first linear term is $O(q^{-2})$. Boundedness permits exponentiation with $O(q^{-4})$ error in $L^1$. Finally $\mathbb E L=1$ and $\mathbb E(L-1)_+=\Pr(L=0)$. Inclusion-exclusion yields the displayed probability, and taking $m\to\infty$ gives
$$q^2\delta_q=(1-1/q)^q+O(q^{-2})=e^{-1}(1-1/(2q))+O(q^{-2}).$$
As an exact finite control, $m=2$ has likelihood $1+q^{-2}$ on split simple quadratics, $1$ on double roots, and $1-q^{-2}$ on irreducibles; its total variation is $(q-1)/(2q^3)$.

## Binary evaluation

The replay uses $K=7$ and rounds local logs to steps $10^{-6}$. There are 41 factors, so add or subtract $41/(2\cdot10^6)$ from each resulting log. The two sums are approximately 0.091215889 and 0.091233952 before the positive discarded tail. Using the above bounds, the discarded tail changes the upper value by less than 0.000012. These are numerical values, not claimed exact decimals.

```js
const approx=(K=7,h=1e-6)=>{
const N=[];for(let d=1;d<=K;d++){let x=2**d;for(let j=1;j<d;j++)if(d%j===0)x-=j*N[j];N[d]=x/d;}
let C=1;for(let i=1;i<=30;i++)C*=1-4**-i;let p=new Float64Array([1]),ct=0;
for(let d=1;d<=K;d++){const emax=Math.ceil(2*K/d),q=2**-d,dist=new Map();let L=0;for(let j=0;j<=emax;j++){if(j)L-=Math.log1p(-(q**(2*j)));let z=Math.round(L/h),mass=j===emax?q**j:(1-q)*q**j;dist.set(z,(dist.get(z)||0)+mass);}for(let i=0;i<N[d];i++){ct++;const nx=new Float64Array(p.length+Math.max(...dist.keys()));for(const [c,e] of dist)for(let a=0;a<p.length;a++)nx[a+c]+=p[a]*e;p=nx;}}
let lo=0,hi=0,ctr=0, mass=0;
for(let a=0;a<p.length;a++){const b=p[a];if(!b)continue;mass+=b;const w=C*Math.exp(h*a),epsilon=h*ct/2;
lo+=b*Math.max(0,w*Math.exp(-epsilon)-1);hi+=b*Math.max(0,w*Math.exp(epsilon)-1);ctr+=b*Math.max(0,w-1);}
return {K,ct,size:p.length,lo,hi,ctr,mass};
};
console.log(approx());
```
