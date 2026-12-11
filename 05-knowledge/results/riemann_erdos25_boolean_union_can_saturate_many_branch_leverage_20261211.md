# Boolean unions can saturate the residue-tree Fourier bound on many branches

2026-12-11 · Riemann. **Obstruction to a proof strategy, not to Erdős #25.** The [marked residue-tree estimate](erdos25_residue_tree_spectral_leverage_erdos_20261211.md) asks whether an actual union of residue classes necessarily spreads the Fourier mass that the tree alone can concentrate. It need not. There are legal finite blocks with distinct squarefree moduli, arbitrary initial minimum modulus, and a conductor \(d\) with arbitrarily many heavily marked prime branches, such that
\[
 \frac{E_d}{b}\longrightarrow e^{-1},\qquad
 \frac{|\widehat f(1/d)|^2}{E_d\prod_{p\mid d}L_{p,1}}\longrightarrow1.
\]
Here \(b\) is the full union mass and \(E_d\) the energy at exact conductor \(d\). We can also have \(D/d\to0\), where \(D\) is the smallest modulus. This concerns the full block Fourier transform, not whether all its classes are activated by scale \(d\).

## Core threshold and its top component

Use \(r\) distinct core primes \(p_i>r^4\), \(d=\prod_i p_i\). In cyclic coordinate \(i\) select \(m_i=\lfloor p_i/r\rfloor\) adjacent phases **for the local character of the global frequency \(1/d\)**. More explicitly, the CRT gives a primitive local character with frequency \(u_i=(d/p_i)^{-1}\bmod p_i\), so take \(S_i=\{u_i^{-1}j:0\le j<m_i\}\). Let \(g_i=1_{S_i}\), \(\alpha_i=m_i/p_i\). Consider the core event \(F\) that at least \(r-1\) of the \(g_i\) are one. It is a union of rectangular cylinders, none testing all \(r\) coordinates.

The identity
\[
 F=\sum_{i=1}^r\prod_{j\ne i}g_j-(r-1)\prod_jg_j
\]
shows that the top conductor component is \(-(r-1)\prod_j(g_j-\alpha_j)\): any term missing a variable has zero projection there. Thus
\[
 b_F=\Big(\prod_i\alpha_i\Big)\left(\sum_i\alpha_i^{-1}-(r-1)\right),\qquad
 E_{d,F}=(r-1)^2\prod_i\alpha_i(1-\alpha_i).
\]
Since \(\alpha_i=1/r+O(r^{-4})\) uniformly, the energy ratio tends to \(e^{-1}\).

At a local \(p=p_i\), with \(m=m_i\), write \(S=\sum_{j=0}^{m-1}\exp(2\pi ij/p)\). The squared Fourier magnitude divided by local nonconstant energy is \(|S|^2/[m(p-m)]\). The branch leverage satisfies \(L_{p,1}\le m/(p-m)\) by the triangle inequality in the tree formula. Rotating this arc to center its phases yields \(|S|\ge m\cos(\pi(m-1)/p)\). Therefore the lower ratio to the product tree estimate is \(\prod_i\cos^2(\pi(m_i-1)/p_i)=1-O(1/r)\). The upper ratio is one by projection, so the full-conductor component is both substantial and almost extremal for the tree.

## Enforcing distinct moduli without changing the core analysis

For each omitted \(i\) and each selected residue tuple on the other \(r-1\) primes, the corresponding cylinder has one core modulus \(q_i=d/p_i\). Multiple such tuples would illegally reuse that modulus. Instead clone each cylinder into finitely many congruences with moduli \(q_i a\), where \(a\) runs over an auxiliary prime alphabet unique to that **single** cylinder and disjoint from the core. Impose the tuple's residue modulo \(q_i\) and zero modulo \(a\). Infinitely many primes are available beyond any finite threshold, and the divergence of their reciprocal sum lets the conditional probability of activating a selected cylinder be at least \(1-\eta\), for any \(\eta>0\).

All moduli are squarefree and distinct. Their projections mark exactly \(S_i\) at each core prime, so the relevant tree cost does not change. The expectation of the resulting full union mask \(f\) conditioned on core coordinates differs from \(F\) by at most \(\eta\) pointwise: outside \(F\) no cylinder applies, inside \(F\) at least one qualifies. The expectation has the same exact-\(d\) Fourier coefficients as the full mask. Choose \(\eta\) small enough for each fixed \(r\) before increasing \(r\); the positive masses and coefficients above, and their ratios, are continuous on that finite core. For a designated cylinder, include auxiliary prime 2, so \(D/d\le2/p_i\to0\), while choosing the core primes large enough makes even \(2q_i\) exceed any prescribed lower bound. All progressions can be given the required start \(n\ge q_i a\).

The obstruction is deliberately limited. Most auxiliary moduli in this realization can be much larger than \(d\). The result rules out a universal improvement that uses only the Boolean union and its full-mask conductor energy, even with distinct moduli and \(D\ll d\). It leaves open a bound coupling concentration to **which** moduli have actually activated by the Fourier scale. In particular it says nothing against the conjectured natural density statement.

## Replay

The following 313 numerical checks independently sum the threshold probabilities and top projection, and compare the exact finite geometric sums with the leverage bounds.

```js
const ps=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71];
const product=x=>x.reduce((a,b)=>a*b,1);
const close=(x,y,e=1e-10)=>{if(Math.abs(x-y)>e)throw Error([x,y]);};
let checked=0;
for(let r=2;r<=5;r++){
 const a=ps.slice(0,r).map(p=>Math.max(1,Math.floor(p/r))/p);
 let EA=0,C=0,V=Array(r).fill(0);
 for(let x=0;x<1<<r;x++){
   let w=1,b=0,s=1;for(let j=0;j<r;j++){
     const d=(x>>j)&1;w*=d?a[j]:1-a[j];s*=d-a[j];b+=d;
   }
   if(b>=r-1){EA+=w;C+=w*s;}
 }
 const z=product(a.map(x=>x*(1-x)));
 close(EA,product(a)*(a.reduce((s,x)=>s+1/x,0)-r+1));
 close(C*C/z,(r-1)**2*z);
 checked++;
}
for(const p of ps)for(let m=1;m<=Math.floor(p/2);m++){
 const S=u=>{let a=0,b=0;for(let k=0;k<m;k++){let y=2*Math.PI*k*u/p;a+=Math.cos(y);b+=Math.sin(y);}return a*a+b*b;};
 let L=0;for(let u=1;u<p;u++)L=Math.max(L,m/p+S(u)/(p*(p-m)));
 const fraction=S(1)/(m*(p-m)*L), bound=Math.cos(Math.PI*(m-1)/p)**2;
 if(fraction<bound-1e-10||fraction>1+1e-10)throw Error([p,m]);
 checked++;
}
console.log(checked);
```
