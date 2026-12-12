# Off-core isogeny returns have a second, ancestor-depth transition

The [core cubic-time return law](kaczynski_rational_isogeny_return_cubic_time_spectral_crossover_20261212.md) uses the radial modes rooted on the isogeny core. An off-core observer sees those modes **plus one orthogonal child-difference sector for each ancestor**. This gives an exact finite return decomposition and, when the observer's depth grows, a new transition at \(\tau_*=(\log q)/(2\pi^2)\) on the cubic time scale. This is different from [the split first-passage mass](euler_split_isogeny_widening_tube_cubic_delay_law_20261212.md), which moves along the core rather than resolving the ancestry of an off-core observer.

Use q, s, b, \(X_s\) and \(\kappa_b(x)\) as in the core law. The radius is j; the marked root is at depth d from its nearest core vertex, \(0\le d\le j\). Let \(C_{s,j,d}(a)\) be its length-2a return count. Write \(J_x\) for the core radial Jacobi matrix and \(Q_L\) for the Dirichlet path on L vertices with every adjacent weight \(\sqrt q\) and zero diagonal, indexed from 0. Put \(m_0=b\) and \(m_h=q\) for \(h\ge1\).

## Exact ancestor resolution

For \(d\ge1\),
\[
 C_{s,j,d}(a)=
 \frac{\mathbb E[(J_{X_s}^{2a})_{dd}]}{bq^{d-1}}
 +\sum_{h=0}^{d-1}(1-1/m_h)q^{-(d-h-1)}
          (Q_{j-h}^{2a})_{d-h-1,d-h-1}.
\]
At d=0 use just the usual radial term. In particular all the terms are nonnegative.

To prove it, first project the marked-site delta vector to the uniform vector at depth d in its core's attached tree. That level has \(bq^{d-1}\) sites. For each ancestor at depth h, project next to the mean-zero space on that parent's \(m_h\) children, taking within each child a uniform vector at relative depth \(d-h-1\). Its squared coefficient is \(q^{-(d-h-1)}\) from uniformization times \(1-1/m_h\) from removing the child mean. These spaces are mutually orthogonal: a deeper child difference averages to zero against every shallower child-constant vector. The projection magnitudes sum to one by telescoping, so no other sectors of the marked-site vector remain.

Each child-difference space is invariant across its levels: the coefficients cancel at its parent and the downward-forward recurrence is the usual q-branch reflection. In normalized radial vectors it is a Dirichlet chain \(Q_{j-h}\). The uniform component is the fiber \(J_x\) already diagonalized along the core. Taking the diagonal matrix elements gives the exact formula.

## A uniform two-clock asymptotic

Put \(\tau_j=a/(j+1)^3\) and
\[
 S_{s,j,d}(a)=\frac{j^3 C_{s,j,d}(a)}
             {(4q)^a\exp(-\pi^2 a/(j+1)^2)}.
\]
For \(d=o(\sqrt j)\) and \(\tau_j\) in a compact subset of \((0,\infty)\), the following expression is asymptotic to \(S_{s,j,d}(a)\), uniformly:
\[
 \frac{4q\pi^2}{b}\,q^{-d}\,
 \mathbb E[(\kappa_b(X_s)+d)^2 e^{2\pi^2\tau_j\kappa_b(X_s)}]
 \;+\;4\pi^2\sum_{h=0}^{d-1}
      (1-1/m_h)q^{-(d-h-1)}(d-h)^2e^{-2\pi^2\tau_j h}.
 \tag{1}
\]
For d fixed this gives its own exact crossover profile.

For the first term, the physical eigenvector at depth d has factor
\[
 q^{-d/2}\frac{\sin((j-d+1)\theta)}{\sin((j+1)\theta)}
 \sim q^{-d/2}\frac{\kappa_b(x)+d}{\kappa_b(x)}
\]
relative to its core value, uniformly for these d and x. Combine this with the radial fiber norm and edge exponent from the core law. In ancestor sector h the positive angle is exactly \(\pi/(j+1-h)\), with negative edge of the same weight. At its own depth \(d-h-1\), the positive-edge squared weight is \(2\sin^2((d-h)\pi/(j+1-h))/(j+1-h)\). After multiplying by \(j^3\) and including both signs this is asymptotic to \(4\pi^2(d-h)^2\). In the log growth rate the difference between \(1/(j+1-h)^2\) and \(1/(j+1)^2\) contributes \(-2\pi^2\tau_j h+O(d^2/j)\), uniformly. The next band in each component is exponentially smaller on time \(a\asymp j^3\), even after accounting for the smallest scale \(q^{-d}\) of the radial contribution. This proves (1), since every displayed component has nonnegative weight. No limit argument divides by a signed cancellation.

## Growing observer depth: core, local, critical

Now let \(d\to\infty\) with \(d=o(\sqrt j)\), \(\tau_j\to\tau\in(0,\infty)\), and put \(R_\tau=q e^{-2\pi^2\tau}\). In (1) the successive ancestor weights are a quadratic in \(d-h\) times \(R_{\tau_j}^h\), times the common factor \(q^{-d}\). Thus the same radius and time scale have three different observer-depth regimes.

* **Core dominated, \(\tau>\tau_*\).** Divide \(S\) by \(q^{-d}d^2\). Its limit is
  \[
  \frac{4q\pi^2}{b}\mathbb E[e^{2\pi^2\tau\kappa_b(X_s)}]
  +4q\pi^2\left(1-\frac1b+\left(1-\frac1q\right)
                  \frac{R_\tau}{1-R_\tau}\right).
  \]
  The angular part comes from ancestors at bounded depth from the core.
* **Observer dominated, \(\tau<\tau_*\).** Divide \(S\) by \(e^{-2\pi^2\tau_j d}\). Its limit is
  \(4\pi^2(q-1) R_\tau(R_\tau+1)/(R_\tau-1)^3\).
  The relevant ancestor is at bounded backward distance \(k=d-h\) from the observer. Its limiting spectral weight is proportional to \(k^2 R_\tau^{-k}\) for \(k\ge1\). In this regime the leading constant has forgotten the core type.
* **Critical window, \(d(\tau_j-\tau_*)\to\beta\).** Divide \(S\) by \(q^{-d}d^3\). Its limit is
  \[
  4\pi^2(q-1)\int_0^1 (1-x)^2 e^{-2\pi^2\beta x}\,dx .
  \]
  The angular source depth \(h/d\), weighted by its contribution to the diagonal return, has density proportional to this integrand. The purely radial mode is smaller by one power of d.

The first two constants follow by summing geometric series at the appropriate end, using \(\sum_{k\ge1}k^2 z^k=z(1+z)/(1-z)^3\); the critical constant is the full Riemann sum. These are statements about an orthogonal spectral decomposition of return counts, not about the genealogical depth of a particular random walk at its hitting time.

## Literal replay

The replay checks the exact off-core decomposition against 1,215 literal walk counts (including the nonradial sectors). The three further regimes follow from the uniform estimates above, not from a fit to those small cases.

```js
function full(q,j,s,a,d){
 const G=[];const V=()=>{G.push([]);return G.length-1;};
 const core=Array.from({length:[1,2,4*a+1][s]},()=>V()),add=(x,y)=>{G[x].push(y);G[y].push(x);};
 for(let i=1;i<core.length;i++)add(core[i-1],core[i]);
 const v=core[core.length>>1];let root=v;
 function branch(x,h,n,chosen){
  if(!h)return;
  for(let k=0;k<n;k++){const y=V(),ok=chosen&&k===0;add(x,y);if(ok&&j-h+1<=d)root=y;branch(y,h-1,q,ok);}
 }
 for(const u of core)branch(u,j,q+1-s,u===v);
 let R=G.map((_,x)=>BigInt(+(x===root)));for(let i=0;i<2*a;i++)R=G.map(N=>N.reduce((x,y)=>x+R[y],0n));return R[root];
}
function stepped(q,j,b,s,a,d){
 const zero=()=>Array(2*a+1).fill(0n),bin=k=>{let z=1n;for(let i=1;i<=k/2;i++)z=z*BigInt(k-i+1)/BigInt(i);return z;};
 let R=Array.from({length:j+1},zero);R[d][0]=1n;
 for(let t=0;t<2*a;t++){
  const U=Array.from({length:j+1},zero);
  for(let h=0;h<=j;h++)for(let i=0;i<=t;i++){
   if(h>0)U[h-1][i]+=R[h][i]*BigInt(h===1?b:q);
   if(h<j)U[h+1][i]+=R[h][i];
   if(h===0)U[0][i+1]+=R[h][i];
  }
  R=U;
 }
 return R[d].reduce((x,v,k)=>x+v*(k===0?1n:k%2||s===0?0n:s===1?1n:bin(k)),0n);
}
function folded(q,j,s,a,d){
 const b=q+1-s;let C=stepped(q,j,b,s,a,d);if(!d)return C;
 const den=BigInt(b)*BigInt(q)**BigInt(d-1);
 for(let h=0;h<d;h++){
  const c=h===0?BigInt(b-1):BigInt(b*(q-1))*BigInt(q)**BigInt(h-1);
  C+=c*stepped(q,j-h-1,q,0,a,d-h-1);
 }
 if(C%den)throw Error("noninteger");
 return C/den;
}
let c=0;for(const q of [2,3,5])for(let s=0;s<=2;s++)for(let j=0;j<=4;j++)for(let d=0;d<=j;d++)for(let a=0;a<=8;a++){
 if(full(q,j,s,a,d)!==folded(q,j,s,a,d))throw Error([q,s,j,d,a]);c++;
}
console.log({exactOffCoreChecks:c});

```
