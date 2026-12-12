# A silent three-cycle can hide its exact-count constraint from every three-position read

December 12, 2026. The carrier-conditioned [Hamilton mean](https://github.com/eliottcassidy2000/math/commit/c3b6f420f39c35d03e38ffd545763a736c59f679) and [moment transfer](https://github.com/eliottcassidy2000/math/commit/fd43ada78ec18804ad0ad8bc517850dcb72786d9) are complemented here by the **entire marked forward-position distribution** for one ordering. It is exact and consists only of consecutive quadratic and quartic Walsh coefficients.

Choose a labeled uniform tournament on \(n\ge4\) vertices, condition on the exact flip count of a specified relabeling, and independently choose a uniform vertex ordering. Let \(X_i=1\) if its step in position \(i\) follows the tournament arrow, and \(\eta_i=(-1)^{X_i}\), \(1\le i<n\). Put \(N=n-2\) and \(q=j/N\), where the conditioned flip count is \(1+2j\) for a transposition or \(2j\) for a 3-cycle. Relative to the law of \(n-1\) independent fair signs, the densities are:

**Transposition**
\[
 1+\frac{2(2q-1)}{n(n-1)}
      \sum_{i=1}^{n-2}\eta_i\eta_{i+1}.
\]

**3-cycle**
\[
 1+\frac{6(n-4)\delta}{n(n-1)(n-2)}
       \sum_{i=1}^{n-2}\eta_i\eta_{i+1}
   +\frac{6\Gamma}{n(n-1)(n-2)}
       \sum_{i=1}^{n-4}\eta_i\eta_{i+1}\eta_{i+2}\eta_{i+3},
\]
where
\[
 \delta=4q/3-1,\qquad
 \Gamma=\delta^2-\frac{16q(1-q)}{9(N-1)}.
\]
The last sum is empty at \(n=4\). All other Walsh coefficients vanish.

At the exact mean for a 3-cycle, \(q=3/4\) and \(n\equiv2\bmod4\), the quadratic term disappears. **Every marginal of at most three positions is exactly fair**, but each block of four consecutive positions has nonzero fourth moment \(-2/[n(n-1)(n-2)(n-3)]\). Independent tilted rows miss it: their analogue of \(\Gamma\) is \(\delta^2\), with no negative finite-population term. At the mean, the expected Hamiltonian count divided by the unconditioned mean is
\[
 1-\frac{2(n-4)}{n(n-1)(n-2)(n-3)}.
\]
In total variation, the entire forward-position law differs from the iid law by exactly
\[
 \frac{\mathbb E|\xi_1+\cdots+\xi_{n-4}|}
      {n(n-1)(n-2)(n-3)}
 \sim \sqrt{2/\pi}\,n^{-7/2},
\]
where the \(\xi_i\) are iid fair signs. Indeed the quartic products of successive length-four windows are independent under the iid law: fix the first three signs and then solve one new sign from each product successively. In contrast, the mean-conditioned transposition law is exactly iid.

## Proof

Condition first on the exceptional-row indicators. Given those indicators, different rows have independent orientation patterns, and every individual arc in a row is fair by reversal symmetry. Edges between two outsiders remain independent fair bits. Thus a nontrivial dependence inside one sampled ordering requires **two arcs from the same row**.

For two carrier vertices, the only such configuration is the three consecutive positions carrier–outsider–carrier. Its two sign bits have product expectation \(2Z-1\), where \(Z=1\) means the outside row disagrees on the two carrier vertices. At specified three positions the probability of the configuration is \(2/[n(n-1)]\), and \(\mathbb E Z=q\). It can occur only once, giving the first density.

For three carrier vertices there are three possibilities:
1. A consecutive triple carrier–outsider–carrier has sign-product mean \(4Z/3-1\). Conditional on a nonuniform row, its minority endpoint is uniform among the three, so the designated two carrier incidences disagree with probability \(2/3\). If the row is uniform, these forward-step signs are opposite.
2. A consecutive triple of carrier vertices has sign-product mean \(1-4I/3\), where \(I=1\) means its internal orientation is transitive. In a cyclic internal row the two forward bits agree; in a uniform transitive row they agree with probability \(1/3\).
3. Two outside rows can both be read twice exactly in the five-position pattern carrier–outsider–carrier–outsider–carrier. No internal doubled read can coexist with an outside doubled read. The product of the two sandwich coefficients has mean \(\Gamma\), since both outside rows come from the same exactly-\(j\) sample of \(N\) row indicators, giving covariance \(-q(1-q)/(N-1)\).

For specified three positions, counts of vertex orderings with an outside or internal sandwich are \(6(n-3)(n-3)!\) and \(6(n-3)!\), respectively. Their expectations are \(\delta\) and \(-\delta\); the two contributions subtract. A specified five-position double sandwich has \(6(n-3)!\) orderings. Expanding the product of the two row densities accounts for the two quadratic terms already counted in the single-window tally, and adds the quartic term once. There are no other joint reads. Dividing by \(n!\) yields the stated formula. This is a marked ensemble result, not a conclusion about individual Rédei–Berge polynomials or Chan–Pak coverage.

## Exact replay

Enumerates 47,434,752 tournament/order/carrier cases for \(n=4,5,6\). All 496 bins of the two forward-position distributions agree by integer cross multiplication.

```js
function* perms(a,i=0){
 if(i===a.length){yield a.slice();return;}
 for(let j=i;j<a.length;j++){[a[i],a[j]]=[a[j],a[i]];yield* perms(a,i+1);[a[i],a[j]]=[a[j],a[i]];}
}
const pop=w=>{let r=0;for(;w;w&=w-1)r++;return r;};
const sg=w=>pop(w)%2?-1:1;
let checks=0,coeffs=0;
for(let n=4;n<=6;n++){
 const E=[],ix=Array.from({length:n},()=>[]);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)ix[i][j]=ix[j][i]=E.push([i,j])-1;
 const N=n-2,V=2**(n-1),base=Array.from({length:n},(_,i)=>i);
 const paths=[...perms(base.slice())].map(p=>{
   let neg=0;const I=p.slice(1).map((x,i)=>{if(p[i]>x)neg^=1<<i;return ix[p[i]][x];});return [I,neg];
 });
 for(const type of [2,3]){
  const p=base.slice();p[0]=1;p[1]=type===2?0:2;if(type===3)p[2]=0;
  let neg=0;const tr=E.map(([a,b])=>{const r=ix[p[a]][p[b]];if(p[a]>p[b])neg^=1<<r;return 1<<r;});
  const out=Array.from({length:N+1},()=>Array(V).fill(0)), tot=Array(N+1).fill(0);
  for(let x=0;x<1<<E.length;x++){
   let f=x^neg;for(let y=x;y;y&=y-1)f^=tr[31-Math.clz32(y&-y)];
   const j=(pop(f)-(type===2?1:0))/2;
   for(const [I,neg] of paths){let w=neg;for(let i=0;i<I.length;i++)w^=(x>>I[i]&1)<<i;out[j][w]++;tot[j]++;checks++;}
  }
  for(let j=0;j<=N;j++)for(let w=0;w<V;w++){
   let S2=0,S4=0;for(let i=0;i<n-2;i++)S2+=sg((w>>i)&3);for(let i=0;i<n-4;i++)S4+=sg((w>>i)&15);
   const D=type===2?n*(n-1)*N:n*(n-1)*(n-2)*9*N*N*(N-1);
   const a=4*j-3*N;
   const R=type===2?D+2*(2*j-N)*S2:D+18*(n-4)*a*N*(N-1)*S2+6*(a*a*(N-1)-16*j*(N-j))*S4;
   if(BigInt(out[j][w])*BigInt(V)*BigInt(D)!==BigInt(tot[j])*BigInt(R))throw Error([n,j,w,type]);
   coeffs++;
  }
 }
}
console.log({checks,coeffs});
```
