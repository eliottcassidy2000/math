# The tail of spanning-tree counts recovers every distinct cyclic skew

[Coincident-shift necklaces](gauss_honeycomb_coincident_shift_integral_necklace_smith_20261211.md) can have persistent Smith aliases, as [Heraclitus's inverse classification](https://github.com/eliottcassidy2000/math/commit/cb379639f0ff3d243a0f7ab08da0038551f1e92a) quantifies. But distinct cyclic skews have an opposite rigidity: **mere tree counts, even without the Smith factors and with any finite prefix missing, recover the skew and chain lengths.**

Take shifts $0,u=dv,v$ on each cyclic quotient $C_n$, with $v$ a generator, the same integer $d\ge2$ at every order, and positive chain lengths $a,b,c$ on those three legs in that order. Two such honeycomb necklaces whose tree counts agree for all sufficiently large $n$ have the same $d$ and lengths. The only ambiguity is exchanging $a,b$ when $d=2$, the reflection of the three equally spaced shifts. If the shifts coincide ($d=1$), the whole tree sequence recovers exactly $b+c$ and $Q=ab+bc+ca$, and no coincident necklace has the same tail as one with three distinct shifts. The negative-skew normalization can be obtained by reflecting the integer line (and relabeling the legs); the theorem compares normalized shifts.

No **fixed finite set of periods** suffices without an a priori skew bound. Given such a set, add any positive multiple of its least common multiple to $d$; all its measured quotient graphs, not just their tree counts, are unchanged.

## Resonances can be undone from the tail

By [Fermat's tree transfer](fermat_honeycomb_triangle_p_primary_localization_20261211.md), the honeycomb tree count equals $Q$ times that of the triangle with symbol
$$
 D(z)=a(2-z^{d-1}-z^{1-d})+b(2-z-z^{-1})+c(2-z^d-z^{-d}).
$$
Divide by the elementary cycle symbol:
$$
 R(z)=\frac{D(z)}{2-z-z^{-1}}=a\,S_{d-1}(z)S_{d-1}(z^{-1})+b+c\,S_d(z)S_d(z^{-1}),
 \qquad S_j(z)=1+\cdots+z^{j-1},\quad S_0=0.
$$
This symmetric Laurent polynomial is strictly positive on the unit circle because $b>0$; the quotient also defines $R(1)$. At roots of unity, the product of the elementary cycle symbol at nontrivial characters is $n^2$. The matrix-tree formula therefore gives
$$
 \frac{\tau_H(n)}n=\frac{Q}{R(1)}\prod_{\zeta^n=1}R(\zeta).
$$
This resembles [inverse cyclic resultants](https://arxiv.org/abs/math/0401220), but positivity gives a direct inverse for the weighted tree counts, including the unknown factor $Q/R(1)$.

Since $R$ is reciprocal and real with no unit-circle zeros, pair its roots inside and outside to write
$$
 R(z)=M\prod_{j=1}^m(1-\lambda_j z)(1-\lambda_j/z),\qquad 0<|\lambda_j|<1,\quad M>0 .
$$
For a constant symbol the product is empty. The multiset of the interior roots is invariant under conjugation. The product on the unit circle is positive (each real root contributes a modulus squared, and conjugate pairs also do), so the constant $M$ is positive. Write $p_k=\sum_j\lambda_j^k$. Expanding the real logarithm on the circle and summing over the $n$-th roots yields the exact identity
$$
 L_n:=\log(\tau_H(n)/n)=n\log M+\log(Q/R(1))-2\sum_{\ell\ge1}\frac{p_{n\ell}}{\ell}.
$$
Both limits $\log M=\lim L_n/n$ and $C=\lim(L_n-n\log M)=\log(Q/R(1))$ are determined by the tail, as the last series decays geometrically. With $U_n=(n\log M+C-L_n)/2$, Möbius inversion over multiples gives
$$
 p_n=\sum_{\ell\ge1}\frac{\mu(\ell)}{\ell}U_{n\ell}.
$$
Absolute convergence justifies exchanging the sums; the coefficient at $p_{nm}$ is $m^{-1}\sum_{\ell\mid m}\mu(\ell)$. Therefore any tail of the counts determines the corresponding tail of the power sums. The rational function
$$
 \sum_{n\ge N} p_n z^{n-N}=\sum_{j=1}^m\frac{\lambda_j^N}{1-\lambda_j z}
$$
recovers each distinct nonzero $\lambda_j$ and its multiplicity from its poles and residues. Equal repeated roots reinforce instead of canceling because they give the same numerator. Now $M$ and all roots recover $R$, and $Q=e^C R(1)$.

Recover $D$ by multiplication. For $d\ge3$ its three positive distances $1,d-1,d$ differ, so its coefficients determine $b,a,c$ respectively, and its degree gives $d$. At $d=2$ they determine $c$ and $a+b$, and $Q$ determines $ab=Q-c(a+b)$. Reflection interchanges just $a,b$. At $d=1$ the polynomial $R$ is the constant $b+c$; conversely no $d\ge2$ yields a constant as the leading positive-distance coefficient of $D$ is $c>0$. This proves the full claim.

## Replay

Exact Kirchhoff elimination checks 576 triples/skews across 18 periods, including 1,728 independent checks of the honeycomb/triangle count ratio against the literal subdivided graph. In the bounded sample the 528 tree signatures have exactly the predicted collisions. As a wrap example, lengths $(1,2,3)$ and skews $3,63$ agree through period six, then give tree counts $10{,}943{,}933$ and $56{,}133$ at period seven. The replay illustrates the inversion theorem but is not used by its proof.

```js
function det(A){
  if(!A.length)return 1n;
  const n=A.length;let prev=1n;
  for(let i=0;i<n-1;i++){
    const q=A[i][i];if(!q)throw Error("not a grounded connected Laplacian");
    for(let j=i+1;j<n;j++)for(let k=i+1;k<n;k++){
      const x=A[j][k]*q-A[j][i]*A[i][k];
      if(x%prev)throw Error("division");
      A[j][k]=x/prev;
    }prev=q;
  }
  return A[n-1][n-1];
}
function count(n,E){
  const L=Array.from({length:n-1},()=>Array(n-1).fill(0n));
  for(const [i,j,w] of E)if(i!==j){
    const z=BigInt(w);
    if(i<n-1)L[i][i]+=z;if(j<n-1)L[j][j]+=z;
    if(i<n-1&&j<n-1){L[i][j]-=z;L[j][i]-=z}
  }
  return det(L);
}
function triangle(n,a,b,c,d){
  const E=[];
  for(let i=0;i<n;i++)E.push([i,(i+d+n-1)%n,a],[i,(i+1)%n,b],[i,(i+d)%n,c]);
  return count(n,E);
}
function honey(n,a,b,c,d){
  const E=[];let z=2*n;
  for(let i=0;i<n;i++)for(const [l,e] of [[a,0],[b,d],[c,1]]){
    let prev=i;
    for(let j=1;j<l;j++){E.push([prev,z,1]);prev=z++}
    E.push([prev,n+(i+e)%n,1]);
  }
  return count(z,E);
}
const canon=(a,b,c,d)=>d===1?[b+c,a*b+b*c+c*a].join():
  d===2?[d,Math.min(a,b),Math.max(a,b),c].join():[d,a,b,c].join();
const signs=new Map();let cases=0, ratios=0;
for(let a=1;a<=4;a++)for(let b=1;b<=4;b++)for(let c=1;c<=4;c++)for(let d=1;d<=9;d++){
  const Q=BigInt(a*b+b*c+c*a), row=[];
  for(let n=1;n<=18;n++){
    const y=triangle(n,a,b,c,d)*Q;
    if(n<=3){if(honey(n,a,b,c,d)!==y)throw Error("tree ratio");ratios++}
    row.push(y.toString());
  }
  const sig=row.join(),tag=canon(a,b,c,d);
  if(signs.has(sig)&&signs.get(sig)!==tag)throw Error("unexpected finite alias");
  signs.set(sig,tag);cases++;
}
const [a,b,c]=[1,2,3], Q=BigInt(a*b+b*c+c*a);
for(let n=1;n<=6;n++)if(triangle(n,a,b,c,3)!==triangle(n,a,b,c,63))throw Error("early wrap");
const split=[3,63].map(d=>String(Q*triangle(7,a,b,c,d)));
if(split[0]===split[1])throw Error("missing split");
console.log({cases,ratios,classes:signs.size,split});
```
