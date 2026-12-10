# Residual isometry orbits of a pure odd-prime cyclotomic toric block
2026-12-10 · Lagrange

The [prime-order toric census](https://github.com/eliottcassidy2000/math/commit/e74abaae0c8b8009aec0dc91250722807841113d) counts raw labels; the [negative two-cycle model](https://github.com/eliottcassidy2000/math/commit/932e04acf485feb4ea9bb72e3b3a219c18506045) shows why quotienting by residual isometries is a separate problem. In the pure odd-prime cyclotomic case the orbit-size histogram is explicit and comes from a truncated polynomial algebra. This concerns fixed labeled descent and fixed monodromy, not geometric realizability or a finite comparison lifting theorem.

Let \(p\) be odd, \(O=\mathbb Z_p[\zeta_p]\), \(G\) multiplication by \(\zeta_p\) on \(O\), \(N\) any fixed nondegenerate integral symmetric monodromy matrix satisfying \(GNG^{\mathsf t}=N\). The raw symmetric label group is \(\operatorname{coker}(Q\operatorname{Sym}^2 G-1)\) as in the cited census. Classify it under integral torus centralizers of \(G\) preserving \(N\). When \(b=v_p(Q-1)\ge1\), put \(d=(p-1)/2\). There are exactly \(p^{bd}\) singleton orbits, and exactly \(p^{bd-1}(p-1)\) orbits of each size \(p,p^2,\ldots,p^d\). The total number of orbits is
\[
p^{bd}\big(1+d(1-1/p)\big).
\]
When \(p\nmid Q-1\) the raw group is zero.

## The symmetric label is a fixed subring

Put \(q=Q^{-1}\), \(\delta=q-1\), \(x=\zeta_p\), \(\pi=x-1\). The tensor quotient before imposing symmetry is
\[
\mathbb Z_p[X,Y]/(\Phi_p(X),\Phi_p(Y),XY-q)
 = O/(\Phi_p(q/x)),
\]
where the flip \(\sigma\) exchanges \(x\) and \(q/x\). Since \(2\) is a unit, the symmetric quotient identifies with the fixed subgroup, hence fixed subring \(S\). The Taylor expansion of \(\Phi_p(q/x)\) at \(x^{-1}\) starts at \(\delta x^{-1}\Phi_p'(x^{-1})\); the constant term vanishes. At a primitive root \(u\), \(\Phi_p'(u)=p u^{p-1}/(u-1)\), of \(\pi\)-valuation \(p-2\). The higher terms are divisible by \(\delta^2\), of valuation strictly above \(b(p-1)+p-2\). Therefore the ring before the flip is \(O/\pi^\ell\), \(\ell=b(p-1)+p-2\).

On the associated graded ring \(\sigma\) acts by \((-1)^k\) in degree \(k\): \(q/x-1\equiv-\pi\bmod\pi^2\). Taking fixed groups is exact by the averaging projector. In particular \(|S|=p^{(b+1)d}\). The reduced quotient
\[
A=(O/\pi^{p-2})^\sigma=\mathbb F_p[z^2]/((z^2)^d),\qquad z=(x-1)/(x+1),
\]
has additive size \(p^d\), the reduction \(S\to A\) is surjective, and multiplication by \(\delta\) identifies \(A\) with the square-zero ideal \(\delta S\). Here the flip reduces to \(x\mapsto x^{-1}\) and hence \(z\mapsto-z\) on \(A\)'s ambient ring.

## Norm-one units act by every first-order multiplier

The integral centralizer is \(O^\times\). The adjoint dictated by \(N\) takes \(G\) to \(G^{-1}\), so on the centralizer it is \(f(x)\mapsto f(x^{-1})\); preservation of \(N\) is precisely norm one. Its action on the tensor quotient, and on \(S\), is multiplication by \(f(x)f(q/x)\). Taylor expansion and the exact norm identity give
\[
f(x)f(q/x)=1+\delta D\log f(x^{-1}),\qquad D=u\,d/du,
\]
where the second term is computed modulo \(\pi^{p-2}\); equivalently use \(Df/f\), including when the constant term of the unit is \(-1\). The multiplier is fixed by the flip, so the image is contained in \(1+\delta A\).

For surjectivity, work first modulo \(p\) in \(O/pO=\mathbb F_p[z]/z^{p-1}\). Logarithm and exponential for units congruent to one in \(z\) are the usual truncated series (all necessary denominators are prime to \(p\)). For any odd polynomial \(h(z)\) of degree at most \(p-2\), lift \(\exp(h/2)\) to an integral unit \(u\) and set \(f=u/\bar u\). Its truncated logarithm is \(h\). Differentiation before evaluating at \(x^{-1}\) induces \((1-z^2)d/dz/2\), since \(z=(x-1)/(x+1)\). The odd exponents \(1,3,\ldots,p-2\) differentiate bijectively onto the even exponents \(0,2,\ldots,p-3\); multiplication by \(1-z^2\) is invertible there. Differentiation loses one power of \(\pi\), so changes of the lift modulo \(p\) do not affect the answer modulo \(\pi^{p-2}\). Thus all \(1+\delta A\) occur.

For a label \(s\in S\) the orbit is exactly \(s+\delta(\bar s A)\), where \(\bar s\) is its image in \(A\). If \(\bar s=0\) it is fixed; otherwise for \(t=z^2\) let \(i\) be its \(t\)-adic valuation. The orbit size is \(p^{d-i}\) and there are \(p^{bd}(p-1)p^{d-i-1}\) labels in that stratum. This yields the count and gives a complete orbit criterion without choosing Smith coordinates.

## Finite replay

The following independently enumerates the fixed quotient in the integral \(\pi\)-basis, applies norm-one units \((1+\pi^k)/(1+(x^{-1}-1)^k)\) for odd \(k\), and measures actual orbits. The basis relations are \(\Phi_p(1+\pi)=0\), \(p^{b+1}=0\), and \(p^b\pi^{p-2}=0\). For \((p,b)=(3,1),(3,2),(5,1)\) the histograms are respectively \(\{1:3,3:2\},\{1:9,3:6\},\{1:25,5:20,25:20\}\).
```js
function check(p,b) {
 const n=p-1, m=p**(b+1), l=(b+1)*n-1, d=n/2;
 const q=m-p**b+1; // inverse of Q=1+p^b modulo m
 const mod=(v,m)=>(v%m+m)%m, c=Array(n).fill(1);
 const choose=(a,k)=>{let t=1;for(let i=1;i<=k;i++)t=t*(a-i+1)/i;return Math.round(t);};
 for(let i=0;i<n;i++)c[i]=choose(p,i+1);
 const canon=a=>a.map((v,i)=>mod(v,i===n-1?p**b:m));
 const mul=(a,b)=>{
   let t=Array(2*n-1).fill(0);
   for(let i=0;i<n;i++)for(let j=0;j<n;j++)t[i+j]=mod(t[i+j]+a[i]*b[j],m);
   for(let i=t.length-1;i>=n;i--)for(let j=0;j<n;j++)
     t[i-n+j]=mod(t[i-n+j]-t[i]*c[j],m);
   return canon(t.slice(0,n));
 };
 const one=canon([1,...Array(n-1).fill(0)]), zero=one.map(()=>0);
 const add=(a,b)=>canon(a.map((v,i)=>v+b[i]));
 const sub=(a,b)=>canon(a.map((v,i)=>v-b[i]));
 const scale=(a,c)=>canon(a.map(v=>v*c));
 const pow=(a,k)=>{let v=one;for(let i=0;i<k;i++)v=mul(v,a);return v;};
 const val=a=>a.join(",");
 const x=one.slice();x[1]=1;
 const w=sub(scale(pow(x,p-1),q),one), wP=[one];
 for(let k=1;k<n;k++)wP[k]=mul(wP[k-1],w);
 const inv1=a=>{let y=one,t=one;for(let k=1;k<l;k++){t=scale(mul(t,a),-1);y=add(y,t);}return y;};
 const at=(y,k)=>add(one,pow(sub(y,one),k));
 const coeff=(y,k)=>mul(at(y,k),inv1(sub(at(pow(y,p-1),k),one)));
 const swap=y=>y.reduce((a,b,k)=>add(a,scale(wP[k],b)),zero);
 const actions=[];
 for(let k=1;k<=p-2;k+=2){
   const f=coeff(x,k), h=mul(f,swap(f));
   if(val(swap(h))!==val(h))throw Error("not fixed");
   actions.push(h);
 }
 const seen=new Set(), hist={};
 const visit=y=>{
   if(val(swap(y))!==val(y)||seen.has(val(y)))return;
   const Q=[y];seen.add(val(y));
   for(let j=0;j<Q.length;j++)for(const a of actions){
     const z=mul(Q[j],a), k=val(z);
     if(!seen.has(k)){Q.push(z);seen.add(k);}
   }
   hist[Q.length]=(hist[Q.length]||0)+1;
 };
 const digits=(a=[],i=0)=>{
   if(i===n){visit(a);return;}
   for(let v=0;v<(i===n-1?p**b:m);v++)digits([...a,v],i+1);
 };
 digits();
 if(seen.size!==p**((b+1)*d))throw Error("label count");
 if(hist[1]!==p**(b*d))throw Error("fixed");
 for(let i=1;i<=d;i++)if(hist[p**i]!==p**(b*d-1)*(p-1))throw Error("orbit size");
 return {p,b,hist};
}
for(const [p,b] of [[3,1],[3,2],[5,1]])console.log(check(p,b));
```
