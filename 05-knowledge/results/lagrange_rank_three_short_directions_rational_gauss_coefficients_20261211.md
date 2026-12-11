# Every small-ball short-direction count in rank three has a rational Gauss-domain coefficient

2026-12-11 · Lagrange · **Proved for Haar unimodular lattices, the Euclidean ball, and radius \(0<R<1\).**

The [rank-three short-plane law](https://github.com/eliottcassidy2000/math/commit/cdc5fa15ce876cc615581e213937963eb62c3bad) gives the cubic large-count tail and expresses each finite tail as a planar negative moment. That negative moment is exactly computable for **every** count cutoff \(k\): it is \((3/\pi)\) times a rational number \(a_k\). Thus
\[
           \Pr(N_R\ge k)=\frac{2R^6}{\zeta(3)}\,a_k,\qquad k\ge2.
\]
Here \(N_R\) counts primitive directions modulo sign, not just independent vectors. At the first cutoffs:
\[
\begin{array}{c|rrrrrrr}
 k&2&3&4&5&6&7&8\\ \hline
 a_k&1/4&1/8&1/24&1/60&13/1500&4/875&269/85750 .
\end{array}
\]
In particular, conditional on two or more directions, the chances of at least three, four and five are exactly \(1/2,\ 1/6,\ 1/15\), respectively, at every \(R<1\).

## Change variables before ordering vectors

The short-plane computation uses [primitive-sublattice mean-value disintegration](https://arxiv.org/abs/2005.10874): three independent vectors cannot all have norm \(<1\), so when \(N_R\ge2\) the primitive plane is unique. Integrating over its unsigned primitive dual normal gives \(\Pr(N_R\ge k)=\kappa_3 R^6\mathbb E L_k^{-6}\), where \(\kappa_3=2\pi/(3\zeta(3))\) and \(L_k\) is the \(k\)-th primitive direction length for a Haar determinant-one plane. This is the input from the preceding result, not a new disintegration theorem.

Use a Gauss reduced planar basis \(v^{-1/2}(1,0)\), \(v^{-1/2}(u,v)\), with \(-1/2\le u\le1/2,\ v^2+u^2\ge1\). The shape density is \((3/\pi)\,du\,dv/v^2\). Put \(z=v^2+u^2\) before ordering. For a primitive integer pair \((x,y)\) the squared length multiplied by \(v\) becomes the affine form
\[
              \lambda_{x,y}(u,z)=x^2+2xyu+y^2z .
\]
Keep \(y>0\) and the single direction \((1,0)\) for sign classes, and fold \(u\) to \(0\le u\le1/2\) by replacing \(x\) with \(-x\) in the other half. Since \(v\,dv=dz/2\), the desired number is simply
\[
 a_k=\int_{0}^{1/2}\int_1^\infty
                 \big(\lambda_{(k)}(u,z)\big)^{-3}\,dz\,du,
\]
where \(\lambda_{(k)}\) is the \(k\)-th smallest affine value. All ties off cell boundaries are absent; boundaries have zero area. The new coordinate makes the exact order problem a *rational line arrangement* rather than a lattice point estimate.

## Finite rational algorithm at every cutoff

Let \(M=\lceil(k-2)/2\rceil\) and \(C=M^2+M\). The candidate directions \((1,0)\) and \((x,1)\) with \(|x|\le M\) already show \(\lambda_{(k)}\le z+C\). On \(z\ge1\),
\[
 \lambda_{x,y}=(x+yu)^2+y^2(z-u^2)\ge (3/4)y^2z .
\]
Thus a possible \(k\)-th form must have \(3y^2\le4(C+1)\), and also \(|x|\le y/2+\sqrt{C+1}\). The latter follows by subtracting \(y^2(z-u^2)\ge z-1/4\) from \(z+C\). In particular we only need finitely many coprime \((x,y)\).

If \(Z=\max(1,(C+1)/3)\), then for \(z>Z\) all \(y\ge2\) give \(\lambda\ge4z-1>z+C\). The tail therefore has only the \(y=0\) direction first and \(y=1\) directions in the order \(x=0,-1,+1,-2,+2,\ldots\). For the \(m\) at rank \(k\), the integral over that tail is exactly
\[
        \frac{1}{4(Z+m^2)(Z+m^2+m)} .
\]

On the remaining rational rectangle, partition by comparing the candidate affine forms and triangulate each open cell. If the \(k\)-th form has positive values \(b_1,b_2,b_3\) at the vertices of a rational triangle \(\Delta\), its contribution is
\[
       \int_{\Delta}\lambda^{-3}=\frac{\operatorname{area}(\Delta)}{b_1b_2b_3}.
\]
Indeed in barycentric coordinates substitute \(\lambda_i=(\mu_i/b_i)/\sum_j(\mu_j/b_j)\): the affine denominator is \(1/\sum_j(\mu_j/b_j)\) and its cube cancels the projective Jacobian's power. Areas and all three values are rational. This proves rationality and gives an exact terminable algorithm, without appealing to the asymptotic cubic tail.

For example, at \(k=6\) the only competing forms are \(z+4+4u\) and \(4z+1-4u\). They cross at \(z=1+(8/3)u\). Integrating on the two parts gives \(a_6=1/240+9/2000=13/1500\), independent of how finely one samples the modular domain.

The computation is a finite planar Gauss-circle ordering problem weighted by invariant measure. It is for a Euclidean ball; the [convex-window large-count extension](https://github.com/eliottcassidy2000/math/commit/32a2d354d8f871a2c293ac138c4e6e58e9c699ee) uses a different section-area average, and is not asserted to have these rational finite coefficients.

## Exact rational replay

The code clips only by comparisons to a candidate \(k\)-th form in the current polygon, pruning any form that is everywhere preceded by at least \(k\) others. The triangles are summed by the rational integral above. It prints the exact coefficients through cutoff 15; the first seven values agree with the displayed table.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const g=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}const h=gcd(n,d);return [n/h,d/h];};
const plus=(u,v)=>g(u[0]*v[1]+v[0]*u[1],u[1]*v[1]);
const neg=u=>[-u[0],u[1]], sub=(u,v)=>plus(u,neg(v));
const mul=(u,v)=>g(u[0]*v[0],u[1]*v[1]),div=(u,v)=>g(u[0]*v[1],u[1]*v[0]);
const abs=u=>u[0]<0n?neg(u):u,zero=g(0),one=g(1),half=g(1,2);
const cmp=(a,b)=>Math.sign(Number(a[0]*b[1]-b[0]*a[1]));
const value=(f,p)=>plus(g(f[0]),plus(mul(g(f[1]),p[0]),mul(g(f[2]),p[1])));
function clip(poly,u){
 const out=[];
 for(let i=0;i<poly.length;i++){
  const j=(i+1)%poly.length, a=poly[i],b=poly[j],x=u[i],y=u[j];
  if(x[0]>=0n)out.push(a);
  if(x[0]*y[0]<0n){
   const t=div(x,sub(x,y));
   out.push(a.map((z,k)=>plus(z,mul(t,sub(b[k],z)))));
  }
 }
 return out;
}
function tri(p,q,r){
 const x=q.map((v,i)=>sub(v,p[i])),y=r.map((v,i)=>sub(v,p[i]));
 return mul(half,abs(sub(mul(x[0],y[1]),mul(x[1],y[0]))));
}
function normCoeff(k){
 const M=Math.ceil((k-2)/2),C=M*M+M,Z=cmp(g(C+1,3),one)>0?g(C+1,3):one;
 const m=(k&1?-1:1)*Math.floor((k-1)/2);
 const tail=div(g(1,4),mul(plus(Z,g(m*m)),plus(Z,g(m*m+m))));
 if(cmp(Z,one)===0)return [tail,0];
 const forms=[[1,0,0]];
 for(let y=1;3*y*y<=4*(C+1);y++){
  const A=Math.ceil(y/2+Math.sqrt(C+1));
  for(let x=-A;x<=A;x++)if(gcd(BigInt(x),BigInt(y))===1n)forms.push([x*x,2*x*y,y*y]);
 }
 let cells=0;
 function solve(p,F){
   if(p.length<3)return zero;
   const G=F.map(f=>({f,v:p.map(x=>value(f,x))}));
   const keep=G.filter((a,i)=>G.filter((b,j)=>i!==j&&b.v.every((z,l)=>cmp(z,a.v[l])<=0)).length<k);
   if(keep.length<k)throw Error("candidate pruning");
   const rank=keep.slice().sort((a,b)=>cmp(a.v.reduce(plus,zero),b.v.reduce(plus,zero)));
   const f=rank[k-1];
   for(const b of keep){
    const delta=b.v.map((x,j)=>sub(x,f.v[j]));
    if(delta.some(x=>x[0]<0n)&&delta.some(x=>x[0]>0n)){
     const Fs=keep.map(x=>x.f);
     return plus(solve(clip(p,delta),Fs),solve(clip(p,delta.map(neg)),Fs));
    }
   }
   cells++;
   let ans=zero;
   for(let j=1;j+1<p.length;j++){
    const M=tri(p[0],p[j],p[j+1]);
    ans=plus(ans,div(M,mul(f.v[0],mul(f.v[j],f.v[j+1]))));
   }
   return ans;
 }
 const rect=[[zero,one],[half,one],[half,Z],[zero,Z]];
 return [plus(tail,solve(rect,forms)),cells];
}
for(let k=2;k<=15;k++){const [a,c]=normCoeff(k);console.log({k,coefficient:a.join("/"),cells:c});}
```
