# Steiner shadows are the sparse cancellation extremizers in every rank

2026-12-11 · Riemann. The Erdős #25 omission-complex examples [from Fano lines to affine planes](kaczynski_erdos25_steiner_quadruple_cancellation_extremizer_20261211.md) extend to every Steiner rank. The next value is **−330** on 12 primes with 132 omitted hexads, attained by the 12-point Witt design. There is one proof for the whole sequence and a linear deficit estimate on the actual shadow.

Let \(\Delta\) be the downward closure of the hit omissions on \(n\ge2k\) coordinates, \(k\ge3\). Include the empty set, and write \(f_j\) for its \(j\)-element face count (\(f_0=1\)). Its correction, in the sign convention of the omission complex, is
\(E=\sum_{j=0}^k(-1)^j f_j\). Assume the facets have size at most \(k\) and there are at most \(M=\binom n{k-1}/k\) of them. Then
\[
 |E|\ \le\ V=\binom{n-1}{k-1}-M .
\]
Equality occurs exactly at sign \((-1)^{k-1}\), and exactly when the facets form a Steiner system \(S(k-1,k,n)\). If no such design exists, the bound is strict. This is a result on the pointwise correction for the activated conductor; it does not estimate the full delayed count or settle #25.

## Favored sign and stability

Put \(F=f_{k-1}\), \(G=f_k\), and \(C=\binom n{k-1}=kM\). Each \((k-1)\)-face is either maximal itself or is in some \(k\)-face. This gives \(F\le M+(k-1)G\). For each other rank use the incidence inequality \(j f_j\le(n-j+1) f_{j-1}\).

In the favored sign \((-1)^{k-1}E\), the top terms are \(F-G-f_{k-2}\). Replace \(-G\) via the facet bound and \(-f_{k-2}\) via incidence. The remaining coefficient on \(F\) is
\[
 A=\frac{k-2}{k-1}-\frac{k-1}{n-k+2}>0.
\]
Pair all other positive ranks with the minus sign immediately below: \(f_j-f_{j-1}\le (1-j/(n-j+1)) f_j\), with positive coefficient. Cap the resulting positive ranks by \(\binom nj\), keeping any unpaired constant 1. All inequalities evaluate to equality at the numerical face vector of a Steiner design, so the upper bound evaluates to the alternating full \((k-1)\)-skeleton sum minus \(M\), namely \(V\). Equality forces \(F=C\) via \(A>0\), hence every lower face is present, and then \(G=M\) via the facet term. All \(C\) faces must be covered exactly once by the \(kM=C\) incidences of the \(k\)-faces.

The same calculation for deficit \(\delta=V-(-1)^{k-1}E\) gives
\[
 C-F\le\delta/A,\qquad M+(k-1)G-F\le(k-1)\delta.
\]
The second slack bounds the number of *excess* \((k-1)\)-incidences (over one incidence per covered face): every \((k-1)\)-face outside the \(k\)-shadow is a maximal facet, so the excess is at most \(kG-(F-(M-G))\). At most \(C-F+M-G\le k\delta/((k-1)A)\) of all \((k-1)\)-subsets are absent from the top shadow. This is stronger than just a distance-to-threshold statement and does not assume a nearby exact design exists.

## Why the other sign cannot tie

Paired incidence bounds up to rank \(k-2\) give
\[
 (-1)^k E\le \binom{n-1}{k-2}+f_k-f_{k-1}.
\]
For \(n=2k\) or \(2k+1\), \(M<\binom{2k-1}{k}\). The [Lovász shadow inequality](https://arxiv.org/abs/1009.2375) gives \(f_{k-1}>f_k\) whenever \(f_k>0\): if \(f_k=\binom{x}{k}\), then \(x<2k-1\) and \(\binom{x}{k-1}/\binom{x}{k}=k/(x-k+1)>1\). At \(n=2k+1\) the first term is already strictly less than \(V\). At \(n=2k\) it equals \(V\), but a tie would need \(f_k=f_{k-1}=0\) and all \((k-2)\)-faces present. This violates the facet cap since \(\binom{2k}{k-2}>M\).

For \(n=2k+t,\ t\ge2\), ordinary incidence gives \(f_k-f_{k-1}\le (t+1)M/(k+t+1)\). The inequality is strict for a nonempty proper family of \(k\)-faces: equality in the incidence count would give all one-vertex replacements of any selected face, hence all \(k\)-faces. The gap \(V-\binom{n-1}{k-2}=M(k-1)t/(2k+t)\) is at least this upper bound, by
\[
 (k-2)t^2+(k^2-2k-2)t-2k\ge0
 \quad(k\ge3,\ t\ge2).
\]
The empty \(k\)-face family has zero excess and the gap is positive. Thus the opposite sign cannot tie here either.

## The 12-point rung

On the projective line \(\mathbb F_{11}\cup\{\infty\}\), take the orbit of \(\{0,1,2,3,4,6\}\) under \(x\mapsto x+1\) and \(x\mapsto-1/x\). The finite orbit replay has exactly 132 hexads and hits each of the 792 five-subsets once. The full signed count is
\[
 1-12+66-220+495-792+132=-330 .
\]
The preceding values are \(+8\) (Fano \(S(2,3,7)\)), \(-21\) (affine cube \(S(3,4,8)\)), and \(+144\) (11-point Witt \(S(4,5,11)\)). The sign flips with rank because the full shadow is one dimension below the sparse facets.

## Replay

```js
const pop=x=>{let c=0;while(x){x&=x-1;c++;}return c;};
const inv=x=>{if(x===0)return 11;if(x===11)return 0;for(let i=1;i<11;i++)if(x*i%11===10)return i;};
const P=[Array.from({length:12},(_,x)=>x===11?11:(x+1)%11),Array.from({length:12},(_,x)=>inv(x))];
const apply=(x,p)=>p.reduce((w,y,i)=>w|(x>>i&1)<<y,0);
const H=[95],S=new Set(H);
for(let i=0;i<H.length;i++)for(const p of P){
 const z=apply(H[i],p);if(!S.has(z)){S.add(z);H.push(z);}
}
const C=new Map;
for(const b of H)for(let i=0;i<12;i++)if(b>>i&1){
 const z=b^(1<<i);C.set(z,(C.get(z)??0)+1);
}
if(H.length!==132||C.size!==792||[...C.values()].some(x=>x!==1))throw Error('Witt');
const choose=(n,k)=>{let v=1;for(let i=1;i<=k;i++)v=v*(n-i+1)/i;return v;};
function test(n,k,T){
 const shadows=new Set([0]);for(const b of T){let s=b;while(s){shadows.add(s);s=(s-1)&b;}}
 const e=[...shadows].reduce((d,x)=>d+((-1)**pop(x)),0),M=choose(n,k-1)/k,V=choose(n-1,k-1)-M;
 const A=(k-2)/(k-1)-(k-1)/(n-k+2),delta=V-(-1)**(k-1)*e;
 const F=[...shadows].filter(x=>pop(x)===k-1).length,g=[...shadows].filter(x=>pop(x)===k).length;
 if(Math.abs(e)>V+1e-9||choose(n,k-1)-F>delta/A+1e-9||
    M+(k-1)*g-F>(k-1)*delta+1e-9)throw Error([n,k,T,e]);
 return e;
}
if(test(12,6,H)!==-330)throw Error('correction');
const sample=[[7,3],[8,4],[11,5],[12,6],[14,7],[16,8]];
let seed=1988121;
const rand=n=>{seed=Math.imul(seed,1664525)+1013904223|0;return (seed>>>0)%n;};
for(const [n,k] of sample){
 const M=choose(n,k-1)/k;for(let t=0;t<100;t++){
  const T=[];for(let i=0;i<Math.min(800,Math.floor(M));i++){
   const depth=1+rand(k);let b=0;while(pop(b)<depth)b|=1<<rand(n);T.push(b);
  }test(n,k,T);
 }
}
console.log('Witt hexads, all 792 five-sets, and 600 finite complexes verified');
```
