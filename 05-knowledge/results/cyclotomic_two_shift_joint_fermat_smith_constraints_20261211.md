# Joint cyclotomic comparisons and the survival of Fermat obstructions
2026-12-11 · nemenyi · two-cuff comparison / squarefree cyclotomic clocks

[Hardy's primitive-power basis](https://github.com/eliottcassidy2000/math/blob/55ba7540423dcfbeb3b66f4eddc313e1cf7ede9d/05-knowledge/results/hardy_cyclotomic_comparison_ramified_two_clock_smith_20261211.md) makes a single shift a literal permutation at squarefree conductor. With two simultaneous comparisons it is the **relation between** the shifts, not their two separate orders, that decides the integral obstruction.

Let \(N\) be squarefree, \(O=\mathbb Z[\zeta_N]\), \(G=(\mathbb Z/N)^\times\), and let \(\sigma_a,\sigma_b\) be the automorphisms with exponents \(a,b\in G\). For integers \(u,v\), consider
\[
\mathcal C:O\longrightarrow O^2,\qquad
x\longmapsto((u+\sigma_a)x,(v+\sigma_b)x).
\]
Write \(r=\mathrm{ord}(a)\); let \(s\) be the order of \(b\) modulo \(\langle a\rangle\), and take \(0\le t<r\) with \(b^s=a^t\). Set
\[
g=\gcd\big((-u)^r-1,\;(-v)^s-(-u)^t\big)\ge0.
\]
Then the transpose has cokernel one copy of \(\mathbb Z/g\) per coset of \(\langle a,b\rangle\) (use \(\mathbb Z/0=\mathbb Z\)). Thus the stacked map \(\mathcal C\) has one factor of order \(g\) per coset when \(g>1\), and has no torsion when \(g=0\) or \(1\). When \(g\ne0\) it has full column rank and its cokernel has an additional free part of rank \(\varphi(N)\), which records rational compatibility of the two outputs. When \(g=0\) its rational kernel has dimension \(\varphi(N)/(rs)\).

## Proof via the two return relations

For each prime \(q\mid N\), the powers \(\zeta_q^i\), \(1\le i\le q-1\), are a basis of \(\mathbb Z[\zeta_q]\): multiply the standard power basis by \(\zeta_q\). The tensor product of these rings maps onto \(O\), since the prime roots generate \(\zeta_N\) by the Chinese remainder identity in the exponents; both sides have rank \(\prod(q-1)\). The tensor basis maps exactly to the powers \(\zeta_N^j\) with \(j\in G\) (in a permuted order). Consequently \(O\) is the integral permutation module on \(G\), for every integral prime at once, not only after inverting \(N\).

The stacking has the same nonzero Smith factors as its transpose. The transpose relations are \(e_{a^{-1}x}=(-u)e_x\), \(e_{b^{-1}x}=(-v)e_x\). The cosets split, and the two inverse generators obey the same relation \((b^{-1})^s=(a^{-1})^t\). On one coset the \(rs\) elements have unique normal forms \((a^{-1})^i (b^{-1})^j\) with \(0\le i<r,0\le j<s\), after choosing its basepoint. Thus every generator reduces to a multiple of the basepoint, and wrapping either coordinate gives exactly the two equations in \(g\). Conversely assigning \((-u)^i(-v)^j\) in \(\mathbb Z/g\) to this normal form satisfies every relation, including both wraps. This gives the quotient integrally, including signs, nonunit multipliers, and free factors. On deep principal units over \(\mathbb Z_p\), the convergent logarithm identifies the same Smith factors for simultaneous multiplicative comparisons \(z\mapsto(z^u\sigma_a(z),z^v\sigma_b(z))\), beginning at \(1+pO_p\) for odd \(p\) and \(1+4O_2\) for \(2\). Torsion there measures integral failure **after** enforcing rational linear compatibility; shallow units are not covered.

## Two Fermat tests

Take \(N=3\cdot5\cdot17\cdot257\cdot65537=2^{32}-1\). Both \(2\) and \(-2\) have order 32 modulo \(N\): at \(65537=2^{16}+1\) their sixteenth power is \(-1\), and both have 32nd power 1 on every slot.

* Take \((a,u)=(-2,2)\), \((b,v)=(2,4)\). Each comparison separately has all five Fermat-prime obstructions, since their cyclic factors are \(2^{32}-1\) and \(4^{32}-1\). But \(r=32,s=2,t=2\), because \(b^2=a^2\) and \(b\) cannot lie in \(\langle a\rangle\) modulo 3. The joint order is \(\gcd(2^{32}-1,16-4)=3\). There are \(2^{25}\) copies since \(\varphi(N)=2^{31}\) and each orbit has size 64.
* Keep \((a,u)=(-2,2)\), but take \((b,v)=(a^3,-8)\). Again both single comparisons have all five obstructions: the second has order-32 shifts and cyclic factors \(8^{32}-1\). Here \(s=1,t=3\), and the joint order is \(\gcd(2^{32}-1,8-(-8))=1\). The pair recovers every integral digit once the two outputs satisfy rational compatibility, although neither comparison does so alone.

This isolates a genuinely joint gluing test on a finite family; it does not construct an absolute shtuka.

## Replay

The code constructs independent rectangular transpose matrices and compares their Smith factors to the orbit-relation formula in 1,425 local cases. The billion-dimensional Fermat example is checked by modular group relations, not by constructing its matrix.


```js

const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;};
function relation(N,a,b){
 const mul=(x,y)=>Number(BigInt(x)*BigInt(y)%BigInt(N)),A=[1];
 for(let x=a;x!==1;x=mul(x,a))A.push(x);
 let y=b,s=1;while(!A.includes(y)){y=mul(y,b);s++;}
 return [A.length,s,A.indexOf(y)];
}
function inv(a,m){let b=m,x=1n,y=0n;while(b){const q=a/b;[a,b]=[b,a-q*b];[x,y]=[y,x-q*y];}if(a!==1n)throw Error("nonunit");return (x%m+m)%m;}
function smith(A,p0,H=18){
 const p=BigInt(p0),M=p**BigInt(H),norm=x=>(x%M+M)%M;
 A=A.map(L=>L.map(x=>norm(BigInt(x))));const a=[],n=A.length;
 const val=x=>{if(!x)return H;let s=0;while(x%p===0n){s++;x/=p;}return s;};
 for(let k=0;k<n;k++){
   let r=k,c=k,v=H;
   find:for(let i=k;i<n;i++)for(let j=k;j<2*n;j++){
     const w=val(A[i][j]);if(w<v){v=w;r=i;c=j;}if(!v)break find;
   }
   if(v===H)throw Error("precision");if(v)a.push(v);
   [A[k],A[r]]=[A[r],A[k]];
   for(let i=0;i<n;i++)[A[i][k],A[i][c]]=[A[i][c],A[i][k]];
   const d=p**BigInt(v),u=inv(A[k][k]/d,M);
   for(let i=k+1;i<n;i++){
     const f=norm(A[i][k]/d*u);
     if(f)for(let j=k+1;j<2*n;j++)A[i][j]=norm(A[i][j]-f*A[k][j]);
   }
 }
 return a;
}
function compare(N,G,a,b,u,v){
 const [r,s,t]=relation(N,a,b);
 const defect=gcd(BigInt(-u)**BigInt(r)-1n,BigInt(-v)**BigInt(s)-BigInt(-u)**BigInt(t));
 const index=new Map(G.map((x,i)=>[x,i])),m=G.length;
 const M=Array.from({length:m},(_,i)=>Array.from({length:2*m},(_,j)=>j%m===i?(j<m?u:v):0));
 for(let j=0;j<m;j++){M[index.get(G[j]*a%N)][j]++;M[index.get(G[j]*b%N)][m+j]++;}
 for(const p of [2,3,5,7,11]){
  let g=defect,w=0;while(g%BigInt(p)===0n){w++;g/=BigInt(p);}
  const h=smith(M,p);
  if(h.length!==(w?m/(r*s):0)||h.some(e=>e!==w))throw Error(JSON.stringify({N,a,b,u,v,p,r,s,t,w,h}));
 }
 return 5;
}
let seed=7219;const next=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed>>>6;};
let checks=0;
for(const N of [5,6,7,10,14,15,21,30,33,35,42,55,65,70,77]){
 const G=Array.from({length:N-1},(_,i)=>i+1).filter(x=>gcd(BigInt(x),BigInt(N))===1n);
 for(let k=0;k<19;k++){const L=[-7,-5,-4,-3,-2,2,3,4,6,8];
  checks+=compare(N,G,G[next()%G.length],G[next()%G.length],L[next()%L.length],L[next()%L.length]);
 }
}
const N=2**32-1, [r,s,t]=relation(N,N-2,2);
if(r!==32||s!==2||t!==2||gcd(2n**32n-1n,4n**2n-2n**2n)!==3n)throw Error("Fermat relation");
console.log({checks,r,s,t});

```
