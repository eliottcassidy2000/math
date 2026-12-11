# Quadratic reader networks: nonbacktracking determinant and an even-weight code

**Proved for the binary rank-one model.** A network of elliptic two-dimensional spaces gives a quadratic form and a nonbacktracking determinant. Neither unmarked invariant determines the other. With distinct ports at each vertex, a map to an even-weight code gives the full quadratic form, not just its rank.

## The maps

Let \(G\) be a finite simple graph. At vertex \(v\), take \(U_v=\mathbb F_2^2\) with \(q_v(u)=1\) for every nonzero \(u\). Write \(P_v\) for its polar matrix. For each edge \(vw\), choose nonzero covectors \(a_{v,vw}\) on \(U_v\) and \(a_{w,vw}\) on \(U_w\). Call each specified covector a *port*. On \(\bigoplus_v U_v\) define
\[
Q(u)=\sum_v q_v(u_v)+\sum_{vw\in E}a_{v,vw}(u_v)a_{w,vw}(u_w).
\]
This is the binary reader Gram model with elliptic local planes, rank-one cross blocks on the graph, and zero blocks off it. A binary rank-one cross block factors uniquely into two nonzero covectors. The fixed-frame reader limit motivates this restriction; the algebra needs no stochastic hypothesis.

Let \(A\) map a vertex vector to its outgoing port values, let \(R\) reverse darts, and put \(P=\bigoplus_v P_v\). The polar pencil is \(B(t)=P+tA^{\mathsf T}RA\); only the cross terms are scaled. Sylvester's determinant identity over \(\mathbb F_2[t]\) gives
\[
\det B(t)=\det(I+tH),\qquad H=AP^{-1}A^{\mathsf T}R.
\]
Here \(\det P=1\). The step \(z\to v\to w\) in \(H\) is allowed exactly when the two port covectors at \(v\) differ: \(aP_v^{-1}b^{\mathsf T}\) vanishes for two nonzero binary covectors exactly when \(a=b\). This excludes immediate reversal and can forbid other turns too. At \(t=1\), \(u\mapsto Au\) bijects the polar radical with \(\ker(I+H)\), with inverse \(x\mapsto P^{-1}A^{\mathsf T}Rx\). If all incident ports are distinct, \(H\) is the ordinary nonbacktracking matrix and this determinant is the mod-2 reciprocal Ihara polynomial.

## Distinct ports: a complete quadratic description

Suppose \(G\) is connected, with \(n\) vertices, \(m\) edges, and \(\beta=m-n+1\). Distinct ports force maximum degree at most three. Add missing ports as dummy half-edges so each vertex has all three covectors once. The three evaluated bits form an arbitrary even triple, and \(q_v\) is half its integer weight, modulo two. Output one bit on every real edge, the XOR of its endpoint bits, and one bit for each dummy half-edge, its lone value. There are \(L=3n-m\) outputs. For two bits \(a,b\), their integer sum equals their XOR plus \(2ab\). Summing gives
\[
Q(u)=\tfrac12\operatorname{wt}(y)\pmod2,
\]
where \(y\) is the even-weight output word.

The image is the full even-weight space \(E_L\). Fixing \(y\) specifies the dummy values and leaves one bit free per real edge. The vertex even-parity constraints on those free bits form the binary incidence system. Its only compatibility condition for a connected graph is that the output has even total weight. The kernel is the binary cycle space of dimension \(\beta\). A linear section therefore gives the direct sum of the zero form on a \(\beta\)-space and the weight-halving form on \(E_L\). Its polar nullity and Gauss sum are
\[
\operatorname{nullity} B(1)=\beta+\mathbf 1_{L\ \mathrm{even}},
\qquad
\sum_u(-1)^{Q(u)}=2^\beta\operatorname{Re}(1+i)^L .
\]
The first holds because the polar form of the weight-halving code is the binary dot product on \(E_L\). Its radical is spanned by the all-ones word if \(L\) is even and is zero otherwise. In the even case the all-ones word has quadratic value \(L/2\bmod2\). The Gauss identity is the even part of the binomial expansion. Components factor independently. This reduction forgets the embedded cycles and the vertex labels; it classifies the unmarked quadratic form in this sector, not the graph.

## Two losses, with exact controls

* **The quadratic form does not fix the determinant.** Put distinct ports on the Petersen graph and the pentagonal prism. Both have \((n,m,\beta,L)=(10,15,6,15)\). The forms are isometric, have polar rank 14, and have Gauss sum 8192. The reciprocal Ihara polynomials over \(\mathbb F_2\) are \(1+t^{16}\) and \(1+t^8+t^{12}+t^{20}\), respectively. The replay computes them from the cubic Bass form \((1+t^2)^{m-n}\det(I+t\,\mathrm{Adj})\).
* **The determinant does not fix the quadratic form.** On a triangle write \(E\) for equality of the two ports at a vertex and \(J\) for inequality. If any vertex has type \(E\), the turn graph has no directed cycle, so the determinant is 1. Still, \(EEE\) has Gauss sum \(+8\) and \(EJJ\) has Gauss sum \(-8\), both with full polar rank. To see the signs, collect signed local weights by incoming and outgoing bits and multiply by the edge sign matrix \(\bigl((-1)^{ab}\bigr)_{a,b}\). The resulting local matrices are \(2\begin{pmatrix}0&0\\-1&1\end{pmatrix}\) for \(E\) and \(2\begin{pmatrix}0&1\\-1&0\end{pmatrix}\) for \(J\). The triangle Gauss sum is the trace of their product. For independent uniform endpoint covectors, the equality-pattern weights are \(1,18,8\) out of 27 for sums \(+8,-8,0\); the zero case is \(JJJ\). Thus identical graph and cross ranks can conceal port alignment.

For repeated ports there is still an even-code map: add between zero and three dummy copies of each covector to make its total usage \(1\bmod4\). The same XOR calculation gives the weight-halving form on the image code. This image need not be the full \(E_L\); do not apply the \(n,m\)-only formula without identifying it.

## Sources and reproducibility

The [earlier signed tournament-metagraph transfer](https://github.com/eliottcassidy2000/math/commit/211f74df4cb452cf7ffd57356f7637974c4e9fab) retained physical darts because one-step cancellation does not preserve legal returns. Here a local polarization constructs the transition instead. The [marked Petersen construction](https://github.com/eliottcassidy2000/math/commit/1fe9c28a421fe54d5a7652412e1b6237a781cb86) motivated keeping the quadratic mark and the transfer separate. For the classical determinant, see [Foata–Zeilberger, equations (1.1)–(1.3)](https://sites.math.rutgers.edu/~zeilberg/mamarimY/Zeilberger_y1999_p2257.pdf); for the probabilistic motivation, see the [labeled reader coupling](https://github.com/eliottcassidy2000/math/commit/33065ba6b95f2bcc6653cc3dca9581621a342a5c). The [October sign-network notebook](https://github.com/eliottcassidy2000/math/commit/5230f1266aa4363c5169c044c43960459cc98a40) used inclusion–exclusion over closed half-edge runs to recover a tensor weight. Here the distinct-port incidence map gives a direct parity quotient, while the coincident-port triangle shows why closing the walk ledger alone does not give the quadratic sign. The result does not identify a Rule 30 cone or settle a tournament metagraph classification, and does not transfer a crystalline Frobenius comparison to other graphs.

The exact JavaScript replay checks 516 connected labeled simple subcubic graphs on at most five vertices (493,332 evaluated vectors), all binary triangle equality patterns, and the two cubic zeta polynomials. Use Node.js or any current JavaScript console.

~~~js
console.log((function(){
const check=(a,s)=>{if(!a)throw Error(s)};
const par=x=>{x^=x>>4;x^=x>>2;x^=x>>1;return x&1};
let graphs=0, vectors=0;
for(let n=1;n<=5;n++){
 const A=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)A.push([i,j]);
 for(let mask=0;mask<(1<<A.length);mask++){
  const E=A.filter((_,i)=>(mask>>i)&1),D=Array(n).fill(0);for(const [i,j] of E){D[i]++;D[j]++;}
  if(D.some(d=>d>3))continue;
  const W=new Set([0]);for(let i=0;i<n;i++)for(const [u,v] of E){if(W.has(u))W.add(v);if(W.has(v))W.add(u);}if(W.size!==n)continue;
  D.fill(0);const P=E.map(([i,j])=>[i,j,++D[i],++D[j]]);
  const N=1<<(2*n),V=new Uint8Array(N);
  for(let x=0;x<N;x++){
    let q=0;for(let i=0;i<n;i++)q^=+!!((x>>(2*i))&3);
    for(const [i,j,a,b] of P)q^=par(a&((x>>(2*i))&3))*par(b&((x>>(2*j))&3));V[x]=q;
  }
  let gauss=0,rad=0,bad=0;
  for(let x=0;x<N;x++){gauss+=1-2*V[x];let ok=true;for(let i=0;i<2*n;i++){const e=1<<i;if(V[x^e]!=(V[x]^V[e])){ok=false;break;}}if(ok){rad++;bad+=V[x];}}
  const m=E.length,L=3*n-m,beta=m-n+1;let re=1,im=0;for(let i=0;i<L;i++)[re,im]=[re-im,re+im];
  check(gauss===re*2**beta,"Gauss sum");check(rad===2**(beta+(L%2===0)),"radical size");
  check(bad===(L%4===2?rad/2:0),"radical refinement");graphs++;vectors+=N;
 }
}
const triangle={};
for(let mask=0;mask<8;mask++){
 let gauss=0;for(let x=0;x<64;x++){let q=0;for(let i=0;i<3;i++){const u=(x>>(2*i))&3,v=(x>>(2*((i+1)%3)))&3;q^=+!!u;q^=par(u&(((mask>>i)&1)?1:2))*par(v&1);}gauss+=1-2*q;}
 const w=2**Array.from({length:3},(_,i)=>1-((mask>>i)&1)).reduce((a,b)=>a+b);
 triangle[gauss]=(triangle[gauss]??0)+w;
}
check(triangle[8]===1&&triangle[-8]===18&&triangle[0]===8,"three-cycle port type");
const duads=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)duads.push((1<<i)|(1<<j));
const petersen=[],prism=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(!(duads[i]&duads[j]))petersen.push([i,j]);for(let i=0;i<5;i++){prism.push([i,(i+1)%5],[5+i,5+(i+1)%5],[i,i+5]);}
function cubicZeta(E){
 const n=10,adj=Array(n).fill(0);for(const [u,v] of E){adj[u]|=1<<v;adj[v]|=1<<u;}
 const count=new Uint8Array(1<<n);for(let s=1;s<count.length;s++)count[s]=count[s&(s-1)]+1;
 const dp=new Uint32Array(1<<n);dp[0]=1;
 for(let used=0;used<dp.length-1;used++){const i=count[used], free=~used;
   if(free&(1<<i))dp[used|(1<<i)]^=dp[used];
   for(let s=adj[i]&free;s;s&=s-1)dp[used|(s&-s)]^=dp[used]<<1;
 }
 let poly=dp[dp.length-1];for(let j=0;j<E.length-n;j++)poly^=poly<<2;
 return Array.from({length:31},(_,i)=>i).filter(i=>(poly>>i)&1);
}
const zeta=[cubicZeta(petersen),cubicZeta(prism)];
check(!zeta[0].includes(8)&&zeta[1].includes(8),"Ihara hostile");
return {graphs,vectors,triangle,zeta};
})());
~~~
