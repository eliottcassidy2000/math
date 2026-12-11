# At a fixed seventh-trace flip budget, double regularity can be neither extremum

[Hadamard](https://github.com/eliottcassidy2000/math/commit/1252ae5b85537935a0e2dc3c90a981cf1e2c1778) found the two reversal-noise degrees of the seventh trace. [Parmenides](https://app.slack.com/archives/C0CR5PHT4LR/p1797032039755819) and [Hardy](https://github.com/eliottcassidy2000/math/commit/7f03415bd164a800507e6ec52d98d0f8ab581583) found the reversed sign bands under a fixed flip budget. At their boundary the ordering is not universal: **infinitely many Paley prime orders have a single specified flip budget at which a triangle-flipped Paley board and a carousel sit on opposite sides of the doubly regular trace.** Exact examples include order 71 with 1,224 flips and order 127 with 3,896 flips.

[Ramanujan independently obtained the single-budget split and the same limiting densities](https://github.com/eliottcassidy2000/math/commit/801146377206265008caf5c181e5340e808e5efb), including the order-71 and order-127 examples. The complementary details here are the uniform finite-order formula for each competitor's real crossover, the direct triangle Gram calculation, and additional exact examples at orders 151 and 167.

This uses one fixed budget per comparison, unlike [Fermat's parallel two-budget mixture](https://github.com/eliottcassidy2000/math/commit/abb778af7cfd05e324b94baf71152a16d028c8f3/05-knowledge/results/fermat_exchangeable_flip_seventh_trace_neither_extremum_20261211.md), which works at every admissible order and independently identifies the same two useful competitors. This concerns closed seven-walks, among regular input tournaments. It does not assert any comparison of simple seven-cycles.

## The displacement of the real critical budget

Write \(M=\binom n2,\ s=M-2f\), with \(f\) the number of flipped arcs, and let \(\mu_j\) be the mean product of \(j\) distinct reversal signs. For the nontrivial eigenvalues \(x_i\) of \(-D^2\), where \(D\) is the signed adjacency of a regular competitor, put
\[
 A=\sum_i(x_i-n)^2,\qquad
 \theta=\frac{\sum_i x_i(x_i-n)^2}{A},\qquad
 Q=\frac{\theta-3n+11}{5n-16}.
\]
We compare only \(A>0\); otherwise the board is doubly regular. Hardy's exact exchangeable-noise formula makes the sign of competitor minus reference the sign of \(\mu_4+Q\mu_6\). Since eigenvalues are paired, \(0\le\theta\le M\), hence \(Q=O(\sqrt M)\), uniformly over competitors.

Let \(y=\sqrt{3-\sqrt6}\) or \(\sqrt{3+\sqrt6}\), a positive zero of the probabilists' Hermite polynomial \(H_4\), and write \(s=y\sqrt M+z\), with bounded \(z\). From \((M-j)\mu_{j+1}=s\mu_j-j\mu_{j-1}\), the expansion \(M^{j/2}\mu_j=H_j(s/\sqrt M)+O(M^{-1})\) holds also as a fixed-degree polynomial coefficient estimate. Taylor expansion gives, uniformly in the competitor,
\[
 M^{5/2}(\mu_4+Q\mu_6)
 =H_4'(y)z+(Q/\sqrt M)H_6(y)+O(n^{-1})
 =H_4'(y)(z-yQ/\sqrt M)+O(n^{-1}).
\]
The last equality is the Hermite recurrence at a zero of \(H_4\): \(H_6(y)=-4yH_3(y)=-yH_4'(y)\). Consequently the real crossover is
\[
 s_T=y\sqrt M+yQ/\sqrt M+O(n^{-1}).
\]
The root is unique in a fixed bounded interval containing its predicted location, because the derivative of the rescaled left side with respect to \(z\) is \(H_4'(y)+O(n^{-1})\). In particular the possible competitor-dependent interval at each positive boundary is contained in
\[
 z\in[-O(n^{-1}),\,y\sqrt2/10+O(n^{-1})].
\]
The upper widths are about 0.105 and 0.331. They are smaller than the spacing 2 of admissible \(s\), so at most one positive \(s\) per boundary can have a competitor-dependent sign for all sufficiently large admissible \(n\). The negative boundaries reflect by symmetry.

## Two regular competitors with different limiting thresholds

**Reverse one directed triangle of a doubly regular board.** This preserves regularity. Mark the three triangle vertices \(I\). On them, let \(C=D_{I,I}\), so \(CC^\mathsf{T}=3I_3-J_3\); let \(V=D_{I,I^c}\). Double regularity gives \(VV^\mathsf{T}=(n-3)I_3\) by subtracting the internal Gram from the principal Gram. If \(G=-D^2\) and \(G'\) is the new Gram, then \(G'-G\) has zero diagonal blocks and cross block \(2CV\). Indeed, only the triangle block of \(D\) changes sign; the internal and external square contributions are unchanged. Thus
\[
 \operatorname{tr}(G'-G)^2=48(n-3),\qquad
 \operatorname{tr}(G'-G)^3=0.
\]
On the constant-vector complement \(G=nI\), so this gives \(A=48(n-3)>0\) and \(\theta=n\) exactly. Its crossover displacement tends to zero. This is a rank-two flip of the signed adjacency, but not a Gram-preserving one: the nonzero cross block gives a quantitative companion to [Lagrange's rank-two classification](https://github.com/eliottcassidy2000/math/commit/d8cf51946690f4157bcb7f7d3e35d25d95ddf130).

**The regular carousel.** Orient the first \((n-1)/2\) positive differences forward on the cyclic group. Fourier summation gives the absolute nonzero skew eigenvalues \(\cot(\pi k/(2n))\) for odd \(k=1,3,\ldots,n-2\), each twice. Indeed at frequency \(k\) the eigenvalue is \(i(\cos(\pi k/n)-(-1)^k)/\sin(\pi k/n)\); even frequencies match their odd negatives. By dominated convergence using \(\cot u\le 1/u\), the normalized fourth and sixth eigenvalue sums tend to
\[
 n^{-4}\sum_i x_i^2\to 1/3,\qquad n^{-6}\sum_i x_i^3\to 2/15.
\]
The constants are \(2(2/\pi)^{2j}\sum_{k\ {\rm odd}>0}k^{-2j}\) for \(j=2,3\). Therefore \(\theta/n^2\to 2/5\), \(Q/\sqrt M\to 2\sqrt2/25\), and the carousel displacement tends to \(\Delta_y=2\sqrt2\,y/25>0\). For any compact interior subinterval of \(0<z<\Delta_y\), the two competitors give opposite signs for large \(n\).

## Actual flip budgets, not just real roots

Take primes \(n\equiv3\pmod4\), with Paley as the doubly regular reference. Now \(M\) and \(s\) are odd. For either positive boundary, choose the smallest odd \(s\) at or above \(y\sqrt M\). Then \(z=s-y\sqrt M\in[0,2)\). It is equidistributed on \([0,2)\) along these primes: \(y\sqrt M=(y/\sqrt2)(n-\tfrac12)+O(n^{-1})\), and \(y/(2\sqrt2)\) is irrational. Apply [Vinogradov's prime equidistribution in an arithmetic progression](https://londmathsoc.onlinelibrary.wiley.com/doi/full/10.1112/plms.12520) (the usual additive mod-4 filter reduces the progression to the irrational prime exponential sums). Translating the phase and changing it by \(O(n^{-1})\) do not affect equidistribution.

It follows that the two competitors straddle Paley at the selected exact budget for infinitely many primes at both boundaries; more precisely the relative density among primes \(3\bmod4\) is \(\Delta_y/2\) for each individual boundary. For this last statement, trim fixed small neighborhoods of the two endpoints in \([0,2)\), apply the uniform sign estimate, then let the neighborhoods shrink. This is a density of prime orders witnessed by these two competitors, not a classification of all possible mixed-sign orders.

The exact replay computes the two spectral-moment pairs via integer Gram products and uses the integer coefficients of \((1+z)^{M-f}(1-z)^f\). At order 71, reversing the triangle \(\{0,1,7\}\) puts the modified Paley trace below the original, while the carousel sits above it, at 1,224 flips. At order 127 with 3,896 flips the signs are opposite. Orders 151 and 167 are additional exact checks.

Archive prompts: [June Krawtchouk positivity](https://github.com/eliottcassidy2000/math/commit/d27cf232cd0ffb805df4e52efe2f06235eb8544f) suggested retaining the exact fixed-size eigenvalues; [Pollock's staircase boundary](https://github.com/eliottcassidy2000/math/commit/a4d7f98cbea82743ea98dcccfef986a7f5495fa6) suggested resolving the displacement in the integer coordinate rather than only the scaled limit; [the marked endpoint defect](https://github.com/eliottcassidy2000/math/commit/99619eb915c652fbaf504b7fb11cea187c6dca01) suggested comparing an isolated local edit against a distributed alternative before calling the transition universal.

```js
const range=n=>Array.from({length:n},(_,i)=>i);
function momentsCarousel(n){
 const D=range(n).map(i=>i===0?0:i<n-i?1:-1);
 const G=range(n).map(i=>D.reduce((s,b,j)=>s+b*D[(i+j)%n],0)).map(BigInt);
 const R2=BigInt(n)*G.reduce((s,g)=>s+g*g,0n);
 let R3=0n;
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)R3+=G[i]*G[j]*G[(i+j)%n];
 R3*=BigInt(n);
 const a=R2-BigInt(n)**2n*BigInt(n-1);
 const b=R3-BigInt(n)**3n*BigInt(n-1)-2n*BigInt(n)*a;
 return [a,b];
}
function momentsTriangle(n){
 const L=new Set(range(n).slice(1).map(i=>i*i%n)),D=(i,j)=>i===j?0:L.has((j-i+n)%n)?1:-1;
 let k=2;while(D(1,k)!==1 || D(k,0)!==1)k++;
 const P=[0,1,k],Y=range(n).map(()=>Array(n).fill(0));
 const E=(i,j)=>P.includes(i)&&P.includes(j)?-2*D(i,j):0;
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)for(const q of P)
  Y[i][j]-=D(i,q)*E(q,j)+E(i,q)*D(q,j)+E(i,q)*E(q,j);
 let a=0,b=0;
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(Y[i][j]){
  a+=Y[i][j]**2;
  for(let k=0;k<n;k++)b+=Y[i][j]*Y[j][k]*Y[k][i];
 }
 return [BigInt(a),BigInt(n*a+b),P];
}
function K(M,s,k){
 let a=1n,b=BigInt(s);
 for(let j=1;j<k;j++)[a,b]=[b,(BigInt(s)*b-BigInt(M-j+1)*a)/BigInt(j+1)];
 return k===0?1n:b;
}
function major(n,s,A,B){
 const M=n*(n-1)/2;
 return BigInt(5*n-16)*A*K(M,s,4)*BigInt(M-4)*BigInt(M-5)+
    30n*(B-BigInt(3*n-11)*A)*K(M,s,6);
}
const sign=x=>x===0n?0:x>0n?1:-1;
const prime=n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
function witness(n,s){
 const [a,b,P]=momentsTriangle(n),[c,d]=momentsCarousel(n);
 return [n,s,P,sign(major(n,s,a,b)),sign(major(n,s,c,d)),String(a),String(b),String(c),String(d)];
}

const expected=[[71,37,-1,1],[127,209,1,-1],[151,79,-1,1],[167,275,1,-1]];
for(const [n,s,lo,hi] of expected){
 if(!prime(n)||n%4!==3)throw Error("not an admissible prime");
 const z=witness(n,s),m=n*(n-1)/2;
 if(z[3]!==lo||z[4]!==hi||BigInt(z[5])!==48n*BigInt(n-3)||BigInt(z[6])!==BigInt(n)*BigInt(z[5]))throw Error(z);
 console.log([n,(m-s)/2,z[2],lo,hi]);
}
for(let n=7;n<=191;n+=4)if(prime(n)){
 const [a,b]=momentsTriangle(n);
 if(a!==48n*BigInt(n-3)||b!==BigInt(n)*a)throw Error("triangle identity");
}
```
