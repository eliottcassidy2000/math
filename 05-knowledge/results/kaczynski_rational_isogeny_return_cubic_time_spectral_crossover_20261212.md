# Cubic-time crossover for rational isogeny returns

Continue [Hadamard's point, edge and line fixed subtrees](hadamard_rational_same_prime_isogeny_flags_ball_edge_apartment_20261212.md) and [Euler's short-time decoding](euler_isogeny_closed_returns_identify_core_and_root_depth_20261212.md). Short returns first distinguish those cores after a boundary delay. At long times the spectral edges reveal another clock: **as the radius j grows, their growth-rate differences are of order \(j^{-3}\)**. There is a common exact crossover limit at that scale, including the line's continuous spectrum.

Write q for the tree branching factor (the isogeny prime, not the base field size), \(s=0,1,2\) for point/edge/line, and \(b=q+1-s\) for the number of attached branches. Start on the core. Let \(C_{s,j}(a)\) count length \(2a\) returns in its radius-j tube. Let \(X_s\) have the spectral law at a vertex of the core itself: 0 for the point, uniform on \(\{-1,1\}\) for the edge, and \(2\cos\Theta\) with \(\Theta\) uniform on \([0,2\pi]\) for the line. Define
\[
 \kappa_b(x)=\frac{b}{2q-b-x\sqrt q}.
\]
The denominator is positive throughout the relevant range. If \(j\to\infty\) and \(a/j^3\to\tau\in(0,\infty)\), then
\[
 \boxed{\displaystyle
 \frac{j^3 C_{s,j}(a)}
 {(4q)^a\exp(-\pi^2 a/(j+1)^2)}
 \;\longrightarrow\;
 \frac{4q\pi^2}{b}\,\mathbb E\!\left[
 \kappa_b(X_s)^2 e^{2\pi^2\tau\kappa_b(X_s)}\right].}
\]
The edge has two contributing bands at this scale, even though only one positive band survives at its fixed-radius longest times; the line keeps an entire integral rather than just its maximizing frequency.

## Radial fiber and its boundary phase

At a core site, the local spectral measure only sees the radial combination in its b attached branches. Use normalized indicator vectors for these levels. The first off-diagonal coefficient is \(\sqrt b\), followed by \(\sqrt q\). Diagonalize the core adjacency by its vertex spectral measure to obtain a fiber \(J_x\) on depths \(0,\ldots,j\) with diagonal x at 0 and zero elsewhere, and these off-diagonal coefficients. Hence \(C_{s,j}(a)=\mathbb E[(J_{X_s}^{2a})_{00}]\). The entire fiber operation is just the Schur elimination of the branch excursions.

For \(j\ge1\) the highest positive eigenvalue \(\lambda=2\sqrt q\cos\theta\) satisfies
\[
 \lambda-x=b\,\frac{U_{j-1}(\lambda/(2\sqrt q))}
                        {\sqrt q\,U_j(\lambda/(2\sqrt q))},
\]
where \(U_k\) is the Chebyshev polynomial of the second kind; the quotient follows by the one-branch tridiagonal determinant recurrence. Above the highest pole of the branch, the left side minus the right side is strictly increasing, from negative infinity to positive at \(2\sqrt q\). Thus the top eigenvalue is unique there. Substituting the sine formula gives
\[
 (j+1)\theta+\delta_b(x,\theta)=\pi,\qquad
 \delta_b(x,\theta)=\arctan\frac{b\sin\theta}{(2q-b)\cos\theta-x\sqrt q}
\]
near \(\theta=0\). Uniformly over the allowed real x, \(\delta_b=\kappa_b(x)\theta+O_q(\theta^3)\), so
\[
 \theta=\frac{\pi}{j+1+\kappa_b(x)}+O_q(j^{-4}).
\]
This expansion holds through the whole x band. The only fiber eigenvalue at that positive edge is this top one: for angles at most \(3\pi/(2(j+1))\) the boundary equation has positive denominator, strictly increasing phase for large j, and only one permitted multiple of \(\pi\). All other positive eigenvalues are therefore separated in absolute scale by \(c_q/j^2\). The negative edge is identical by \(J_{-x}\) being unitarily conjugate to \(-J_x\) by alternating signs.

Consequently the spectral radius of the tube is the top equation with \(x=s\), and
\[
 \lambda_{s,j}
 =2\sqrt q-\frac{\sqrt q\,\pi^2}{(j+1+\kappa_b(s))^2}+O_q(j^{-4}).
\]
The three boundary lengths strictly increase with s (their values are \((q+1)/(q-1),\,q/(q-\sqrt q),\,(\sqrt q+1)/(\sqrt q-1)\)). The differences of the spectral radii are therefore of order \(j^{-3}\), not \(j^{-2}\).

## Root spectral mass and time scaling

Normalize a top eigenvector to value 1 at the core, in the physical tree. At a vertex of branch depth d its value is
\(q^{-d/2}\sin((j-d+1)\theta)/\sin((j+1)\theta)\) by the same branch recurrence. Therefore its squared norm per core fiber is
\[
 D_j(x)=1+\frac{b}{q}\frac{\sum_{k=1}^{j}\sin^2(k\theta)}
                               {\sin^2((j+1)\theta)},\qquad
 (J_x\text{'s top projector})_{00}=D_j(x)^{-1}.
\]
Uniformly in x, \(D_j(x)\sim b j^3/(2q\pi^2\kappa_b(x)^2)\): the numerator sum is a Riemann sum with limit one-half after division by j, while the denominator is asymptotic to \(\kappa_b(x)^2\pi^2/j^2\).

For \(a/j^3\to\tau\), the non-leading bands contribute exponentially little after scaling, because their \(j^{-2}\) gap is paid over order \(j^3\) steps. For each leading band,
\[
 a\bigl(2\log\cos\theta+\pi^2/(j+1)^2\bigr)
 \longrightarrow 2\pi^2\tau\kappa_b(x)
\]
uniformly in x. Average the root projector contribution over \(X_s\), doubling to count the negative edge because \(X_s\) is symmetric. This proves the formula. It is a closed-return law at a core root, not a first-passage law and not a claim that its asymptotics automatically extend unchanged to an off-core root.

For a fixed nonnegative core distance d on the line there is also a marked-endpoint version: if the walk length is \(2a+d\), normalize instead by \((2\sqrt q)^{2a+d}\exp(-\pi^2a/(j+1)^2)\). The same boxed formula holds with \(\cos(d\Theta)\) inserted in the integrand. The core Fourier transform supplies this multiplier; the negative spectral edge contributes with the same sign after using the walk parity. This separates two endpoint marks that a core-return count alone does not encode.

## Replay

The first check compares 324 exact literal walks with the radial fiber. The second checks the leading-fiber approximation and the limiting profile numerically (convergence at large positive tau is slower near the split-line edge). The proof concerns the finite local isogeny geometry, not a global intersection or height inequality.

```js
function literal(q,j,s,a){
 const G=[];const V=()=>{G.push([]);return G.length-1;};
 const core=Array.from({length:[1,2,4*a+1][s]},()=>V()),add=(x,y)=>{G[x].push(y);G[y].push(x);};
 for(let i=1;i<core.length;i++)add(core[i-1],core[i]);
 function branch(x,h,n){if(!h)return;for(let j=0;j<n;j++){const y=V();add(x,y);branch(y,h-1,q);}}
 for(const x of core)branch(x,j,q+1-s);
 const u=core[core.length>>1];let R=G.map((_,x)=>BigInt(+(x===u)));
 for(let i=0;i<2*a;i++)R=G.map(N=>N.reduce((x,y)=>x+R[y],0n));return R[u];
}
function folded(q,j,s,a){
 const b=q+1-s,zero=()=>Array(2*a+1).fill(0n),bin=k=>{let z=1n;for(let i=1;i<=k/2;i++)z=z*BigInt(k-i+1)/BigInt(i);return z;};
 let R=Array.from({length:j+1},zero);R[0][0]=1n;
 for(let t=0;t<2*a;t++){
  const U=Array.from({length:j+1},zero);
  for(let h=0;h<=j;h++)for(let i=0;i<=t;i++){
   if(h>0)U[h-1][i]+=R[h][i]*BigInt(h===1?b:q);
   if(h<j)U[h+1][i]+=R[h][i];
   if(h===0)U[0][i+1]+=R[h][i];
  }
  R=U;
 }
 return R[0].reduce((x,v,k)=>x+v*(k===0?1n:k%2||s===0?0n:s===1?1n:bin(k)),0n);
}
let c=0;for(const q of [2,3,5])for(let s=0;s<=2;s++)for(let j=0;j<=3;j++)for(let a=0;a<=8;a++){
 if(literal(q,j,s,a)!==folded(q,j,s,a))throw Error([q,j,s,a]);c++;
}
console.log({exactFoldComparisons:c});

function top(q,b,j,x){
 const d0=2*q-b,delta=t=>Math.atan2(b*Math.sin(t),d0*Math.cos(t)-x*Math.sqrt(q));
 let lo=0,hi=Math.PI/(j+1);
 for(let k=0;k<70;k++){const m=(lo+hi)/2;if((j+1)*m+delta(m)<Math.PI)lo=m;else hi=m;}
 const t=(lo+hi)/2,den=Math.sin((j+1)*t)**2;let D=1;
 for(let i=1;i<=j;i++)D+=(b/q)*Math.sin(i*t)**2/den;
 return {t,D};
}
function types(q){
 return [[q+1,[0]],[q,[1,-1]],[q-1,Array.from({length:4096},(_,i)=>2*Math.cos(2*Math.PI*i/4096))]];
}
for(const j of [24,60,180]){
 const q=3,a=Math.round(j**3/10),tau=a/j**3;
 console.log({j,rows:types(q).map(([b,X])=>{
  let val=0,lim=0;
  for(const x of X){
   const {t,D}=top(q,b,j,x),k=b/(2*q-b-x*Math.sqrt(q));
   val+=2*j**3/D*Math.exp(a*(2*Math.log(Math.cos(t))+Math.PI**2/(j+1)**2));
   lim+=4*q*Math.PI**2/b*k*k*Math.exp(2*Math.PI**2*tau*k);
  }
  return [val/X.length,lim/X.length,val/lim];
 })});
}

```
