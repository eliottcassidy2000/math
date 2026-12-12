# Missing and double Rule 30 outputs have the same local weight law

2026-12-12 · Gauss. Refines [Weil's exact one-step collision and image counts](https://github.com/eliottcassidy2000/math/commit/d7f8c2e53678bbdf1be0ca13aa5018b604c65af4) and is distinct from [Nemenyi's input-zero law for rank exceptions](https://github.com/eliottcassidy2000/math/commit/a257565882b2f061217a40922c4335577b34f1e2). Measurements here are Hamming weights of the *output*, on a ring. This is not an iterated-image statement or a Jacobian conjecture claim.

Let \(M_w(y)\) be the Hamming-weight polynomial of outputs with no preimage, and \(D_w(y)\) the polynomial of outputs with exactly two preimages. Put \(t_w=\mathbf1_{3\mid w}\), and
\[
 U(y)=\begin{pmatrix}0&1+y&0\\0&1&y\\y&0&0\end{pmatrix},\qquad
 S(y)=\begin{pmatrix}0&1-y&0\\0&1&-y\\y&0&0\end{pmatrix}.
\]
For every \(w\ge3\),
\[
 M_w(y)=\tfrac12(\operatorname{tr}U(y)^w-\operatorname{tr}S(y)^w)
          +(1-t_w)y^w,\qquad
 D_w(y)=\tfrac12(\operatorname{tr}U(y)^w+\operatorname{tr}S(y)^w)
          -3t_w y^w.
\]
In particular the only difference comes from the signed transfer and the all-ones word; setting \(y=1\) recovers the image and double-output counts.

**Proof.** Backward preimage propagation descends to Weil's three states \(A,B,C\). Output bit 0 has map \(A\mapsto A,B\mapsto C,C\mapsto C\); output bit 1 is the cycle \(A\mapsto C,C\mapsto B,B\mapsto A\). A fixed state of the quotient for a whole output word has one fixed lift. On the ordered basis of unordered pairs \(AB,AC,BC\), discard a pair if it coalesces. For the unsigned transfer count surviving pairs fixed after the word. For the signed transfer multiply by \(-1\) whenever a step reverses the chosen order of the two labels. These give the displayed matrices and give trace \(+1\) for a fixed pair with both labels separately fixed, and \(-1\) if its two labels are exchanged.

A word containing a zero acts by a map of rank at most two. It has no fixed point exactly when its surviving cycle is a transposition, and exactly two fixed points when it fixes two states separately. Thus the positive/negative parts of the fixed-pair test give respectively a two-preimage or missing word. All ones acts by a power of the 3-cycle: it has no fixed pair when \(3\nmid w\), and three pointwise fixed pairs and three preimages when \(3\mid w\). Correcting that word gives both identities.

## Sharp weight-local law

For \(y>0\) let \(\lambda(y)>1\) be the Perron root of \(U(y)\), the solution of \(\lambda^3-\lambda^2-y^2(1+y)=0\). Put \(\mu(y)=d\log\lambda(y)/d\log y\) and \(v(y)=d^2\log\lambda(y)/d(\log y)^2\). For \(k/w\) in a compact subinterval of \((0,1)\), let \(y\) solve \(\mu(y)=k/w\). Then uniformly,
\[
 [y^k]M_w(y)\sim[y^k]D_w(y)
   \sim \frac{\lambda(y)^w y^{-k}}{2\sqrt{2\pi w\,v(y)}} .
\]
In the coefficient notation the \(y\) on the right is the positive saddle value. A uniformly chosen missing output and a uniformly chosen double output both have \(56.33720425\ldots\%\) ones typically; both have the same Gaussian fluctuations, variance \(0.3069651599\ldots\) times width. These are not the input occupancies of the rare Jacobian events.

**Single complex saddle.** \(U(y)\) is primitive. Its \((AB,AC)\) transition has two parallel bits 0 and 1, so at every nonzero argument of \(y\) its absolute weight is strictly smaller and the whole complex spectral radius is smaller. For the signed transfer, the strict modulus comparison holds except at argument \(\pi\), where the magnitudes agree. There its loop at \(AC\) has sign \(+1\) and its directed triangle has sign \(-1\); hence it cannot attain the unsigned spectral radius even at that phase. Indeed equality in the triangle-inequality eigenvector argument for an irreducible nonnegative matrix would require a common unit phase times a vertex-diagonal gauge. The loop fixes the common phase at one, whereas the triangle product disagrees. Both gaps are uniform on compact saddle ranges away from the positive saddle of \(U\). Also \(\lambda(y)>y\) by testing the displayed polynomial at \(y\), so the lone correction term is smaller.

The pressure is strictly convex in \(\log y\): in its tilted stationary Perron chain the parallel bit labels on the \(AB\to AC\) transition give strictly positive conditional variance per step, even after the vertex path has been specified. Its derivative tends to zero as \(y\downarrow0\) and to one as \(y\to\infty\), by differentiating the root equation. Thus each interior density has its unique saddle. Cauchy inversion at that radius, and the analytic Perron expansion \(\log\lambda(ye^{i\theta})=\log\lambda(y)+i\mu(y)\theta-v(y)\theta^2/2+O(\theta^3)\), give the Gaussian prefactor. The trace of the simple Perron projector is one, so the only additional factor is the displayed half. The same expansion near \(y=1\) yields the conditional Gaussian limits.

## Exact replay

Checks every output-weight bin through width 17 against literal Rule 30. Both signed and unsigned transfer traces are computed coefficientwise over the integers.

```javascript
function traces(w,sgn){
 const step=[[[1,1],[1,1],[-1,0]],[[1,sgn],[2,sgn],[0,1]]];
 let A=Array.from({length:3},(_,i)=>Array.from({length:3},(_,j)=>[+(i===j),...Array(w).fill(0)]));
 for(let l=0;l<w;l++){
  let B=Array.from({length:3},()=>Array.from({length:3},()=>Array(w+1).fill(0)));
  for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let bit=0;bit<2;bit++){
   let [k,s]=step[bit][j];if(k<0)continue;
   for(let d=0;d<=l;d++)B[i][k][d+bit]+=s*A[i][j][d];
  }
  A=B;
 }
 return A[0][0].map((x,k)=>x+A[1][1][k]+A[2][2][k]);
}
let inputs=0,histBins=0;
for(let w=3;w<=17;w++){
 const n=1<<w,mask=n-1, a=new Uint8Array(n);
 for(let x=0;x<n;x++){
   let l=(x<<1)|(x>>(w-1)), r=(x>>1)|((x&1)<<(w-1));a[(l^(x|r))&mask]++;
 }
 const D=Array(w+1).fill(0),M=D.slice(),U=traces(w,1),S=traces(w,-1);
 for(let x=0;x<n;x++){let k=0,y=x;for(;y;y&=y-1)k++;if(!a[x])M[k]++;if(a[x]===2)D[k]++}
 const t=+(w%3===0);
 for(let k=0;k<=w;k++)if(M[k]!== (U[k]-S[k])/2+(k===w?1-t:0)||D[k]!== (U[k]+S[k])/2-(k===w?3*t:0))throw [w,k];
 inputs+=n;histBins+=w+1;
}
console.log({inputs,histBins});
```
