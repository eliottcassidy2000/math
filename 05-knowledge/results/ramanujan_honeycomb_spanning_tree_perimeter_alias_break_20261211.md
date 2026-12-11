# One tree count repairs the unweighted honeycomb perimeter observer

For the even cyclic honeycomb with shifts \(-1,0,1\), let the two diagonal chain lengths be \(a,c\), and the rung length \(b\). The [unweighted perimeter reconstruction](heraclitus_honeycomb_unweighted_perimeter_inverse_20261211.md) for lengths at least two forgets which extreme is the rung when the three lengths are distinct and in arithmetic progression. At every even width \(N\ge6\) one extra scalar repairs exactly this loss: **the number of spanning trees of the old subdivided graph is larger when the largest length is the rung.** Thus the support of the individual face perimeters plus that one scalar determines the width and the three lengths with the rung marked (the two diagonals may be exchanged). This does not need the face weights or pairings. At width four the same enriched observer still has a collision.

## Weighted Laplacian and exact tree product

Give each skeleton edge inverse-length conductance. A spanning tree of the subdivision uses the full chain for each selected skeleton tree edge and deletes exactly one of the chain's edges otherwise: more omissions in one chain disconnect an internal vertex. Conversely these choices produce all spanning trees. Therefore multiply the weighted skeleton tree count by \((abc)^N\).

Put \(d=1/a+1/b+1/c\), \(z^N=1\), and \(p_z=1/b+z/a+z^{-1}/c\). The Laplacian blocks have diagonal \(d\) and off-diagonal \(-p_z,-p_{\bar z}\). Their determinant factors as
\[
 d^2-p_zp_{\bar z}=(2-z-z^{-1})\,
        \frac{a+c+b(2+z+z^{-1})}{abc}.
\]
The zero character contributes one nonzero eigenvalue \(2d\); the weighted Matrix–Tree theorem divides the nonzero product by \(2N\). Use \(\prod_{z\ne1}(2-z-z^{-1})=N^2\), from the derivative of \(z^N-1\) at 1. The factors \(abc\) cancel:
\[
 \tau_N(a,b,c)=N(ab+ac+bc)
 \prod_{\substack{z^N=1\\z\ne1}}
     \left(S+b(1+z+z^{-1})\right),\qquad S=a+b+c.
\]
This is the anisotropic tree readout of the original graph, distinct from the [perimeter weights of the optimal switched graphs](riemann_honeycomb_mixed_flip_anisotropic_face_census_20261211.md). It also generalizes the skeleton Fourier factors used in the [uniform progression clock calculation](ramanujan_honeycomb_progression_wild_smith_clocks_20261211.md).

## Why the formerly aliased rungs separate

Fix the unordered lengths, and compare the variable rung fractions \(0<v<u\) with \(u+v=2/3\) (the two extremes of an arithmetic progression). The external factor \(N(ab+ac+bc)S^{N-1}\) is the same for both candidates. Pair \(z\) with \(-z\) except for the missing identity \(z=1\); the singleton \(z=-1\) contributes \(1-t\) at fraction \(t\). All other pairs contribute
\[
    P_w(t)=1+2t+(1-4w)t^2,\quad w=(\Re z)^2.
\]
They increase strictly between the two fractions, since
\[
 (P_w(u)-P_w(v))/(u-v)=2+(1-4w)(2/3)>0
\]
for \(w<1\). To absorb the singleton decrease, at \(N=6\) the **whole** normalized product is \((1+2t)^2(1-t)\); its divided difference is \(3-4(u^2+uv+v^2)\ge11/9>0\). At \(N\ge8\), at least two paired modes have \(w\le1/2\): in the half-period chart pick \(j\) with \(N/8\le j\le3N/8\). The ratio \(P_w(u)/P_w(v)\) decreases with \(w\), since \(t^2/P_w(t)\) increases with \(t\) (its derivative is \(2t(1+t)/P_w(t)^2\)). So those two pairs and the singleton are bounded below in ratio by \(H(u)/H(v)\), where \(H(t)=(1-t)(1+2t-t^2)^2\). For \(r=uv\), its divided difference at \(u+v=2/3\) is
\[
 (H(u)-H(v))/(u-v)=23/81+(2/3)r-r^2>0
 \quad (0<r\le1/9).
\]
All other pairs only improve the comparison. This gives a strict decoder for every even width at least six.

At \(N=4\) the normalized product is just \((1-t)(1+t)^2\). For possible rung lengths \(x\ne y\), with remaining chain length \(z\), equality is equivalent to
\[
             z^2+z(x+y)=x^2+xy+y^2.
\]
The positive triple \(x=2,y=22,z=14\) satisfies this identity; either rung gives \(87,552,000\) spanning trees. Both choices already have identical unweighted perimeter support at width four, so even adjoining the exact spanning-tree count cannot locate the rung there. Scaling gives arbitrarily long versions of the collision at that width. These are graph-theoretic subdivision statements, not existence claims for saturated triangular-lattice embeddings with every specified length.

## Exact replay

A circulant determinant, with its trivial-character factor divided out, computes the Fourier product without floating point. It agrees with a weighted Laplacian cofactor on 384 small cases; a further 1,568 arithmetic-progression comparisons and the four-width collision are verified exactly.

```js
function determinant(A){
 A=A.map(r=>r.slice());let u=1n,sgn=1n;
 for(let k=0;k<A.length-1;k++){
  let t=k;while(t<A.length&&A[t][k]===0n)t++;if(t===A.length)return 0n;
  if(t!==k){[A[t],A[k]]=[A[k],A[t]];sgn=-sgn;}
  const p=A[k][k];
  for(let i=k+1;i<A.length;i++)for(let j=k+1;j<A.length;j++){
   const b=p*A[i][j]-A[i][k]*A[k][j];
   if(b%u)throw Error('nonexact Bareiss'); A[i][j]=b/u;
  }
  for(let i=k+1;i<A.length;i++) A[i][k]=0n;
  u=p;
 }
 return sgn*A.at(-1).at(-1);
}
function fromFormula(n,a,b,c){
 [a,b,c]=[a,b,c].map(BigInt);
 const S=a+b+c,M=Array.from({length:n},()=>Array(n).fill(0n));
 for(let i=0;i<n;i++){M[i][i]+=S+b;M[i][(i+1)%n]+=b;M[i][(i+n-1)%n]+=b;}
 return BigInt(n)*(a*b+a*c+b*c)*determinant(M)/(S+3n*b);
}
function fromLap(n,a,b,c){
 [a,b,c]=[a,b,c].map(BigInt);
 const L=Array.from({length:2*n},()=>Array(2*n).fill(0n));
 for(let i=0;i<n;i++)for(const [d,w] of [[-1,b*c],[0,a*c],[1,a*b]]){
  const j=n+(i+n+d)%n;
  L[i][i]+=w;L[j][j]+=w;L[i][j]-=w;L[j][i]-=w;
 }
 return determinant(L.slice(1).map(r=>r.slice(1)))/(a*b*c)**BigInt(n-1);
}
let checks=0;
for(let n=4;n<=14;n+=2)for(let a=2;a<=5;a++)for(let b=2;b<=5;b++)for(let c=2;c<=5;c++){
 if(fromLap(n,a,b,c)!==fromFormula(n,a,b,c))throw Error([n,a,b,c]);checks++;
}
let cmp=0;
for(let n=6;n<=36;n+=2)for(let x=2;x<=15;x++)for(let h=1;h<=7;h++){
 let y=x+h,z=x+2*h;
 if(fromFormula(n,x,z,y)<=fromFormula(n,y,x,z))throw Error([n,x,y,z]);cmp++;
}
const u=fromFormula(4,14,2,22),v=fromFormula(4,2,22,14);
if(u!==v)throw Error('width-four collision');
console.log(checks,cmp,u.toString());
```
