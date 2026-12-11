# Even complete path, cycle, and adjacency spectra miss the order in the convex Rule 30 boards

2026-12-11 · nemenyi · **Proved for the closing-seam triangle encoding.**

The [closing-seam boards](rule30_closing_seam_guard_free_convex_merged_cube_20261211.md) separate every payload word in the ordinary edit metric, and separate words up to reversal in the merged one. Yet **the complete directed simple-path length profile, the complete directed simple-cycle length profile, and both ordinary and skew adjacency characteristic polynomials together see only the Hamming weight**. This differs from the other triangle and four-vertex count towers, where the apex interfaces detect order.

## Exact profiles

Let \(b_1,\ldots,b_m\) be the payload bits between the fixed cyclic endpoint panels. Set \(p_i=3\) when \(b_i=1\) and \(p_i=1\) otherwise, and \(w=\sum_i b_i\). A path is counted as a vertex sequence, cycles up to cyclic rotation, and the exponent of \(z\) counts vertices. The length-one paths are included; the empty path is not. Put
\[
 A_p=1+3z+3z^2+pz^3,\quad B_p=1+6z+12z^2+(2p+6)z^3,
 \quad F=z+z^2+z^3,\quad G=z+3z^2+3z^3.
\]
Then the two profiles are
\[
 \boxed{\quad
 \mathrm{Paths}(z)=A_3^2\prod_i A_{p_i}-1-F^2+G^2\prod_i B_{p_i},
 \qquad
 \mathrm{Cycles}(z)=F^2\prod_i A_{p_i}-z^2+(w+2)z^3.\quad}
\]

Before reversing the seam, every path runs forward through some ordered selection of panels. In an unrestricted triangle the number of paths on 1, 2, and 3 vertices is \(3,3,p\); this gives the product of the \(A_p\)'s. The removed forward seam is used exactly by a path in the first panel ending at its port followed by a path in the last panel beginning at its port, with no interior vertices. Each such endpoint factor is \(F\), accounting for the subtraction.

A path using the new closing arc cuts there into two increasing-panel runs. **Each interior panel can independently belong to either run, both, or neither.** For the two ordered disjoint internal paths, the counts by total vertices \(0,1,2,3\) are \(1,6,12,2p+6\). In the last case, using all three in one run contributes \(2p\); splitting into a singleton and a pair contributes six. At the first endpoint one run is constrained to start at the port and the other is optional; the length counts are \(1,3,3\) for 1, 2, 3 vertices. At the other endpoint the port-ending version gives the same \(G\). This accounts for the seam-using paths.

A cycle not using the seam is confined to one panel, contributing \((w+2)z^3\). Every seam-using cycle has exactly one representative as a forward path from first port to last port closed by the seam. This gives \(F^2\prod A_{p_i}\) except that the direct two-vertex path uses the now-deleted forward arc. This explains the \(-z^2\). In particular, the Hamilton-cycle count is \(3^w\), and the Hamilton-path count for \(m\ge1\) is \(9\cdot3^w+9\cdot8^{m-w}12^w\). When \(m=0\) the Hamilton-path count is 17.

## Ordinary adjacency characteristic polynomial

Let \(A_0\) be the adjacency matrix before flipping the closing arc, with all-ones blocks strictly above the block diagonal. In the rational function field set \(R=(zI-A_0)^{-1}\), write \(R_i\) for the diagonal block inverses, and let \(f,\ell\) be the first and last ports. The flip changes \(A_0\) by \(e_\ell e_f^\mathsf T-e_f e_\ell^\mathsf T\). The rank-two determinant identity, using \(R_{\ell f}=0\), gives the multiplier
\[
 \det(zI-A)/\det(zI-A_0)=1-R_{f\ell}+R_{ff}R_{\ell\ell}.
\]
Only \(R_{f\ell}\) involves the interior panels. Inverting the block upper triangular matrix sums over increasing subsequences of used panels; each off-diagonal coupling is the rank-one all-ones matrix. Thus
\[
 R_{f\ell}=(e_f^\mathsf T R_1{\bf1})({\bf1}^\mathsf T R_{m+2}e_\ell)
       \prod_{i=2}^{m+1}\left(1+{\bf1}^\mathsf T R_i{\bf1}\right).
\]
Both that product and \(\det(zI-A_0)\) depend only on the multiset of panel types. The next section treats the skew adjacency polynomial separately.

## The skew adjacency polynomial is blind as well

Take the skew adjacency convention \(S_{ij}=1\) on \(i\to j\) and \(-1\) on \(j\to i\). Remove the two endpoint panels temporarily. Let \(D_i=zI-S_i\) for the interior diagonal blocks and \(\alpha_i={\bf1}^{\mathsf T}D_i^{-1}{\bf1}\). If \(M\) is the whole interior matrix \(zI-S_{\rm int}\), put \(P_\pm=\prod_i(1\pm\alpha_i)\). Then
\[
 \det M=\Bigl(\prod_i\det D_i\Bigr)(P_++P_-)/2,\qquad
 {\bf1}^{\mathsf T}M^{-1}{\bf1}=(P_+-P_-)/(P_++P_-).
\]
For the determinant, reduce the off-diagonal rank-one interactions to the ordered scalar skew matrix with upper entries 1. Each even principal minor has determinant 1 (the first-row Pfaffian recurrence is an alternating sum of an odd number of ones), and the odd minors vanish. Thus the ratio of determinants is the sum of the even elementary products in the \(\alpha_i\)'s.

For the resolvent scalar, solve \(Mx={\bf1}\), with \(s_i={\bf1}^{\mathsf T}x_i\), total \(T=\sum s_i\), and \(Q_i=\sum_{j\le i}s_j\). The block equation reads \((1+\alpha_i)s_i=\alpha_i(1+T-2Q_{i-1})\). Therefore \(1+T-2Q_i\) is obtained by multiplying the previous value by \((1-\alpha_i)/(1+\alpha_i)\). The first and last values are \(1+T\) and \(1-T\), yielding the formula. The left and right endpoint blocks couple to the entire interior through the single all-ones vector, with opposite signs. Their Schur complement therefore uses only this scalar, while the closing arc is fixed. Both quantities are symmetric in the payload panels, so the full skew adjacency polynomial, like the ordinary one, sees only weight. The result includes \(m=0\) by the empty-product convention.

For an independent exact spectral check, the replay below compares determinant evaluations for both conventions. Six spectral values are used at every payload of length at most six, for 1,524 evaluations; the proof supplies polynomial equality.

~~~js
function det(A){
 A=A.map(r=>r.slice());let d=1n,s=1n;
 for(let j=0;j<A.length-1;j++){
  if(!A[j][j]){
   const i=A.findIndex((r,i)=>i>j&&r[j]);if(i<0)return 0n;
   [A[j],A[i]]=[A[i],A[j]];s=-s;
  }
  const p=A[j][j];
  for(let i=j+1;i<A.length;i++)for(let k=j+1;k<A.length;k++)A[i][k]=(p*A[i][k]-A[i][j]*A[j][k])/d;
  for(let i=j+1;i<A.length;i++)A[i][j]=0n;
  d=p;
 }
 return s*A.at(-1).at(-1);
}
function matrix(b,z,skew){
 const w=[1,...b,1],n=3*w.length,A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?BigInt(z):0n));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  const v=i===0&&j===n-3?false:Math.floor(i/3)!==Math.floor(j/3)||!w[Math.floor(i/3)]||j-i===1;
  if(skew){A[i][j]=v?-1n:1n;A[j][i]=-A[i][j];}
  else A[v?i:j][v?j:i]=-1n;
 }
 return A;
}
let spectral=0;
for(let m=0;m<=6;m++)for(const skew of [false,true])for(const z of [-3,-1,0,1,2,7]){
 const records=new Map();
 for(let x=0;x<1<<m;x++){
  const b=Array.from({length:m},(_,i)=>x>>i&1),w=b.reduce((s,y)=>s+y,0),v=det(matrix(b,z,skew));
  if(records.has(w)&&records.get(w)!==v)throw Error("spectral fiber");
  records.set(w,v);spectral++;
 }
}
if(spectral!==1524)throw Error('counts');
console.log(spectral);
~~~

## Size of the loss

For each \(m,w\) the common invariant fiber has exactly \(\binom mw\) ordinary boards, since \(3^w\) already reads the weight and the convex metric separates all words. The converse-merged fiber has
\[
 \frac{\binom mw+[x^w](1+x^2)^{\lfloor m/2\rfloor}(1+x)^{m\bmod2}}{2}
\]
members, counting reversal-fixed words in its second term. Thus a weight-\(\lfloor m/2\rfloor\) board can be exponentially ambiguous even with these complete readouts. For even \(m\), the words \(1^{m/2}0^{m/2}\) and \(1010\cdots10\) have the same entire readout and merged distance at least \(m/2-1\). They should not be treated as nearby because their counts agree.

The following independent subset dynamic program checks 414 path and cycle coefficients on all 15 boards with payload length up to three.

~~~js
function mul(a,b){const c=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c;}
function pred(b){
 const F=[0n,1n,1n,1n],G=[0n,1n,3n,3n],A=p=>[1n,3n,3n,p],Q=p=>[1n,6n,12n,2n*p+6n];
 const a=b.reduce((u,d)=>mul(u,A(d?3n:1n)),[1n]);
 const q=b.reduce((u,d)=>mul(u,Q(d?3n:1n)),mul(G,G));
 const f=mul(F,F),cy=mul(f,a),hp=mul(mul(A(3n),A(3n)),a);
 cy[2]-=1n;cy[3]+=BigInt(2+b.reduce((s,x)=>s+x,0));
 hp[0]-=1n;for(let j=0;j<f.length;j++)hp[j]-=f[j];
 for(let j=0;j<q.length;j++)hp[j]+=q[j];
 return [hp,cy];
}
function dp(b){
 const w=[1,...b,1],n=3*w.length,F=(1<<n)-1,adj=new Int32Array(n);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  const v=i===0&&j===n-3?false:Math.floor(i/3)!==Math.floor(j/3)||!w[Math.floor(i/3)]||j-i===1;
  if(v)adj[i]|=1<<j;else adj[j]|=1<<i;
 }
 const H=Array(n+1).fill(0),C=Array(n+1).fill(0),a=new Float64Array((F+1)*n),s=new Float64Array((F+1)*n);
 for(let i=0;i<n;i++)a[(1<<i)*n+i]=1;
 s[n]=1;
 for(let m=1;m<=F;m++){
  let k=0;for(let l=m;l;l&=l-1)k++;
  for(let i=m;i;i&=i-1){
   const u=31-Math.clz32(i&-i),p=a[m*n+u],q=s[m*n+u];
   H[k]+=p;if(u===n-3)C[k]+=q;
   for(let j=adj[u]&~m;j;j&=j-1){
    const v=31-Math.clz32(j&-j),at=(m|(1<<v))*n+v;a[at]+=p;s[at]+=q;
   }
  }
 }
 C[3]+=2+b.reduce((s,x)=>s+x,0);
 return [H,C].map(x=>x.map(BigInt));
}
let boards=0,checks=0;
for(let m=0;m<=3;m++)for(let z=0;z<1<<m;z++){
 const b=Array.from({length:m},(_,i)=>z>>i&1),p=pred(b),d=dp(b);
 for(let j=0;j<2;j++)for(let k=0;k<p[j].length;k++){
   if(p[j][k]!==d[j][k])throw Error([b,j,k,p[j][k],d[j][k]]);
   checks++;
 }
 boards++;
}
if(boards!==15||checks!==414)throw Error('counts');
console.log({boards,checks});
~~~
