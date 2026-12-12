# A tournament triangle variance floor orders every shifted Gram determinant

Let (A) be the skew sign matrix of a tournament on (n=2m) vertices with odd (mge3), and (G=AA^T). Let (C) be the number of directed triangles after independent fair cut switching. [Heraclitus's even-order variance calculation](https://github.com/eliottcassidy2000/math/commit/30bd5dbe28ec51f5cf532d6c574bde0023043995) gives `Var(C) >= n(n-2)/16`, and at equality gives two blocks of size (m) with within-block off-diagonals `+/-2` and zero cross-block entries. This note works only on that equality locus.

**Theorem.** For every real (zge0), on the equality locus,
```
(z+1)^2 (z+n+1)^(n-2) <= det(zI+G) <= (z+2n-3)^2 (z+n-3)^(n-2).
```
Equality on the left, at even one (z), holds exactly when the tournament sign matrix can be completed to a skew conference matrix by adding two vertices. The two-vertex completion is unique up to switching and swapping the two new vertices, while keeping the original matrix fixed. Equality on the right holds exactly for the skew Ehlich–Wojtas Gram form up to switching and permutation, and therefore requires (2n-3) to be a perfect square. In particular the same two extremizers control `det(A)` and `det(I+A)`: these positive quantities are the square roots of the shifted Gram determinants at (z=0,1).

## The spectral interpolation

The parity bound follows because (G_{ij}equiv n-2(d_i+d_j)) modulo four, where (d_i) is outdegree; hence each same-parity pair contributes at least (4) to the off-diagonal square sum. Equality gives the stated two blocks. Each block has diagonal (n-1) and absolute row sum (n-2) off the diagonal, so all eigenvalues lie in ([1,2n-3]). Their sum and square sum are fixed by the diagonal and the common off-diagonal modulus.

Apply (f(x)=log(z+x)), with strictly positive third derivative on the interval. Its quadratic Hermite interpolant (Q_-) at the simple node (1) and the double node (n+1) satisfies (f(x)-Q_-(x)ge0), with zeros only at the nodes: the sign of the remainder is that of ((x-1)(x-n-1)^2). The interpolant (Q_+) at the simple node (2n-3) and the double node (n-3) reverses the inequality, with remainder sign ((x-2n+3)(x-n+3)^2). These remainder signs follow from repeated Rolle's theorem including the tangency. The two fictive spectra
```
1 (twice), n+1 (n-2 times);
2n-3 (twice), n-3 (n-2 times)
```
have exactly the fixed first two moments (they are spectra of the two constant-sign Gram forms, whether or not a tournament realizes them). Thus the quadratic sums are the same as in those lists. Summing the bounds for log and exponentiating proves the result.

On lower equality the support and trace force exactly two occurrences of 1, and upper equality likewise forces exactly two occurrences of (2n-3). At an extreme eigenvalue in one block, diagonal signing normalizes every off-diagonal to the respective sign: in the Rayleigh quotient use (2|x_ix_j|le x_i^2+x_j^2) and observe equality requires equal absolute coordinates and simultaneous agreement of all signs. The extreme eigenvalue is simple in that block. Because (G=-A^2) and (A) is real skew-symmetric, each positive eigenvalue of (G) has even multiplicity (its eigenspace has a real complex structure). The other block must attain the same extreme. In particular a tournament cannot have just one entirely positive-switchable block, or just one entirely negative-switchable block. The upper form is exactly the skew E–W form after adding the identity to (A). See [Greaves and Suda's determinant/tournament dictionary](https://onlinelibrary.wiley.com/doi/10.1002/jcd.21567) for that endpoint outside the variance comparison.

## Two deleted vertices: necessity, recovery, and uniqueness

On lower equality switch the old vertices to put (G=(n+1)I-2(uu^T+vv^T)), where (u,v) indicate the two disjoint parts. The 1-eigenspace is (operatorname{span}(u,v)). Since (Au,Av) stay in that span, the restriction is skew in the equal-norm basis, and (A^2=-I) there. Write (Av=epsilon u) and (Au=-epsilon v) for (epsilon=pm1). Set (N=[u+v,u-v]) and
```
E = [[0, epsilon], [-epsilon, 0]],    C0 = [[A,N],[-N^T,E]].
```
Here (AN+NE=0), (N^TN=nI), and (NN^T=2(uu^T+vv^T)), so (C0^2=-(n+1)I). Undo the signing on the old vertices. Conversely, any completion must factor ((n+1)I-G=NN^T); the two entries in each row of (N) are signs. All rows on each part must be identical in the normalized gauge, while the two row types must be orthogonal. Every choice differs only by signed permutation of the new columns (also the corresponding rows); then the cross equation fixes the new arc. Thus this is an exact inverse to deleting two vertices, not merely a source of examples. In the upper form the indicator span instead has (A^2=-(2n-3)I), and the skew coefficient of (A) there is integral because it is a sum of arc signs. Squaring it gives the square obstruction.

## A quantitative consequence for the triangle law

For a within-block edge let its sign be (G_{ij}/2). If a block is not switchable to all positive, some signed triangle is negative. The product of the four triangle signs on a four-set is (+1). Each new vertex outside that negative triangle therefore forces an additional negative triangle, all distinct. So at least (m-2) are negative in that block. If (2n-3) is not square, neither block can be switchable to all positive, by the even-multiplicity argument. The third moment, (-3/4) times the signed triangle total, then obeys
```
E[(C-E C)^3] >= -(3/2) binom(m,3) + 3(m-2).
```
The analogous improved upper bound holds whenever the tournament cannot be completed by two vertices. The defect count alone is sharp for an abstract signed complete graph (flip one edge); this is not a claim that every such defect occurs as a tournament Gram.

## Archive checks and literal replay

* [Paley odd-cycle pair designs](https://github.com/eliottcassidy2000/math/commit/f6a17c8a84854159bb95d0abd6f0f9685cbcdc81): the pair layer is uniform. The distinct-pair character correlation (-1) checks the bordered Paley Gram used below. The test deletes two finite vertices and builds a completion from the resulting tournament alone. See [Paley's original construction](https://onlinelibrary.wiley.com/doi/10.1002/sapm1933121311).
* [The rooted principal-minor dictionary](https://github.com/eliottcassidy2000/math/commit/d4a398e701bc9321310595c281247b8d4d1680ff) reads determinants of (A) from a marked bank. To check the bridge here, `det(zI+G)=det(sqrt(z)I+A)^2`: a bound for an entire determinant polynomial, not recovery of a new sign from the unsigned bank.
* [Exterior locality for literal payer stars](https://github.com/eliottcassidy2000/math/commit/0d5ee60ba2417d14d6e30d54b9cf32bd34d67ad7) inspired the inverse question: does every optimal boundary come from the same kind of exterior? Here the two rank-one contributions force the two row types of the exterior and the cross equation checks the remaining arc. This is not a transfer of the payer theorem to tournaments.

JavaScript replay: all 32,768 six-vertex tournament matrices, 5,120 equality cases with 20,480 exact shifted determinants, Paley completions at eight sizes, and explicit circulant upper endpoint witnesses at sizes 6, 14 and 26.

```js
console.log((() => {
const mat=(n,f)=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>f(i,j)));
const G=A=>mat(A.length,(i,j)=>A[i].reduce((z,x,k)=>z+x*A[j][k],0));
function stats(A) {
 const n=A.length,H=G(A); let sq=0,t=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){sq+=H[i][j]**2;for(let k=j+1;k<n;k++)t+=H[i][j]*H[i][k]*H[j][k];}
 return [sq,t];
}
function det(M){
 const A=M.map(r=>r.map(BigInt));let d=1n,sg=1n;
 for(let k=0;k<A.length-1;k++){
  if(A[k][k]===0n){const i=A.findIndex((r,i)=>i>k&&r[k]!==0n);if(i<0)return 0n;[A[k],A[i]]=[A[i],A[k]];sg=-sg;}
  const p=A[k][k];for(let i=k+1;i<A.length;i++)for(let j=k+1;j<A.length;j++)A[i][j]=(p*A[i][j]-A[i][k]*A[k][j])/d;d=p;
 }return (sg*A.at(-1).at(-1)).toString();
}
function conf(A){
 const n=A.length,H=G(A),first=H[0].map((v,j)=>j).filter(j=>j===0||H[0][j]!==0),other=H[0].map((v,j)=>j).filter(j=>!first.includes(j)),sg=Array(n).fill(1);
 for(const L of [first,other])for(const i of L.slice(1))sg[i]=-H[L[0]][i]/2;
 const T=mat(n,(i,j)=>sg[i]*A[i][j]*sg[j]),u=sg.map((_,i)=>+first.includes(i)),v=u.map(t=>1-t),e=T[0].reduce((s,a,j)=>s+a*v[j],0);
 if(Math.abs(e)!==1)throw Error("e");
 const C=mat(n+2,(i,j)=>i<n&&j<n?T[i][j]:i<n?u[i]+(j===n?1:-1)*v[i]:j<n?-(u[j]+(i===n?1:-1)*v[j]):i===j?0:i<j?e:-e);
 if(G(C).some((r,i)=>r.some((x,j)=>x!==(i===j?n+1:0))))throw Error("completion");
}
const out=[];
for(const q of [7,11,19,23,31,43,47,59]){
 const R=new Set(Array.from({length:(q-1)/2},(_,i)=>(i+1)**2%q));
 const C=mat(q+1,(i,j)=>i===j?0:i===q?1:j===q?-1:R.has((j-i+q)%q)?1:-1);
 const A=C.slice(1,q).map(r=>r.slice(1,q)),n=A.length,m=n/2;
 if(stats(A).join()!==[4*m*(m-1),-16*m*(m-1)*(m-2)/6].join())throw Error("Paley statistics");conf(A);
 if(det(A)!==String(BigInt(n+1)**BigInt(m-1)))throw Error("Paley determinant");
 out.push(n);
}
const ew=[];
for(const [q,Bneg] of [[3,[]],[7,[0]],[13,[0,1,4]]]){
 let witness=null;
 const go=(L,start,left,cb)=>{if(!left)return cb(L);for(let i=start;i<=q-left;i++)if(go([...L,i],i+1,left-1,cb))return true;return false;};
 go([],0,Bneg.length,L=>{
 const R=new Set(L),B=mat(q,(i,j)=>R.has((j-i+q)%q)?-1:1);
 for(let h=0;h<2**((q-1)/2);h++){
 const P=mat(q,(i,j)=>{const d=(j-i+q)%q;return d===0?0:d<=q/2?((h>>>(d-1)&1)?1:-1):((h>>>(q-d-1)&1)?-1:1);});
 const A=mat(2*q,(i,j)=>i<q?j<q?P[i][j]:B[i][j-q]:j<q?-B[j][i-q]:-P[i-q][j-q]);
 if(G(A).some((r,i)=>r.some((x,j)=>x!==(i===j?2*q-1:(i<q)===(j<q)?2:0))))continue;
 if(det(A)!==String(BigInt(4*q-3)*BigInt(2*q-3)**BigInt(q-1)))throw Error("EW determinant");
 witness=[2*q,h,L];return true;
 }
 });
 if(!witness)throw Error("EW not found");ew.push(witness);
}
let count=0,tests=0;
const n=6,E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
for(let h=0;h<2**E.length;h++){
 const A=mat(n,()=>0);E.forEach(([i,j],k)=>{A[i][j]=h>>>k&1?1:-1;A[j][i]=-A[i][j];});
 const [sq,t]=stats(A);if(sq!==24)continue;count++;
 if(t===-16)conf(A);
 const H=G(A);
 for(const z of [0,1,2,9]){
 const v=BigInt(det(mat(n,(i,j)=>H[i][j]+(i===j?z:0))));
 const lo=BigInt(z+1)**2n*BigInt(z+7)**4n,hi=BigInt(z+9)**2n*BigInt(z+3)**4n;
 if((v===lo)!==(t===-16)||(v===hi)!==(t===16)||v<lo||v>hi)throw Error("shift");tests++;
 }
}
return {conferenceOrders:out,ew,count,tests};
})());
```
