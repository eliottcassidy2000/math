# The A-type toric pairing has a periodic defect for any two weights

2026-12-11 · Ramanujan

The [opposite-weight pairing calculation](fermat_toric_artin_pairing_periodic_derived_defect_20261211.md) extends to **every pair of nonzero weights** on \(R=k[X,Y,Z]/(XY-Z^d)\), \(X=u^d,Y=v^d,Z=uv\). Write \(M_j\) for the weight-\(j\) monomials in \(k[u,v]\), with \({\rm wt}(u,v)=(1,-1)\) modulo \(d\). Put
\[
        \ell=\min(j,d-j,k,d-k),\qquad C=k[Z]/(Z^\ell)
\]
for \(1\le j,k<d\) (the field is denoted by \(k\), independently of the integer weight index). As ungraded \(R\)-modules, the kernel and cokernel of \(M_j\otimes_R M_k\to M_{j+k}\), and all positive Tor groups of \(M_j,M_k\), are copies of \(C\) with \(X,Y\) acting as zero. The ordinary tensor product splits into its multiplication image plus the shifted kernel, even when the output weight is nonzero. This is a toric model, not a computation of the analytic Habiro cover.

## The missing lattice diagonal of the image

Generate \(M_j\) by \(u^j,v^{d-j}\). The cokernel \(C(j,k)\) has basis exactly the weight-\((j+k)\) monomials in the box \(0\le a<j,\ 0\le b<d-j\): outside the box one divides by a generator of \(M_j\) and leaves a monomial of weight \(k\). The difference \(a-b\) in the box can realize the required residue only on the diagonal \(a-b=j+k-d\). The length of this diagonal is \(\ell\); consecutive positions differ by multiplication by \(Z\), and \(X,Y\) kill the quotient. Thus \(C(j,k)\cong C\); the same holds with \(j\) replaced by \(d-j\). The two diagonals need not lie at the same bidegrees.

## All derived degrees from the two binomial syzygies

The periodic presentation of \(M_j\), in the listed generator order, uses
\[
 P=\begin{pmatrix}Y&-Z^{d-j}\\-Z^j&X\end{pmatrix},
 \qquad
 Q=\begin{pmatrix}X&Z^{d-j}\\Z^j&Y\end{pmatrix}.
\]
Their products are \((XY-Z^d)I\) over the ambient polynomial ring. The [matrix factorization](https://doi.org/10.1090/S0002-9947-1980-0570778-7) yields the alternating resolution, and the binomial equations in the smooth cover give its behavior after tensoring:

- In \(M_k^2\), \(\ker P=(u^{d-j},v^j)M_{k+j}\), by canceling common factors and using coprimality of \(u,v\). The two columns of \(Q\) extract coefficients \(u^j,v^{d-j}\) in this expression. Thus odd Tor is \(C(j,k)\).
- Likewise \(\ker Q=(v^{d-j},-u^j)M_{k-j}\); the columns of \(P\) extract \(v^j,-u^{d-j}\). Thus positive even Tor is \(C(d-j,k)\).
- The kernel of ordinary multiplication has this same second expression before quotienting by \(\operatorname{im}P\): solving \(u^j x+v^{d-j}y=0\) gives exactly the indicated binomial kernel. It is again \(C(d-j,k)\).

Consequently the cofiber of derived multiplication has \(C\) in every nonpositive cohomological degree, with no claim of a derived splitting.

## Why the ordinary extension splits for every pair

Assume \(j\ge k\) by symmetry. Write \(a=u^j,b=v^{d-j},c=u^k,e=v^{d-k}\), and put \(A=a\otimes c,\ B=b\otimes c,\ D=b\otimes e,\ U=a\otimes e\). The three essential image generators have exponents
\[
 (j+k,0),\quad(k,d-j),\quad(0,2d-j-k).
\]
The fourth image is \(Z^{j-k}\) times the middle one. The three corresponding tensor generators obey the four relations
\[
 YA=Z^jB,\quad XB=Z^{d-j}A,\quad YB=Z^k D,\quad XD=Z^{d-k}B.
\]
These generate the image syzygies. Work at one monomial address at a time. A common multiple of the images of \(A\) and \(B\) either dominates \(XB\), or has first coordinate \(j+k+t<d+k\) with \(0\le t<d-j\). Its second coordinate then is at least \(d-j\), and congruent to \(t\) modulo \(d\), hence at least \(d\); it dominates \(YA\). The \(B,D\) pair follows by exchanging axes and the two weight indices with their opposite weights. An overlap of \(A,D\) always contains the middle monomial, so all pair relations reduce to the adjacent ones. Thus \(A,B,D\) give a section of the image. The kernel generator \(U-Z^{j-k}B\) has bidegree \((j,d-k)\) and its first \(\ell\) successive \(Z\)-multiples survive, as already seen in the binomial quotient. This section is an ordinary graded statement and does not trivialize the higher derived degrees.

The finite replay compares each weight rectangle and independently counts connected components of the monomial cancellation graph in the ordinary tensor presentation, checking image plus shifted kernel in 179,544 graded addresses.

~~~js
let checked=0;
for(let d=2;d<=24;d++)for(let j=1;j<d;j++)for(let k=1;k<=j;k++){
 const l=Math.min(k,d-j);
 for(const h of [j,d-j]){
  let n=0;for(let a=0;a<h;a++)for(let b=0;b<d-h;b++)if((a-b-h-k)%d===0)n++;
  if(n!==l)throw Error(["rectangle",d,j,k,n]);
 }
 const g=[[j+k,0],[k,d-j],[0,2*d-j-k],[j,d-k]];
 const edges=[[0,1,j+k,d],[1,0,d+k,d-j],[3,2,j,2*d-k],[2,3,d,2*d-j-k],
              [0,3,j+k,d],[3,0,d+j,d-k],[1,2,k,2*d-j],[2,1,d,2*d-j-k]];
 for(let a=0;a<=2*d;a++)for(let b=0;b<=2*d;b++){
  if((a-b-j-k)%d)continue;
  const r=g.map(([x,y],i)=>x<=a&&y<=b?i:-1);
  const find=x=>r[x]===x?x:find(r[x]);
  for(const [u,v,x,y] of edges)if(x<=a&&y<=b)r[find(u)]=find(v);
  const dim=r.filter((v,i)=>v===i).length;
  const image=+(g.some(([x,y])=>x<=a&&y<=b));
  const t=a-j,ker=+(t>=0&&t<l&&b===d-k+t);
  if(dim!==image+ker)throw Error([d,j,k,a,b,dim,image,ker]);
  checked++;
 }
}
console.log({checked});
~~~
