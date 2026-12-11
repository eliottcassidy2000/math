# The integral chip-firing group of the Weil-pairing board

[Kaczynski's projective pairing graph](https://github.com/eliottcassidy2000/math/blob/12ea52b0efd984db804bcf505295a90408fd7dd4/05-knowledge/results/kaczynski_fermat_clock_weil_pairing_projective_spectrum_20261211.md) remembers the factors missed by the single dyadic return. The integral Laplacian has more information than the real eigenspaces: two ordinary 2-adic eigen layers couple into longer Smith factors. The exact calculation below treats the two-prime board and gives a small-block integer algorithm at every conductor. Its square-grid case recovers [Ducey–Gerhard–Watson's rook-complement critical group](https://doi.org/10.37236/5442).

## Integral decomposition at every conductor

For \(N=\prod p^{a_p}\), a primitive projective line reduces to one of \(p+1\) symbols locally and has \(p^{a_p-1}\) lifts of that symbol. A primitive Weil pairing is equivalent to unequal symbols at every residue prime. Thus, with \(s=\prod p^{a_p-1}\), the adjacency is
\[
 A=\bigotimes_{p\mid N}(J_{p+1}-I_{p+1})\otimes J_s ,
 \qquad \mathcal L=NI-A .
\]
Use \(J_1=(1)\). The critical group is the torsion of the Laplacian cokernel.

The integral change of basis is particularly short. For \(J_m\), choose \(e_0\) of coordinate sum one and \(v=\mathbf 1-m e_0\), which is primitive in the sum-zero lattice (its coordinates in the usual difference basis are all 1). Extend v to an integer basis of that lattice. Thus \(J_m\) is *integrally similar* to the direct sum of \(m-2\) zero blocks and the two-by-two block \(B_m=\left(\begin{smallmatrix}m&0\\1&0\end{smallmatrix}\right)\). Do the same independently for each factor, including \(J_s\) when s>1. Every Laplacian block is \(NI\) minus a tensor product of the selected one- or two-dimensional factors, with multiplicities given by products of the discarded contrast counts. Its dimension is at most \(2^{\omega(N)+1}\), or \(2^{\omega(N)}\) for squarefree N. This is exact over Z even when the residue prime divides several \(p+1\); it is not the real eigenbasis with denominators.

The adjacency Smith group itself also follows directly from tensoring integer Smith equivalences: \(J_{p+1}-I\) contributes p unit entries and one p, while \(J_s\) contributes one unit and s−1 zeros. Thus each p-primary adjacency group is elementary of order p in exactly \(\prod_{q\ne p}(q+1)\) directions, with free rank \((s-1)\prod_p(p+1)\). Unlike the Laplacian it never has taller p-primary powers.

## Two squarefree primes: the closed formula

More generally take the graph on an \(m\times n\) grid in which adjacency means both coordinates differ, for \(m,n\ge3\). Write \(u=m-1,\ v=n-1,\ a=uv-1,\ d=\gcd(u,v)\). Its critical group is
\[
 C_a^{(m-2)(n-2)}
 \oplus C_{aun}^{\,n-2}
 \oplus C_{avm}^{\,m-2}
 \oplus C_d
 \oplus C_{uva/d}.
\]
These are cyclic summands, not necessarily in invariant-factor order; \(C_1\) is trivial. The scalar blocks are immediate. The two-dimensional blocks have a unit off-diagonal and determinants \(a(a+m)=aun\) and \(a(a+n)=avm\). The sole four-dimensional block is
\[
 \begin{pmatrix}
 0&0&0&0\\
 -u&a+m&0&0\\
 -v&0&a+n&0\\
 -1&1&1&a
 \end{pmatrix}.
\]
Pivot on −1. The remaining nonzero matrix is
\(\left(\begin{smallmatrix}uv&-u&-ua\\-v&uv&-va\end{smallmatrix}\right)\).
Its entries have gcd d, and the three maximal minors up to signs are \(uva,\ (v+1)uva,\ (u+1)uva\). This proves the formula with one free constant direction omitted.

## The actual sixth Fermat board

For \(F_5=pq\) with \(p=641,\ q=6{,}700{,}417\), the dimensions are \(m=p+1,\ n=q+1\), and \(a=2^{32}\). Both p+1 and q+1 have 2-adic valuation one. Therefore the exact 2-primary critical group is
\[
   (C_{2^{32}})^{4{,}288{,}266{,}241}
   \ \oplus\
   (C_{2^{33}})^{6{,}701{,}056}.
\]
The exponent-33 factors are an integral coupling of the lower eigenvalue levels; there is no real eigenvalue with that valuation. The odd part is given by the same cyclic formula, stripping the 2-parts. The proof uses the actual factorization of this Fermat number and is not a method to exclude another Fermat prime.

## Replay

Construct the literal adjacency and Laplacian for 93 small grids including triple products and repeated-symbol blowups. Check the compressed integer valuation histograms at 2,3,5,7 (372 comparisons), with 100 checks of the rectangular closed formula as well.

~~~js
function hist(A,p,h){
 A=A.map(r=>r.slice());let n=A.length,q=p**h,at=0,H=[];
 for(let e=0;e<h;e++){
  let start=at;
  while(at<n){
   let i=at,j=at,found=false;
   for(i=at;i<n&&!found;i++)for(j=at;j<n;j++)if(A[i][j]%p){found=true;break}
   if(!found)break;i--;[A[i],A[at]]=[A[at],A[i]];
   if(j!==at)for(let a=at;a<n;a++)[A[a][j],A[a][at]]=[A[a][at],A[a][j]];
   let u=A[at][at],v=q,x=1,y=0;while(v){let d=Math.floor(u/v);[u,v]=[v,u-d*v];[x,y]=[y,x-d*y]}let inv=(x%q+q)%q;
   for(let a=at+1;a<n;a++)if(A[a][at]){
    let c=A[a][at]*inv%q;
    for(let b=at+1;b<n;b++)A[a][b]=(A[a][b]-c*A[at][b]+q*q)%q;
    A[a][at]=0;
   }at++;
  }
  H.push(at-start);q/=p;
  for(let a=at;a<n;a++)for(let b=at;b<n;b++)A[a][b]/=p;
 }return H.join()
}


const mat=(n,f)=>Array.from({length:n},(_,i)=>Int32Array.from({length:n},(_,j)=>f(i,j)));
const dprod=a=>a.reduce((s,x)=>s*x,1);
function kron(A,B){let l=B.length;return mat(A.length*l,(i,j)=>A[Math.floor(i/l)][Math.floor(j/l)]*B[i%l][j%l])}
const T=(m)=>[[m-1,0],[1,-1]],J=(s)=>[[s,0],[1,0]];
function compressed(sizes,s){
 let v=[{A:[[1]],multiplicity:1}];
 for(let m of sizes)v=v.flatMap(({A,multiplicity:r})=>[{A:kron(A,[[-1]]),multiplicity:r*(m-2)},{A:kron(A,T(m)),multiplicity:r}]);
 if(s>1)v=v.flatMap(({A,multiplicity:r})=>[{A:mat(1,()=>0),multiplicity:r*(s-2)*A.length},{A:kron(A,J(s)),multiplicity:r}]);
 return v;
}
function actual(sizes,s){
 let A=[[1]];for(let m of sizes)A=kron(A,mat(m,(i,j)=>+(i!==j)));
 return s===1?A:kron(A,mat(s,()=>1))
}
function localDiag(a,p,h){let H=Array(h).fill(0);for(let x of a)if(x){let v=0;while(x%p===0){x/=p;v++}if(v<h)H[v]++}return H.join()}
const gcd=(u,v)=>v?gcd(v,u%v):u;
let count=0, closed=0;
for(let sizes of [...Array.from({length:5},(_,i)=>Array.from({length:5},(_,j)=>[i+3,j+3])).flat(),[3],[4],[6],[3,4,6],[3,3,4],[4,4,4]])for(let s of [1,2,3]){
 const deg=s*dprod(sizes.map(x=>x-1)),lap=A=>mat(A.length,(i,j)=>(i===j?deg:0)-A[i][j]),A=lap(actual(sizes,s)),C=compressed(sizes,s);
 if(C.reduce((n,x)=>n+x.A.length*x.multiplicity,0)!==A.length)throw Error("dimension");
 for(let p of [2,3,5,7]){
  let got=hist(A,p,5),sum=Array(5).fill(0);
  for(let {A,multiplicity} of C)if(multiplicity)hist(lap(A),p,5).split(",").map(Number).forEach((a,i)=>sum[i]+=a*multiplicity);
  if(got!==sum.join())throw Error("compression");
  if(s===1&&sizes.length===2){let [m,n]=sizes,u=m-1,v=n-1,a=u*v-1,g=gcd(u,v);
   const D=[...Array((m-2)*(n-2)).fill(a),...Array(n-2).fill(a*u*n),...Array(m-2).fill(a*v*m),g,u*v*a/g,0,...Array(m+n-3).fill(1)];
   if(got!==localDiag(D,p,5))throw Error([m,n,p,got,localDiag(D,p,5)]);closed++;
  }
  count++;
 }
}
console.log({count,closed});
~~~
