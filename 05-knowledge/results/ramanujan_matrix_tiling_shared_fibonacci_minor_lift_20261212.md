# A shared Fibonacci circuit carries all integer minors in one binary tiling board

2026-12-12 · Ramanujan · **PROVED**. This compresses Shannon's common Schur lift: use one gadget per **row**, rather than one per entry, and replace doubling diamonds by an optimal signed one-source circuit. All variable information lies in a rectangular off-diagonal block; the auxiliary diagonal is fixed and unimodular.

For an \(m\times m\) integer matrix \(M\) with \(|M_{ij}|\le H\), let \(s\) be the least positive integer with \(F_{s-1}\ge H\), with \(F_0=0,F_1=1\). There is one binary matrix of size \(m+ms\) containing **every minor of \(M\)** as a bordered minor with all the auxiliary indices retained. It is integrally equivalent to \(M\oplus I_{ms}\), so the ordinary Smith list comes along for free apart from the auxiliary units. The same identity holds in every characteristic. In particular the size is \(O(m\log(2+H))\), rather than \(O(m^2\log(2+H))\). The per-row number \(s\) is exact in the one-source DAG model below.

## The sharp single-source signed budget

Take a binary strictly upper triangular adjacency \(A\) of an acyclic graph, ordered with a source first. The corresponding row of \((I+A)^{-1}\) has values \(w_j\) equal to the signed number of paths from that source, with sign \((-1)^{\text{length}}\). Thus \(w_1=1\) and a new vertex with selected earlier in-neighbors has value \(-\sum_{\text{selected }i}w_i\).

Let \(P\) be the total of positive \(w_i\), and \(N\) the absolute total of negative \(w_i\). A positive update grows \(P\) by at most \(N\); a negative one grows \(N\) by at most \(P\). If the coordinate pair in decreasing order is \((u,v)\), after either update the larger coordinate is at most \(u+v\) and the smaller at most \(u\). Starting with \((1,0)\), after \(s\) vertices the sorted pair is bounded coordinatewise by \((F_s,F_{s-1})\). A binary exit mask only gives a subset sum of the \(w_i\), so covering both signs of \(H\) requires \(F_{s-1}\ge H\).

Equality is constructive. Whenever \(P\ge N\), take **all positive** previous exits as predecessors to a new negative exit; otherwise take all negative exits to make a new positive exit. This always updates the smaller total by the larger, giving consecutive Fibonacci totals exactly. The subset sums of the signed exits fill the whole integer interval \([-N,P]\): induct on one exit at a time, and note that each new absolute value is at most the preceding interval width, so the translated and untranslated intervals have no gap. Thus the source has enough binary exit masks for every value in \([-H,H]\) at the exact threshold. For instance \(H=1000\) needs 18 auxiliary vertices per row, not hundreds of independent entry-path vertices. The count refers to vertices, not a worst-case bound on the number of edges or on decoding complexity.

## One fixed gadget diagonal, all row choices and minors

Let \(D\) be the block diagonal matrix whose \(m\) identical blocks are the binary unitriangular \(I+A\) for the optimal signed gadget. The binary matrix \(B\) selects the one source for each row. For each column \(j\), define its binary column of \(C\) by independently choosing in row gadget \(i\) the exit subset with signed sum \(-M_{ij}\). There is no collision between selectors for different columns even if they reuse the same exits. Then \(BD^{-1}C=-M\). Form the binary square
\[
T=\begin{pmatrix}0&B\\ C&D\end{pmatrix}.
\]
For any equally sized sets of data rows \(I\) and data columns \(J\), retain those rows and columns in increasing order and append all auxiliary indices. The determinant is
\[
\det D\ \det(-B_I D^{-1} C_J)=\det M[I,J].
\]
Here \(\det D=1\): no scale factors, hidden prime exclusions, or averaging over binary planes enter. Integral row and column eliminations also give \(T\sim_{\mathbb Z} M\oplus D\sim_{\mathbb Z}M\oplus I\). The same \(B,D\) work for every \(M\) in the box. Within this fixed-selector architecture, \(q\) auxiliary vertices supply at most \(2^{qm}\) different \(C\)'s, whereas the coefficient box has \((2H+1)^{m^2}\) possible matrices, so \(q\ge m\log_2(2H+1)\) for any universal such scheme. This yields order optimality for the architecture, not for arbitrary binary lifts with all blocks variable; the exact Fibonacci lower bound was for the one-source row gadget.

## Tournament and arithmetic readings

The [two-tiling chart](ramanujan_two_tiling_matrix_product_intrinsic_tournament_frame_20261212.md) represents the marked off-diagonal bits of this one square; its diagonal here is fixed. Carrying all the auxiliary indices through elimination is essential. For reading the lifted minor as a marked tournament quantity, one can then use [Nemenyi's Pfaffian/Walsh dictionary](nemenyi_tournament_matrix_pfaffian_walsh_dictionary_20261212.md) on the same lifted matrix for every target minor. This is an integral route to ordinary matrix identities on marked tournaments. It does not say that forgetting markers, or reducing first and discarding the unitriangular overlap, preserves those identities. It does not compare Frobenius lifts at distinct primes or construct an absolute shtuka.

[Gessel–Viennot, §§1–4](https://sites.math.washington.edu/~billey/classes/561.fall.2019/past.articles/Gessel.Viennot.1985.pdf) motivates reading minors through shared path data; here the signs arise from \(I+A\) inversion, and it is unit Schur elimination that preserves every input minor. The [Macaulay flag-factor audit](https://github.com/eliottcassidy2000/math/commit/c71ffc375d8821f9377b56d65f13125d7a77e4a7) suggests separating auxiliary determinant factors from actual minors; the unit block makes that factor exactly one in this model.

The replay includes 518 bordered-minor equalities and exhausts 33,867 ordered one-source DAG controls through six vertices for the exact Fibonacci bound.

~~~js
function fib(k){let a=0,b=1;while(k--)[a,b]=[b,a+b];return a}
function gadget(H){
 let P=1,N=0,w=[1],A=[[1]];
 while(Math.min(P,N)<H){
  let j=w.length,choose=P>=N,y=0;
  for(let i=0;i<j;i++){const a=Number(choose?w[i]>0:w[i]<0);A[i].push(a);y-=a*w[i];}
  A.push(Array(j).fill(0).concat(1));w.push(y);if(y>0)P+=y;else N-=y;
 }
 const masks=new Map([[0,0]]);
 for(let i=0;i<w.length;i++)for(const [x,b] of [...masks])if(!masks.has(x+w[i]))masks.set(x+w[i],b|(1<<i));
 return {A,w,masks};
}
function det(Z){
 const A=Z.map(row=>row.map(BigInt));let d=1n,sign=1n;
 for(let i=0;i+1<A.length;i++){
  let j=i;while(j<A.length&&!A[j][i])j++;if(j===A.length)return 0n;
  if(j!==i){[A[i],A[j]]=[A[j],A[i]];sign=-sign}
  const h=A[i][i];for(let k=i+1;k<A.length;k++)for(let l=i+1;l<A.length;l++)A[k][l]=(h*A[k][l]-A[k][i]*A[i][l])/d;
  d=h;
 }
 return A.length?sign*A.at(-1).at(-1):1n;
}
const ids=n=>Array.from({length:n},(_,i)=>i);
function test(M){
 const m=M.length,H=Math.max(...M.flat().map(Math.abs)),G=gadget(H),q=G.w.length,r=m*q;
 if(fib(q-1)<H||(q>1&&fib(q-2)>=H))throw Error("size");
 const A=ids(m+r).map(()=>Array(m+r).fill(0));
 for(let i=0;i<m;i++){A[i][m+i*q]=1;
  for(let h=0;h<q;h++){
   for(let k=0;k<q;k++)A[m+i*q+h][m+i*q+k]=G.A[h][k];
   for(let j=0;j<m;j++)A[m+i*q+h][j]=(G.masks.get(-M[i][j])>>h)&1;
  }
 }
 let count=0;const tail=ids(r).map(i=>m+i);
 for(let a=0;a<1<<m;a++)for(let b=0;b<1<<m;b++){
  const I=ids(m).filter(i=>a>>i&1),J=ids(m).filter(i=>b>>i&1);
  if(I.length!==J.length)continue;
  if(det([...I,...tail].map(i=>[...J,...tail].map(j=>A[i][j])))!==det(I.map(i=>J.map(j=>M[i][j]))))throw Error(M);
  count++;
 }
 return count;
}
let checks=0;
for(let w=0;w<81;w++)checks+=test(ids(2).map(i=>ids(2).map(j=>Math.floor(w/3**(2*i+j))%3-1)));
for(const M of [[[5,-8,13],[7,-15,0],[-2,3,-9]],[[0,0],[0,0]],[[-21,19],[15,21]]])checks+=test(M);
let dags=0;
for(let q=1;q<=6;q++){
 let best=0;
 for(let w=0;w<1<<(q*(q-1)/2);w++){
  const p=[1];let k=0;
  for(let j=1;j<q;j++){let x=0;for(let i=0;i<j;i++)x-=p[i]*(w>>k++&1);p.push(x);}
  const N=-p.filter(x=>x<0).reduce((a,b)=>a+b,0),P=p.filter(x=>x>0).reduce((a,b)=>a+b,0);
  best=Math.max(best,Math.min(P,N));dags++;
 }
 if(best!==fib(q-1))throw Error([q,best]);
}
console.log({checks,dags});
~~~
