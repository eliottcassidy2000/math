# From two tournament tilings to every matrix minor

Write $m=N-1$ for the off-diagonal chart in the project question. Once labels are ordered, the upper and lower entries of a zero-diagonal $m\times m$ binary matrix are two independent triangular tilings (one bit per unordered pair in each tiling). This revisits the [March binary codec](https://github.com/eliottcassidy2000/math/commit/13d150f71366ba520f219679b2c5f34334455e2c) and [progressive tiling codec](https://github.com/eliottcassidy2000/math/commit/116e712c39a929cdbbda49c940d9df6083990a6c). Here we transfer **all minors** into an exact observable of actual tournaments. The transfer is a Fourier inversion of the classical [Pfaffian minor-summation mechanism](https://arxiv.org/abs/math/0312358).

## The labeling boundary

The two-triangle splitting is a coordinate chart, not an equivalence on unlabeled objects. A transposition fixes the zero matrix under simultaneous row-column relabeling, but fixes no tournament: the arc on the transposed pair is reversed. Thus for $m\ge2$ no equivariant bijection exists between zero-diagonal binary matrices and pairs of tournaments with ordinary simultaneous relabeling. The order-free pair dictionary instead records $00,11$ as two unoriented states and $01,10$ as the two oriented states. Retain the layer and order marks in the construction below.

## Pfaffian–Walsh dictionary

Let $B$ be any $m\times m$ sign matrix. Take two separately ordered vertex layers $L,R$, each of size $m$, and let $U$ be the skew sign matrix with $U_{ij}=+1$ for $i<j$. For signs $s,t\in\{\pm1\}^m$, form the tournament on $2m$ vertices with skew matrix
\[
S(s,t) =
\begin{pmatrix}D_s U D_s & B\\ -B^{\mathsf T} & D_t U D_t\end{pmatrix}.
\]
Only the two internal layers are switched; **cross arcs stay fixed**. Use vertex order $L,R$ and keep the signed Pfaffian $F_B(s,t)=\operatorname{Pf}S(s,t)$, not its square. For subsets $I,J$, put $\eta(I)=\sum_{\ell=0}^{|I|-1}(i_\ell-\ell)$ in increasing zero-based order, and $\chi_I(s)=\prod_{i\in I}s_i$. Then
\[
\mathbb E_{s,t}\,[F_B(s,t)\chi_I(s)\chi_J(t)]
 =
(-1)^{\eta(I)+\eta(J)+\binom{k}{2}}\det B[I^c,J^c],
\qquad k=m-|I|,
\]
if $|I|=|J|$ is even; otherwise the coefficient is zero. Empty minors are one. Thus **every minor of parity $m$ is one signed Fourier coefficient** of a family of genuine tournaments. In particular averaging the signed Pfaffian over switches on just one layer suffices to read the determinant of $B$ up to the fixed sign: if there are no internal matches in one layer there are none in the other.

Proof: in a Pfaffian matching the character records exactly the endpoints of the within-layer matched pairs. These sets have even size and their complements have equal size. Put the vertices in order $I,J,L\setminus I,R\setminus J$, preserving each internal order. Its sign is $(-1)^{\eta(I)+\eta(J)}$ because moving $J$ past the remaining left vertices costs even parity. The surviving matchings factor into the two internal principal Pfaffians and one cross-only factor. All even principal Pfaffians of $U$ equal one: the first-row recursion sums alternating $+1,-1,\ldots,+1$. The cross-only factor is $(-1)^{\binom{k}{2}}\det B[I^c,J^c]$, by the signs of the cross matchings. Walsh orthogonality isolates that factor. One can fix the first switch on each layer to $+1$: every possibly nonzero character has even parity in that layer and the fixing just chooses a representative modulo global sign.

For a binary matrix $M$ form the bordered sign matrix
\[
 B_0=\begin{pmatrix}J_m-2M & {\bf 1}\\ {\bf 1}^{\mathsf T}&1\end{pmatrix}.
\]
For any $k$-minor of $M$, take the same row and column index sets together with the border. Subtract the last row from each selected earlier row: its determinant is $(-2)^k$ times the desired minor. Use the tournament family of $B_0$ if this $(k+1)$-minor has parity $m+1$; otherwise pad $B_0$ by one all-$+1$ outer row and column and use that second family, leaving the pad out of the requested minor. This proves that **two marked switching families**, at most $2m+4$ vertices each, suffice for every binary minor, including odd and even orders. It works with diagonal zeros or marked diagonal bits. Rank tests and determinantal identities (for example Plücker and Cauchy–Binet) therefore transfer after keeping the characters, the signs and the index marks. This is not a claim that ordinary unmarked subtournament counts encode arbitrary matrix identities.

## A finite Frobenius transport

Over $\mathbb F_{p^r}$, choose a normal basis and write each matrix coefficient in it as an element of $\mathbb F_p$. Choose the integer representative of each coefficient in $[0,p-1]$ and split into binary bit planes. Frobenius cycles the normal-basis planes and leaves each bit plane unchanged within its coefficient. For any selected minor expand the determinant multilinearly in the rows over those planes: each term is a scalar times a binary minor, allowing different planes in different rows. Applying the dictionary to these binary matrices and combining over the field recovers the minor; cycling the plane marks gives its Frobenius transform. Over odd $p$ the factors of $2$ in this readout are invertible; in characteristic two the safe route is to decode over the integers before reducing, not to divide by $2$ in the field. This is a marked finite-field transport of the determinant data, not basis-independent gluing, an integral descent theorem, or an absolute shtuka. Compare the repo's [integral Kummer overlap tests](https://github.com/eliottcassidy2000/math/blob/8b95a17aaea5e77701695dccaf9b2224ecff8ec9/05-knowledge/results/absolute_shtuka_kummer_torsor_overlap_20261209.md).

## Replay (exact integers)

Checks all sign matrices of sizes one through three, all switch characters (including the vanishing ones), and all bordered binary minors of sizes one through three. The sign matrices and tournament Pfaffians are unrestricted at these sizes.

```js
const pc=b=>b===0?0:1+pc(b&(b-1));
const range=n=>Array.from({length:n},(_,i)=>i);
const inds=(m,b)=>range(m).filter(i=>(b>>i)&1);
const sg=n=>n%2?-1:1;
function pf(A){
 if(!A.length)return 1;
 let u=0;
 for(let j=1;j<A.length;j++){
  const I=range(A.length).filter(k=>k!==0&&k!==j);
  u+=sg(j+1)*A[0][j]*pf(I.map(k=>I.map(l=>A[k][l])));
 }
 return u;
}
function det(A){
 if(!A.length)return 1;
 return A[0].reduce((u,x,j)=>u+sg(j)*x*
  det(A.slice(1).map(row=>row.filter((_,i)=>i!==j))),0);
}
const minor=(A,I,J)=>det(I.map(i=>J.map(j=>A[i][j])));
let characters=0,borders=0;
for(let m=1;m<=3;m++){
 const K=1<<m,all=K-1,P=range(K),V=range(m);
 const eta=b=>inds(m,b).reduce((u,x,i)=>u+x-i,0);
 for(let q=0;q<1<<(m*m);q++){
  const M=V.map(i=>V.map(j=>(q>>(i*m+j))&1));
  const B=M.map(row=>row.map(x=>1-2*x)),F=[];
  for(const s of P)for(const t of P){
   const C=range(2*m).map(()=>Array(2*m).fill(0));
   for(let i=0;i<2*m;i++)for(let j=i+1;j<2*m;j++){
    const w=j<m?sg(((s>>i)^(s>>j))&1):i>=m?
     sg(((t>>(i-m))^(t>>(j-m)))&1):B[i][j-m];
    C[i][j]=w;C[j][i]=-w;
   }
   F.push(pf(C));
  }
  const E=[...B.map(row=>[...row,1]),Array(m+1).fill(1)];
  for(const i of P)for(const j of P){
   const n=pc(i),h=pc(j),k=m-n;
   let u=0;
   for(const s of P)for(const t of P)u+=F[s*K+t]*sg(pc(s&i)+pc(t&j));
   const expect=n===h&&n%2===0?
    sg(eta(i)+eta(j)+k*(k-1)/2)*minor(B,inds(m,all^i),inds(m,all^j)):0;
   if(u!==K*K*expect)throw Error("Walsh "+[m,q,i,j]);
   characters++;
   if(n===h){
    const I=inds(m,i),J=inds(m,j);
    if(minor(E,[...I,m],[...J,m])!==(-2)**n*minor(M,I,J))
     throw Error("border "+[m,q,i,j]);
    borders++;
   }
  }
 }
}
if(characters!==33032||borders!==10340)throw Error([characters,borders]);
```
