# A marked slot gives the full integer Smith group of the oriented odd-graph lift

[Hardy's binary-rank theorem](https://github.com/eliottcassidy2000/math/blob/89c4c0b54e8b623f5f5bd45b64b70ffac02ef2cf/05-knowledge/results/hardy_oriented_odd_graph_lift_exact_binary_rank_20261211.md) detects how many even Smith factors occur in Riemann's completed-frame lift. A marked final slot gives all prime powers, not just the parity rank. For five slots, it also gives the exact answer when a sheet switch is replaced by a cyclic palette of any size.

## Two sheets, all widths

On the k-subsets of 2k+1 ordered slots, join disjoint subsets in the sheet dictated by the sign of their completed frame (A,B,s), where s is the remaining slot. For odd k take the same formula as a directed adjacency; transposing all arrows has no effect on this result. Put b=binom(2k,k) and a_j=binom(2k,j)−binom(2k,j−1), with binom(2k,−1)=0. The integer adjacency is unimodularly equivalent to a diagonal containing

- 2b ones;
- a_j copies of binom(k+1−j,2) for each 0≤j≤k−1;
- binom(2k,k−1) zeros.

These are diagonal entries, not necessarily arranged in Smith-divisibility order. For each prime take the valuations of the nonzero entries, sort independently, and recombine by position to recover that order. Equivalently, the cokernel is free of rank binom(2k,k−1) plus one cyclic group of order binom(k+1−j,2) for each of the a_j choices. For k=2 this gives four free directions and C_3, as in the dodecahedron. For k=4 the torsion is C_10 plus seven C_6 plus twenty C_3. The largest 2-power is 2^(floor(log2(k+1))−1); 4 first occurs at k=7 in the directed family and k=8 in the undirected family.

## Integral elimination before the two-sheet split

Work over R=Z[g]/(g²−1). A sheet block is one copy of R. Use square-zero ordered generators with e_j e_i=g e_i e_j for i<j. Left multiplication by u=Σe_i, from degree k to k+1, followed by a signed complement is the lift: for source subset A, the first map counts the swaps moving s to sorted position in A∪{s}, and the complement counts the swaps putting the two blocks into the global frame. Moving s past the full 2k slots contributes no sign. Complement is a monomial unit matrix, so can be omitted when calculating Smith.

Mark the last generator. Split every sorted basis into monomials without and with that generator, which is appended on the right. Let D_j be multiplication by the sum of the first 2k generators from degree j to j+1 on those slots alone. The map in this basis has blocks
\[
\begin{pmatrix}D_k&0\\g^k I_b&D_{k-1}\end{pmatrix}.
\]
The lower-left block is a unit. Swap outputs and use block row and column elimination over R to split off the identity of rank b. The residual, up to a unit, is D_k D_{k-1}. To see its entries, each pair of new generators contributes the two insertion orders differing by one swap, so the coefficient is a power of g times 1+g. In this ring g(1+g)=1+g. Every containment from a (k−1)-set to a (k+1)-set therefore has coefficient exactly 1+g. The residual is the complete two-step inclusion matrix tensored with the two-by-two all-ones matrix.

The block changes over R are integer unimodular changes on the underlying lattice; there is no division by two. By [Wilson's integral inclusion diagonal](https://doi.org/10.1016/S0195-6698(13)80046-7), the two-step inclusion matrix on 2k slots has the claimed binomial diagonal. Multiplication by 1+g itself has integer diagonal (1,0); tensoring gives the formula. In particular the count of odd binomial entries recovers Hardy's connecting rank, and equality holds integrally, not just in the two coefficient layers. The calculation is of a linear cokernel, not a decomposition of the multiplication of a thickened local ring.

## Independent comparison with the base Smith group

[Hardy's concurrent proof](https://github.com/eliottcassidy2000/math/blob/c172bfcffb3c91b29a9d43fc7057fe2242f2fe22/05-knowledge/results/hardy_oriented_odd_graph_full_smith_one_digit_20261211.md) independently identifies the finite group as twice the base Smith group. The binomial diagonal above gives the exact bridge between the proofs. The base has diagonal entries t=k+1−j with multiplicities a_j+a_(j−1) by Pascal's identity. For each prime, the two consecutive integers t and t−1 cannot both have positive valuation. For odd primes the lift entry t(t−1)/2 therefore contributes either the valuation of t or that of t−1. For prime two it contributes the valuation of the even member minus one. Reindexing the t−1 contribution yields exactly the extra a_(j−1) base multiplicity. Entries of valuation zero may be ignored. Thus the marked-slot argument gives the same finite group and also yields the cyclic-palette result below.

## Five slots, any cyclic palette

For m≥1 use R_m=Z[g]/(g^m−1), moving by one sheet at each swap in the same sorted-generator rule. Take multiplication by u from degree two to three, followed by the plain complement. This is a directed marked transport; at m=2 plain versus signed complement differs by independent output sheet permutations, so its Smith group is the one above. The construction does not assert that arbitrary p-valued tournaments are equivalent to this palette.

Exactly the same marked-last-slot pivot removes a unit block of rank six over R_m. The four-by-four residual is (1+g) times the weighted insertion incidence on four remaining slots. Index its rows by the one *missing* slot i and columns by the retained slot j. For i≠j the entry prior to extracting (1+g) is that factor times g raised to the number of inserted slots above j. Strip off the unit g^(4−j) in column j. The remaining weighted matrix has 1 above the diagonal, h=g^(-1) below, and 0 on it. Successive row differences give the equations h x_i−x_(i+1), for i=1,2,3. Use their unit pivots to write x_(i+1)=h x_i. The first row then evaluates to h(1+h+h²)x_1. Thus the residual has diagonal
\[
1+g,\quad1+g,\quad1+g,\quad(1+g)(1+g+g²)
\]
up to units. Unlike the binary case, dropping the weighted entries before eliminating them is invalid.

The two displayed polynomials are comaximal over Z[g] since (1+g+g²)−g(1+g)=1. Thus there are four independent copies of the cokernel of multiplication by 1+g and one of multiplication by 1+g+g². The integral answer is
\[
  \operatorname{coker} A_{2,m}\cong
  \begin{cases}\mathbb Z^4&2\mid m\\(\mathbb Z/2)^4&2\nmid m\end{cases}
  \ \oplus\
  \begin{cases}\mathbb Z^2&3\mid m\\\mathbb Z/3&3\nmid m.\end{cases}
\]
Indeed the first quotient evaluates g^m−1 at −1. In the second quotient g is a cube root; when m is not a multiple of 3, g^m−1 generates the same ideal as g−1, of index three. So adding sheets converts the 2- or 3-torsion into free directions precisely when the corresponding clock period divides the palette size. For instance the two-sheet lift has free rank four and one order-three direction; the three-sheet lift has free rank two and four order-two directions; the six-sheet lift has free rank six and no torsion.

## Direct replay

The script constructs the actual sheet-insertion arrays and checks valuation multiplicities modulo the fourth power of each of 2, 3, 5 and 7. It covers two-sheet widths 1–5 and every five-slot palette of sizes 1–12, for 68 comparisons (64 distinct width/palette/prime combinations).

~~~js
const choose=(n,k)=>{if(k<0||k>n)return 0;let v=1;for(let i=1;i<=k;i++)v=v*(n+1-i)/i;return Math.round(v)};
const pop=x=>{let q=0;while(x){x&=x-1;q++}return q};
function actual(k,m){
 let all=1<<(2*k+1),lo=[],hi=[],idx=new Map;
 for(let s=0;s<all;s++){let r=pop(s);if(r===k)lo.push(s);if(r===k+1){idx.set(s,hi.length);hi.push(s)}}
 let n=m*hi.length,A=Array.from({length:n},()=>new Int32Array(n));
 for(let j=0;j<lo.length;j++)for(let s=1;s<all;s*=2)if(!(lo[j]&s)){
  let a=idx.get(lo[j]|s),d=pop(lo[j]&(s-1));
  for(let v=0;v<m;v++)A[a*m+(v+d)%m][j*m+v]=1;
 }return A
}
function diagonal(k,m){
 let a=Array(m*choose(2*k,k)).fill(1);
 for(let j=0;j<k;j++)for(let r=0;r<choose(2*k,j)-choose(2*k,j-1);r++){
  let c=choose(k+1-j,2);
  for(let t=1;t<m;t++)a.push(c);
  a.push(m%2?2*c:0);
 }return a
}
function hist(A,p,h){
 A=A.map(r=>r.slice());let n=A.length,q=p**h,at=0,H=[];
 for(let e=0;e<h;e++){
  let start=at;
  while(at<n){
   let i=at,j=at,found=false;
   for(i=at;i<n&&!found;i++)for(j=at;j<n;j++)if(A[i][j]%p){found=true;break}
   if(!found)break;i--;[A[i],A[at]]=[A[at],A[i]];
   if(j!==at)for(let a=at;a<n;a++)[A[a][j],A[a][at]]=[A[a][at],A[a][j]];
   let inv=1;while(inv*A[at][at]%q!==1)inv++;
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
function palette(m){
 if(m===1)return [1,1,1,1,1,1,2,2,2,6];
 let last=m%3?[3]:[0,0];last.push(m%2?2:0);
 let a=Array(6*m).fill(1);
 for(let j=0;j<3;j++)a.push(...Array(m-1).fill(1),m%2?2:0);
 a.push(...Array(m-last.length).fill(1),...last);
 return a
}
let tests=0;
for(let [k,m] of [...Array.from({length:5},(_,i)=>[i+1,2]),...Array.from({length:12},(_,i)=>[2,i+1])]){
 let A=actual(k,m),D=m===2?diagonal(k,m):palette(m);
 for(let p of [2,3,5,7]){
  let expect=Array(4).fill(0);
  for(let d of D){if(!d)continue;let e=0;while(d%p===0){e++;d/=p}if(e<4)expect[e]++}
  let got=hist(A,p,4);if(got!==expect.join())throw Error([k,m,p,got,expect]);tests++;
 }
}
console.log({tests});
~~~
