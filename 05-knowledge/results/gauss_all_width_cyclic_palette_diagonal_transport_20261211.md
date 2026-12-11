# All widths and all cyclic palettes: an integral quantum subset diagonal

The [five-slot palette calculation](gauss_oriented_odd_lift_full_integer_smith_palette_20261211.md) has a uniform extension. It uses a single basis over Z[q,q^{-1}], before imposing any palette period. Thus it separates cyclic branches without inverting the palette size, and the same basis transports between different periods.

## The exact lift

Take n=2k+1 ordered slots. The source is a k-subset A with a clock state in Z/m. Insert one missing slot s, shift the state by the number of old slots smaller than s, and complement the resulting (k+1)-set to obtain the target. This is a directed palette rule; m=2 differs from the completed-frame lift only by output sheet permutations and possibly transpose. It is one specific cyclic transport, not an identification of all p-option tournaments.

Set
\[
 t_j=k+1-j,\qquad b_j=\binom{2k+1}{j}-\binom{2k+1}{j-1},
 \qquad d_j=\gcd(m,t_j).
\]
**Theorem.** Its integer cokernel is
\[
 \bigoplus_{j=0}^k
 \left(\mathbb Z^{\,d_j-1}\oplus \mathbb Z/(t_j/d_j)\right)^{b_j}.
\]
In particular the exact smallest palette with no torsion is lcm(1,…,k+1). The new free directions and the lost torsion are both read off by the same gcd. For nine slots (k=4), the three-sheet palette gives Z^54 ⊕ C_5 ⊕ C_4^8 ⊕ C_2^48, while the six-sheet palette gives Z^110 ⊕ C_5 ⊕ C_2^8. At m=2 it recovers both the [independent half-image calculation](https://github.com/eliottcassidy2000/math/blob/c172bfcffb3c91b29a9d43fc7057fe2242f2fe22/05-knowledge/results/hardy_oriented_odd_graph_full_smith_one_digit_20261211.md) and the marked-slot binomial diagonal. [Hardy's concurrent all-palette proof](https://github.com/eliottcassidy2000/math/blob/54833edbcebd8de68e87ec9383f37bc743835e62/05-knowledge/results/hardy_oriented_odd_lift_all_cyclic_palettes_20261211.md) arrives at the same scalar factors by first eliminating the marked slot, then splitting each pair of consecutive quantum integers. The direct adjacent-layer diagonal below also handles nonadjacent layers before specialization and identifies the period-change maps. It is an integral weighted version of the ballot-basis method behind the ordinary [Wilson inclusion diagonal](https://doi.org/10.1016/S0195-6698(13)80046-7).

## Ballot vectors, with the weight left in

For A⊆B let e(A,B) count pairs (a,b) with a∈A, b∈B\A, a<b. Define W_{i,r} e_A as the sum of q^e(A,B)e_B over all r-sets B containing the i-set A. A set A={a_1<…<a_i} is a ballot label when a_h≥2h for all h. By ballot reflection there are binom(n,i)−binom(n,i−1) labels of size i when i≤n/2.

For every layer r, the vectors W_{i,r} e_A from ballot labels of size i≤min(r,n−r) form a basis over Z[q,q^{-1}]. The proof is induction by the last slot n. In the part of the vector corresponding to target sets without n, a column with n in its label is zero; a column without n gives its old r-layer vector. In the part with n appended, a label containing n gives the old (r−1)-layer vector of the shortened label; a label not containing n gives q^i times its old (r−1)-layer vector. The factor q^i is precisely the contribution of inserting n above all i old slots.

If r≤n/2, the labels without n are exactly the inductive top basis and the labels with n the inductive bottom basis. At n=2r there is no ballot label of size r without n, as needed. If r>n/2, set s=n−r. The labels without n of sizes at most s−1 are the inductive top basis, and labels with n shorten to all bottom labels of sizes at most s−1. Eliminate the top components of the remaining columns, which have size s without n. This changes their bottom halves only by combinations of bottom labels of sizes at most s−1. Modulo those, the remaining columns are q^s times the missing bottom basis elements of size s. Since q is a unit, both blocks are integral bases. This also handles r=n with empty top. The induction has no division by a cyclotomic polynomial or by an integer.

For A⊆B⊆C the exponents add except for the cross pairs between B\A and C\B. Summing those missing weights over intermediate B is the Gaussian binomial (the binary-word inversion enumerator). Consequently
\[
 W_{r,s}W_{i,r}={s-i\brack r-i}_q W_{i,s}.
\]
Whenever r≤s≤n−r, all source labels occur in the target, so the map has an explicit diagonal of these Gaussian binomials on the label coordinates. In particular between the two middle layers n=2k+1 all labels match, and the scalar on a size-j label is [t_j]_q=1+q+…+q^{t_j-1}. The palette model is q acting by cyclic shift, followed by a complement permutation.

## Exact clock quotient and registry transport

For a scalar [t]_q and period m the cokernel is the additive group of Z[q,q^{-1}]/([t]_q,q^m−1). The relation [t]_q implies q^t−1. Bezout on the *exponents* gives q^d−1 for d=gcd(t,m), entirely integrally: q is a Laurent unit and q^(a+b)−1=q^a(q^b−1)+(q^a−1). In the d-cycle ring, [t]_q=(t/d)[d]_q, and multiplication by q leaves [d]_q fixed. Thus one and only one relation remains on the d standard positions, namely (t/d)(1,…,1). This gives the theorem and diagnoses why a split complex character calculation is insufficient at palette primes.

Because the ballot bases are defined before specialization, the formula is compatible with period changes. For m|M, write d'=gcd(t,M). Reduction from M to m maps each of the d' positions to its residue mod d (summing coefficients). It carries the large relation vector exactly to the small one. The opposite norm-lift multiplies by the sum of q^(jm) over 0≤j<M/m. In the d'-position chart it copies each residue into its d'/d positions with multiplicity (M/m)/(d'/d). Their composite on the small chart is multiplication by M/m. The calculation gives actual linear maps through the clock seam, not just two abstract Smith lists. It is complementary to the [equal-cubic repeated-root clock](https://github.com/eliottcassidy2000/math/blob/4231142c9e36d5a2ef6334d66db556463fce7d2d/05-knowledge/results/cauchy_cyclotomic_clock_full_smith_layer_recursions_20261211.md): the single quantum-integer block simplifies exactly by exponent gcd, whereas repeated powers can retain additional local multiplication data.

## Direct replay

Constructs actual sheet matrices for k=1,2,3 with m=1,…,8, and k=4 with m=1,…,4. Checks each valuation histogram modulo the fourth power of 2, 3, 5, and 7: 112 comparisons.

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
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 let a=[];
 for(let j=0;j<=k;j++){let t=k+1-j,d=gcd(t,m);
 for(let r=0;r<choose(2*k+1,j)-choose(2*k+1,j-1);r++){
   for(let e=0;e<m-d;e++)a.push(1);
   a.push(t/d);
   for(let e=1;e<d;e++)a.push(0);
 }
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
let tests=0;
for(let k=1;k<=4;k++)for(let m=1;m<=(k<4?8:4);m++){
 let A=actual(k,m),D=diagonal(k,m);
 for(let p of [2,3,5,7]){
  let expect=Array(4).fill(0);
  for(let d of D){if(!d)continue;let e=0;while(d%p===0){e++;d/=p}if(e<4)expect[e]++}
  let got=hist(A,p,4);if(got!==expect.join())throw Error([k,m,p,got,expect]);tests++;
 }
}
console.log({tests});
~~~
