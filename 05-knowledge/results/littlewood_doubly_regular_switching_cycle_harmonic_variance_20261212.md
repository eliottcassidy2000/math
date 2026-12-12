# An exact six-cycle variance on every doubly regular tournament slice

In any doubly regular tournament of order n≥7, switch a uniformly chosen set of s vertices. The variance of the number of directed simple six-cycles is an explicit function of **n and s only**, even though the cycle count itself depends on the chosen cut. In particular, every size 3≤s≤n−3 contains two cuts with equal triangle counts but different six-cycle counts. The seven-cycle variance is (n−6)² times the six-cycle variance.

There is a simple exact case: **switching a cyclic rather than a transitive triple changes the six-cycle count by 2(n−9)**. Those are the only two values at cut size three, and the triangle counts agree. At n=7 the cyclic triple loses four six-cycles; at n=11 it gains four. The general variance below also captures the genuinely quartic part for larger cuts.

## Two harmonic levels in Hardy's quartet coefficient

Use [Hardy's signed quartet identity](https://github.com/eliottcassidy2000/math/commit/0e9ac7317adfa5f530f699c9f8016ec2c133c372). Write S for the signed skew adjacency of the doubly regular representative, with S²=J−nI. For a triple R write W_R=3 if cyclic and −1 otherwise; for a quartet Q write W_Q=sum_(R⊂Q) W_R and T_Q=sum_(x∉Q) product_(i∈Q) S_xi. The Walsh quartet coefficient of the six-cycle count is D_Q/16 where D_Q=3−W_Q−3T_Q. The degree-two coefficients are uniform. A single length-two path has endpoint sum (S²)_ij=1. For length four, start with nonbacktracking signed walks: the usual same-walk recurrence adds (n−2) times the two-step-shorter sum because a signed immediate return contributes −1 (at length two the correction is n−1). The off-diagonal length-four sum is therefore (S⁴+(3n−5)S²)_ij=2n−5. In a nonbacktracking walk i,a,b,c,j with i≠j, delete the two repeat events c=i and a=j. Each has signed sum 1: signed triangles cancel by reversal except for the forbidden remaining endpoint, whose sum is −1. Their intersection i,j,b,i,j also has sum 1, by S². The simple length-four endpoint sum is thus 2n−6, independent of the endpoints. Thus constant and degree-two terms have zero slice variance. Triangle count depends only on (n−2s)²; complementing the cut does not change the switched tournament.

Set μ=3/(n−2), w_R=W_R−μ, and `Uw(Q)=sum_(R⊂Q) w_R`. Write d̄=3−21/(n−2) for Hardy's mean D_Q. Let a=(9−n)/(n−6). Then
```
D_Q − d̄ = H_Q + a Uw(Q),
where sum_(Q containing R) H_Q = 0 for each triple R.
```
Also sum_(R containing e) w_R=0 for each pair e. These zero sums are the concrete degree-four and degree-three harmonicity conditions on the [Boolean slice](https://arxiv.org/abs/1406.0142).

For the pair zero-sum, fix the two vertices and sum all three internal wedges over the third; each choice of wedge center contributes 1 by the row sums and S², so the sum is 3. For a triple R, sum T_(R+d) over d outside R. First fix the row x in T, then sum S_xd over d outside R to get −sum_(i∈R)S_xi. Cancelling squares leaves the three row-product pairs; their global inner products are −1, and removing the one internal row per pair gives sum_(d∉R)T_(R+d)=3−W_R. Counting internal triples gives sum_(d∉R)W_(R+d)=(n−6)W_R+9. Hence the down-sum of D−d̄ is (9−n)w_R. The down-sum of Uw is (n−6)w_R: there are n−3 copies of w_R and three pair-sums each contributing −w_R. This proves the decomposition.

If ε is the sign vector of the cut and m=n−2s, then summing Uw(Q) ε_Q gives m·sum_R w_R ε_R, since its extra pair term vanishes. Thus the fluctuating part of the six-cycle count is
```
( a m · sum_R w_R ε_R + sum_Q H_Q ε_Q ) / 16 .
```
For s=3 the degree-four term vanishes and the degree-three term is (−8)w_A, where A is the switched triple. This gives the stated exact signed difference.

## Exact variance from universal norms

For a harmonic j-set array g, expanding ε_i=1−2·1_(i in A) leaves only the top term. Its slice norm is
```
E[(sum_R g_R ε_R)^2] =
4^j · binom(n−2j,s−j)/binom(n,s) · sum_R g_R^2 .
```
One quick proof groups a pair of j-sets by intersection size t. For fixed R the sums of g_T over |T∩R|=t equal (−1)^(j−t) binom(j,t)g_R by harmonicity and binomial inversion. Inclusion-exclusion then gives the probability that A contains R and avoids another disjoint j-set. Different harmonic degrees are orthogonal: for a fixed smaller set the sum over larger sets with any specified intersection is zero, by the same inversion.

Put β_j=binom(n−2j,s−j)/binom(n,s), with impossible terms set to zero. The exact formula is therefore
```
Var(C6 | s) = (a²m²/4) β_3 ||w||² + β_4 ||H||² .
```
It is positive for every 3≤s≤n−3: β_3>0, n is odd, a≠0 for a doubly regular order n≥7, and w has both kinds of triple. For seven-cycles the quartet coefficients are scaled by n−6 and the quadratic part is again uniform, giving the stated scaling.

Here are closed norm formulas using just n. Let λ=(n+1)/4, c=binom(n,2)λ/3, B=binom(n,4), W1=sum_Q W_Q=(n−3)n(n−1)/2, and T1=sum_Q T_Q=n binom((n−1)/2,2).
```
||w||² = binom(n,3)(1−μ²) + 8c
W2 = sum W_Q² = 16 [B − (n−3)c + 2 binom(n,2)binom(λ,2)]
T2 = sum T_Q² = n binom(n−1,4) + n(n−1)binom((n−3)/2,2)
WT = sum W_Q T_Q = −n(n−1)(n−3)/2
||H||² = (9−d̄²)B + W2 + 9T2 − 6W1 − 18T1 + 6WT − a²(n−6)||w||² .
```
Each arc belongs to λ cyclic triples. Hence the second factorial moment of cyclic triples of a quartet counts pairs sharing an arc, proving W2. For T2, equal rows contribute binom(n−1,4); distinct rows, after removing their two diagonal positions, have entrywise product sum −1. Their fourth elementary sum is the fourth coefficient of (1−z)(1−z²)^((n−3)/2), giving the displayed off-diagonal contribution.

For the mixed sum WT, fix the row x in T and the internal wedge center y≠x in W. Write A_i=S_xi, B_i=A_i S_yi on i outside x,y. For endpoints i,j, sum A over the fourth vertex to get −(A_y+A_i+A_j); the sign of the wedge cancels this minus. The subtotal is
```
A_y sum_(i<j) B_i B_j (A_y+A_i+A_j) = −(n−3)/2.
```
Indeed sum B_i=−1, sum A_i=−A_y, and sum A_i B_i=A_y, so the mixed endpoint part cancels. Finally ||Uw||²=(n−6)||w||² by adjointness, and H is orthogonal to the image of U. Expanding D² now gives the last line.

For fixed cut density 0<ρ<1, as n increases along doubly regular orders with s/n→ρ, the leading variance is
```
n^5 · ρ³(1−ρ)³(1−ρ+ρ²)/8 .
```
In particular a median-size cut has variance asymptotic to 3n^5/2048. This is a variance law, not a limiting distribution or an isomorphism invariant beyond the stated switching family.

## Replay

The code checks the integer coefficient identities across Paley 7, 11, 19, 23, 31, 43, and exhausts the 2,176 switch masks at orders 7 and 11 against the variance formula. For example at n=11 it gives exact variance 80 for s=4. Slice identities are checked with integers after clearing denominators.

```js

function comb(n,k){if(n<0||k<0||n<k)return 0;let z=1;for(let j=1;j<=k;j++)z=z*(n+1-j)/j;return Math.round(z);}
function sets(n,k){const A=[];function rec(i,a){if(a.length===k){A.push(a);return;}for(;i<=n-(k-a.length);i++)rec(i+1,a.concat(i));}rec(0,[]);return A;}
const eq=(x,y)=>Math.abs(x-y)<1e-7*Math.max(1,Math.abs(x),Math.abs(y));
function census(n){
 const sq=new Set(Array.from({length:n-1},(_,i)=>(i+1)**2%n)), S=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?0:sq.has((j-i+n)%n)?1:-1));
 const T=sets(n,3),Q=sets(n,4),mt=new Map(),mq=new Map(), W=R=>R.reduce((z,i)=>{const [j,k]=R.filter(x=>x!==i);return z+S[j][i]*S[i][k];},0);
 const mu=3/(n-2),Dbar=3-21/(n-2),a=(9-n)/(n-6),p=n-2,q=n-6;
 T.forEach(R=>mt.set(R.join(),p*W(R)-3));
 const triples=R=>R.map((_,i)=>R.filter((_,j)=>i!==j).join());
 let sumT2=0,sumW2=0,sumWT=0,normH=0n,normD=0n,normW=0n;
 for(const v of mt.values())normW+=BigInt(v)**2n;
 const ds=Array(T.length).fill(0),idx=new Map(T.map((v,i)=>[v.join(),i]));
 for(const R of Q){
  let t=0;for(let x=0;x<n;x++)t+=R.reduce((v,i)=>v*S[x][i],1);
  const K=triples(R),u=K.reduce((z,key)=>z+mt.get(key),0),w=(u+12)/p,d0=p*(-w-3*t)+21;
  const h=q*d0-(9-n)*u;
  sumT2+=t*t;sumW2+=w*w;sumWT+=w*t;normD+=BigInt(d0)**2n;normH+=BigInt(h)**2n;
  mq.set(R.join(),[d0,h]);K.forEach(key=>ds[idx.get(key)]+=h);
 }
 const arcs=comb(n,2),lambda=(n+1)/4,c3=arcs*lambda/3;
 if(!eq(sumT2,n*comb(n-1,4)+n*(n-1)*comb((n-3)/2,2)))throw Error('T2');
 if(!eq(sumW2,16*(comb(n,4)-(n-3)*c3+2*arcs*comb(lambda,2))))throw Error('W2');
 if(!eq(sumWT,-n*(n-1)*(n-3)/2)||ds.some(x=>x!==0))throw Error('mixed');
 if(normW!==BigInt((comb(n,3)+8*c3)*p*p-9*comb(n,3))||normD*BigInt(q*q)!==normH+BigInt((9-n)**2*q)*normW)throw Error('norm');
 const num=s=>BigInt((9-n)**2*(n-2*s)**2*comb(n-6,s-3))*normW+4n*BigInt(comb(n-8,s-4))*normH;
 const V=s=>Number(num(s))/(4*p*p*q*q*comb(n,s));
 if(n<=11)for(let s=0;s<=n;s++){
  let A=sets(n,s),sx=0,ss=0n;
  for(const R of A){
   let x=0;for(const Q0 of Q)x+=mq.get(Q0.join())[0]*Q0.reduce((z,i)=>z*(R.includes(i)?-1:1),1);
   sx+=x;ss+=BigInt(x)**2n;
  }
  if(sx!==0||ss*BigInt(q*q)!==64n*num(s))throw Error('slice '+[n,s]);
 }
 return {n,normW:Number(normW)/(p*p),normH:Number(normH)/(p*p*q*q),normD:Number(normD)/(p*p),s3:V(3),s4:V(4),middle:V(Math.floor(n/2))};
}
console.log([7,11,19,23,31,43].map(census));
```
