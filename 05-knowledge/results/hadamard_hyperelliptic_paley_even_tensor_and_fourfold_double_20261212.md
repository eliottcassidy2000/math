# Even Paley tensors read hyperelliptic Frobenius; doubling picks out multiples of four

For an even card Q of size 2k, let T(Q)=sum_x product_(a in Q) S[x,a], the marked external row tensor of a sign tournament. The earlier [four-cut dictionary](https://github.com/eliottcassidy2000/math/commit/77f266ece10faad6c041e69a273540e522c83f96) extends to these tensors at every even size, and the homogeneous double construction has a sharp arithmetic distinction between 0 mod 4 and 2 mod 4.

## Exact hyperelliptic reader and all-moment transfer

For Paley over F_q, q≡3 mod 4, T(Q) is the quadratic-character sum of the squarefree monic polynomial with roots Q (the sign exponent is even). Its smooth curve C_Q has genus k−1 with two rational infinities; the trace A(Q)=q+1−#C_Q(F_q) is exactly −1−T(Q).

Order the vertices and use a projectivity to normalize the first three to infinity,0,1. The remaining 2k−3 coordinates form a distinct tuple lambda outside {0,1}. Set B={0,1,lambda_1,...,lambda_(2k−3)}, let f(x)=product_(a in B)(x−a), and take a pole h outside B. The monic degree-2k curve on the finite card is the chi(f(h)) twist of the odd-degree model on B: with g_h(x)=1/(x−h), the product of the 2k transformed factors is f(x)/[f(h)(x−h)^(2k)]. This is an exact physical all-height lift, not a leading-term approximation. The odd-degree curve has a single rational infinity. Write a for its trace; the trace on the even card is chi(f(h)) a.

Every (lambda,h) carries the same affine multiplicity q(q−1) for ordered cards. The q+1−2k legal poles have sign sum −a, because the branch addresses contribute zero. So over normalized tuples and poles, all even trace moments match the odd-degree family, while each odd trace moment is minus the next even odd-degree moment divided by q+1−2k. This is the same tilt in every genus. The pole cannot be discarded even if all rational branch points are retained: it determines which twist has a rational pair above the new infinity.

## One genuinely mixed Walsh coordinate at the elliptic hinge

At k=2 let B={b0,b1,b2}={0,1,lambda}. Write e_i(h)=chi(h−b_i) for the three sign bits. Let M_J be the sum of product_(i in J) e_i over all legal poles. Then
```
M_empty=q−3
M_i=−sum_(j!=i) chi(b_j−b_i)
M_ij=−1−chi((b_k−b_i)(b_k−b_j))   (k the missing index)
M_012=−a .
```
The first two equalities follow from full-field linear and quadratic character sums after deleting branch addresses; the last is the hyperelliptic count itself. Walsh inversion of these eight coordinates gives the **whole** pole sign distribution, not just its marginals. The four Paley vertex comparisons can be reconstructed from these bits: infinity (which maps to zero) points to the image of b_i with sign −e_i, and the directed sign from b_i to b_j is −chi(b_j−b_i)e_i e_j. Thus the joint triangle/trace histogram is already fixed for each lambda by its three base pair signs and its one genuinely cubic Frobenius coordinate. No loop over poles is needed once those coordinates are available.

## The paired double separates in exactly the 0 mod 4 slots

In a doubled tournament of order n=2d+1, choose k positions and take both their A and B copies. Each outside A-row contributes +1. Each outside B-row and the root contribute (−1)^k, so
```
T(Q) = (d−k) + (d−k+1)(−1)^k
     = n−2k   if k is even,
     = −1    if k is odd.
```
It is the row pairing, not a numerical coincidence, that makes every paired card of size 4m coherent and every paired card of size 4m+2 cancel down to the root. In contrast, Paley's tensor obeys |T(Q)+1|≤(2k−2)sqrt(q), by the [Weil bound for the actual curve](https://stacks.math.columbia.edu/tag/03W2). For each fixed positive k even, sufficiently large common orders separate the two constructions at this tensor arity. Only at arity four have we used the existing six-cycle decoder to identify this tensor inside a raw switch-count deck; higher tensors are not asserted to be single raw cycle reads.

## Replay

The literal check compares 800,094 unordered tensor cards with the projective normal form, 28,707 paired-double cards against the alternating rule, and 1,336 pole buckets against their Walsh inversion.

```js
function replay(){
let subsets=0,paired=0,buckets=0;
function choose(V,k,fn){let G=[];function gen(i){if(G.length===k){fn(G);return;}
 for(;i<=V.length-k+G.length;i++){G.push(V[i]);gen(i+1);G.pop();}}gen(0);}
for(const q of [7,11,19,23,31,43,47]){
 const V=Array.from({length:q},(_,i)=>i),m=x=>(x%q+q)%q,QR=new Set(V.slice(1).map(x=>m(x*x)));
 const c=x=>x===0?0:QR.has(m(x))?1:-1;
 for(let l=2;l<q;l++){
  const F=[0,1,l],M=Array(8).fill(0),A=Array(8).fill(0);
  for(const h of V)if(!F.includes(h)){
   const e=F.map(x=>c(h-x)),k=e.reduce((z,x,i)=>z|((x===1)<<i),0);
   A[k]++;for(let j=0;j<8;j++)M[j]+=e.reduce((z,x,i)=>z*(j>>i&1?x:1),1);
  }
  for(let i=0;i<3;i++){
   if(M[1<<i]!==-F.reduce((z,x)=>z+c(x-F[i]),0))throw Error("singleton");
   for(let j=i+1;j<3;j++)if(M[(1<<i)|(1<<j)]!==-1-c((F[3-i-j]-F[i])*(F[3-i-j]-F[j])))throw Error("pair");
  }
  for(let z=0;z<8;z++){
   let b=0;for(let j=0;j<8;j++){let w=1;for(let i=0;i<3;i++)if(j>>i&1)w*=z>>i&1?1:-1;b+=w*M[j];}
   if(b!==8*A[z])throw Error("cube");buckets++;
  }
 }
 if(q>23)continue;
 for(let k=2;k<=5&&2*k<q;k++){
  const d=2*k,a=Array(d-3).fill(0),B=new Map(),D=new Map(),push=(M,x,v)=>M.set(x,(M.get(x)||0)+v);
  const fact=Array.from({length:d},(_,i)=>i+1).reduce((a,b)=>a*b,1);
  if(q===23&&k>4)continue;
  choose(V,d,Q=>{
   const T=V.reduce((s,x)=>s+Q.reduce((z,y)=>z*c(y-x),1),0);
   push(B,-1-T,fact);subsets++;
  });
  choose(V.slice(2),d-3,L=>{
   const F=[0,1,...L], tf=q*(q-1)*Array.from({length:d-3},(_,i)=>i+1).reduce((x,y)=>x*y,1);
   const f=x=>F.reduce((z,y)=>m(z*(x-y)),1),tr=-V.reduce((z,x)=>z+c(f(x)),0);
   for(const h of V)if(!F.includes(h))push(D,c(f(h))*tr,tf);
  });
  if(B.size!==D.size||[...B].some(([x,y])=>D.get(x)!==y))throw Error("hyperelliptic histogram");
 }
 const d=q,n=2*d+1,S=(i,j)=>{
  if(i===j)return 0;if(!i)return j<=d?1:-1;if(!j)return i<=d?-1:1;
  const r=(i-1)%d,s=(j-1)%d,C=(i,j)=>+(i===j)+c(j-i);
  return i<=d?(j<=d?c(s-r):C(r,s)):(j<=d?-C(s,r):-c(s-r));
 };
 for(let k=1;k<=Math.min(q===23?4:5,d);k++)choose(V,k,K=>{
  const Q=K.flatMap(i=>[i+1,d+i+1]);let T=0;
  for(let x=0;x<n;x++)T+=Q.reduce((z,a)=>z*S(x,a),1);
  if(T!==(k%2?-1:n-2*k))throw Error("double phase");paired++;
 });
}
return {subsets,paired,buckets};}
console.log(replay());
```
