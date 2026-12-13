# Which Pascal cutoffs really are graph cuts?

The [binary series–parallel construction](https://github.com/eliottcassidy2000/math/commit/bc982583094ec57928c6a7fb33432d299bcf82a7) makes a one-pin fault guard into an edge-disjoint path problem. Its p-ary recursion remains available for arbitrary primes, but an odd-prime clock code need not be an ordinary graph cut space, even after coordinate scaling or relabeling. This is the exact boundary between the graph and the [odd-prime linear fold](https://github.com/eliottcassidy2000/math/commit/423ea8902b818a56edbb3966174ca3155e9bfde6).

Let P=p^m, 1≤H≤P, and C(P,H) be the first H digit monomials evaluated on the digit cube. At P=1 the code is the cut space of one edge. Otherwise let M=P/p, t=floor((H−1)/M), J=H−tM, so 1≤J≤M.

- If t=0 or t=p−1, the code is graphic exactly when C(M,J) is. Replace each edge by p parallel or p serial edges respectively.
- The only graphic intermediate case is t=p−2 and J=M. Use M disjoint directed p-cycles.
- All other cases have a rank-two minor with four nonparallel nonzero coordinate vectors, called U_(2,4). They are not even representable over F₂.

In base p, all digits of H−1 may be 0 or p−1; otherwise the first intermediate digit must be p−2 followed only by digits p−1. For p=2 the intermediate case does not arise.

## Proof

Use f(x,b)=a₀(x)+…+a_(t−1)(x)b^(t−1)+g(x)b^t, with the lower functions free and g∈C(M,J). At t=0 the labels in each lane are equal; keep one of the p parallels to recover the smaller code. At t=p−1 the sum of the p labels is −g(x), since lower powers sum to zero. Conversely p labels whose sum is prescribed interpolate to exactly that leading coefficient. This is serial subdivision, since the global negation of the smaller linear code makes no difference. Condition p−1 serial edge labels in every lane to zero and remove them to recover the smaller matroid. The exceptional t=p−2, J=M consists of independent lane polynomials of degree ≤p−2, exactly the labels that sum to zero along oriented p-cycles.

To exclude an ordinary graph, note that oriented incidence vectors are independent exactly on forests over any field. Conditioning a coordinate to zero and removing it contracts that coordinate in the matroid; projecting it away deletes it. An oriented graph therefore cannot yield a minor with four distinct rank-two directions: over F₂ there are only three.

If 1≤t≤p−3, keep only one lane. Since g can be constant, the lane evaluates all polynomials of degree at most t. Its p columns give uniform rank t+1 by interpolation. Contract t−1 points and keep four. If t=p−2 and J<M, there is no one-site word in the smaller code: each allowed digit monomial misses degree p−1 in at least one digit, so its evaluation sum is zero. Force all positions outside one lane to zero, and g must vanish everywhere. The remaining single lane is uniform of rank t. For p≥5 this again gives the four-direction minor by contracting to rank two and deleting extras.

For p=3 that last lane has only rank one. The smaller coordinate functionals have no coloops by the no-singleton observation and no loops because the code contains constants. Choose a minimal dependence and keep two sites x,y from it. Condition two distinct b coordinates to zero at each of the other sites in that dependence, forcing g to vanish there. Consequently g(y) is a nonzero multiple of g(x), which remains free by minimality of the dependence. Keep only the two active lanes; their six columns are two three-point lines sharing the missing direction g(x). Contract the b=0 coordinate in the first lane. Its b=1 coordinate gives the direction g(x); the three coordinates in the second lane now give three *other* directions in rank two. This is the required minor.

## Demonstration

At period 9 the ternary cutoffs are graphic for H=1,2,3,6,7,8,9, not for **H=4 or 5**. For H=4 contract site 0 and retain {3,1,4,7}. For H=5 contract {0,2,5} and retain those same four. At H=6 the graph reappears as three independent triangles. Thus failure of the graph description is not monotone in H. The exact prime-field guard fold still works throughout. This is a representation of the linear observations, not a statement about literal integer comparison signs.

## Replay

The first H rows in the digit-binomial chart form a triangular basis. In a binary systematic matrix the fundamental circuit supports force each original nonzero entry, in normalized basis coordinates, to become 1. Compare the ranks of that candidate with all ranks of the original at small periods. Then check the two explicit ternary minors.

```js
const ck=(x,m)=>{if(!x)throw Error(m)};
const graphic=(p,P,H)=>{
 if(P===1)return true;
 const M=P/p,t=Math.floor((H-1)/M),J=H-t*M;
 return t===0||t===p-1?graphic(p,M,J):t===p-2&&J===M;
};
const rank=(rows,p,H)=>{
 const B=Array(H).fill(null);let r=0;
 for(const v of rows){
  const a=v.slice();for(let i=0;i<H;i++)if(a[i]){
   if(!B[i]){B[i]=a;r++;break}
   const k=Array.from({length:p-1},(_,j)=>j+1).find(v=>(v*B[i][i])%p===a[i]);
   for(let j=i;j<H;j++)a[j]=((a[j]-k*B[i][j])%p+p)%p;
  }
 }
 return r;
};
const matrix=(p,P,H)=>{
 const m=Math.round(Math.log(P)/Math.log(p)), D=x=>Array.from({length:m},(_,i)=>Math.floor(x/p**i)%p);
 const c=(n,k)=>{if(k>n)return 0;let x=1;for(let i=1;i<=k;i++)x=x*(n-i+1)/i;return x;};
 return Array.from({length:P},(_,i)=>Array.from({length:H},(_,j)=>D(j).reduce((v,k,b)=>v*c(D(i)[b],k),1)%p));
};
for(const [p,P]of [[2,8],[3,3],[3,9],[5,5],[7,7]])for(let H=1;H<=P;H++){
 const E=matrix(p,P,H),B=[];
 for(const row of E){
  const w=row.slice(),z=Array(H).fill(0);
  for(let j=H-1;j>=0;j--)if(w[j]){
   z[j]=1;const k=w[j];
   for(let l=0;l<=j;l++)w[l]=((w[l]-k*E[j][l])%p+p)%p;
  }
  B.push(z);
 }
 let binary=true;
 for(let m=0;m<(1<<P);m++){
  const use=(_,i)=>!!(m>>i&1);
  if(rank(E.filter(use),p,H)!==rank(B.filter(use),2,H)){binary=false;break;}
 }
 ck(binary===graphic(p,P,H),JSON.stringify([p,P,H,binary]));
}
for(const H of [4,5]){
 const E=matrix(3,9,H),C=H===4?[0]:[0,2,5],S=[3,1,4,7];
 const r=rank(C.map(x=>E[x]),3,H);
 for(let m=0;m<16;m++){
  const A=S.filter((_,i)=>m>>i&1);
  ck(rank(C.concat(A).map(x=>E[x]),3,H)-r===Math.min(2,A.length),"ternary minor "+H+" "+m);
 }
}

```
